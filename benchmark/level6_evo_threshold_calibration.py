#!/usr/bin/env python3
"""
Threshold calibration for the EVOLUTIONARY track (v3, UniRef50 MMseqs profiles).

The other three tracks were recalibrated in df8965a under one protocol
(benchmark/level6_threshold_calibration.py). The evolutionary track was left out
of that pass and still ships v3_evolutionary_production_coef.json's
"threshold": 0.76, a value with no provenance anywhere in the deployment repo
-- while the same file records "threshold_mcc_full_data": 0.2551. This script
applies the same protocol to this track so the shipped cut-off means the same
thing the other three now mean.

Protocol, identical to df8965a:
  * 5-fold CV on the track's own dataset (AmyPro + CPAD-APR residues), scored
    with THIS module's own functions, i.e. champ_evolutionary.score_profile with
    the SHIPPED coefficients. The model is not refit: only the threshold is
    calibrated, so the number that ships belongs to the model that ships.
  * GroupKFold by protein, because these are residue sets. 75 proteins appear in
    both source files (18 of them with disagreeing masks), so grouping is by
    distinct sequence: without it those rows land in train and test at once and
    every fold optimum is contaminated.
  * threshold = MCC maximum on the TRAINING fold, applied unchanged to the
    held-out fold.
  * shipped value = mean of the five training-fold optima. Quoted metrics are
    out-of-fold.

Usage:  venv/bin/python benchmark/level6_evo_threshold_calibration.py [--json OUT]
"""
import argparse
import csv
import hashlib
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

CACHE = os.environ.get("CHAMP_EVO_CACHE") or "/opt/champ/pssm_cache_uniref50_mmseqs"
os.environ.setdefault("CHAMFINDER_PSSM_CACHE", CACHE)
os.environ.setdefault("CHAMP_EVO_CACHE", CACHE)

import champ_evolutionary as ce  # noqa: E402

DATA = os.path.join(HERE, "data")
SOURCES = [("amypro", "amypro_residues.csv"), ("cpad_apr", "cpad_apr_residues.csv")]
N_FOLDS = 5


def load_rows():
    """[(dataset, sequence, mask)] exactly as the two label files carry them."""
    csv.field_size_limit(10 ** 7)
    rows = []
    for name, fn in SOURCES:
        with open(os.path.join(DATA, fn), newline="") as fh:
            for r in csv.DictReader(fh):
                seq = r["sequence"].strip().upper()
                mask = r["label_mask"].strip()
                if len(seq) != len(mask):
                    raise SystemExit("mask/sequence length mismatch in " + fn)
                rows.append((name, seq, mask))
    return rows


def covered(seq):
    return os.path.exists(os.path.join(CACHE, hashlib.sha256(seq.encode()).hexdigest() + ".json"))


def mcc(tp, fp, fn, tn):
    den = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return ((tp * tn - fp * fn) / den) if den else 0.0


def best_threshold(scores, labels):
    """Exact MCC maximum over every distinct cut point, prediction = score > t.

    One descending sweep with running counts rather than a grid: a grid both
    misses the true optimum between its steps and costs O(grid * n).
    """
    pairs = sorted(zip(scores, labels), key=lambda p: -p[0])
    P = sum(labels)
    N = len(labels) - P
    best = (-2.0, None)
    tp = fp = 0
    i = 0
    n = len(pairs)
    while i < n:
        s = pairs[i][0]
        while i < n and pairs[i][0] == s:      # consume the whole tie group:
            if pairs[i][1]:                    # a threshold cannot split equal scores
                tp += 1
            else:
                fp += 1
            i += 1
        # tp/fp now count every residue with score >= s. The threshold that
        # reproduces that split under "score > t" is anything in [next, s), so
        # take the midpoint; naming t = s would exclude the tie group itself.
        t = (s + pairs[i][0]) / 2.0 if i < n else s * 0.999
        m = mcc(tp, fp, P - tp, N - fp)
        if m > best[0]:
            best = (m, t)
    return best[1], best[0]


def metrics(scores, labels, t):
    tp = fp = fn = tn = 0
    for s, y in zip(scores, labels):
        if s > t:
            if y:
                tp += 1
            else:
                fp += 1
        else:
            if y:
                fn += 1
            else:
                tn += 1
    prec = tp / (tp + fp) if tp + fp else 0.0
    rec = tp / (tp + fn) if tp + fn else 0.0
    return {"mcc": mcc(tp, fp, fn, tn), "precision": prec, "recall": rec,
            "tp": tp, "fp": fp, "fn": fn, "tn": tn}


def group_folds(groups, k):
    """GroupKFold: greedily place the largest groups into the lightest fold."""
    sizes = sorted(groups.items(), key=lambda kv: -len(kv[1]))
    folds = [[] for _ in range(k)]
    load = [0] * k
    for g, idx in sizes:
        j = load.index(min(load))
        folds[j].append(g)
        load[j] += len(idx)
    return folds


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default=None, help="write the full result here")
    args = ap.parse_args()

    rows = load_rows()
    seqs = sorted({s for _, s, _ in rows})
    missing = [s for s in seqs if not covered(s)]
    print("proteins in the label files: %d distinct (%d rows)" % (len(seqs), len(rows)))
    print("without a cached UniRef50 profile: %d" % len(missing))

    print("scoring %d distinct proteins with the shipped model ..." % (len(seqs) - len(missing)))
    score_of = {}
    for s in seqs:
        if covered(s):
            r = ce.build_result(s)
            if r.get("available"):
                score_of[s] = r["evolutionary_score"]

    # Residue table, grouped by protein so a sequence never straddles the split.
    groups = {}
    scores, labels = [], []
    for _ds, seq, mask in rows:
        sc = score_of.get(seq)
        if sc is None:
            continue
        for i, ch in enumerate(mask):
            groups.setdefault(seq, []).append(len(scores))
            scores.append(sc[i])
            labels.append(1 if ch == "1" else 0)

    P = sum(labels)
    print("residues: %d  positive: %d (%.1f%%)  groups: %d"
          % (len(labels), P, 100.0 * P / len(labels), len(groups)))

    folds = group_folds(groups, N_FOLDS)
    per_fold, oof_s, oof_y = [], [], []
    for fi, gs in enumerate(folds):
        test_idx = [i for g in gs for i in groups[g]]
        test_set = set(test_idx)
        train_idx = [i for i in range(len(scores)) if i not in test_set]
        tr_s = [scores[i] for i in train_idx]
        tr_y = [labels[i] for i in train_idx]
        te_s = [scores[i] for i in test_idx]
        te_y = [labels[i] for i in test_idx]
        t, tr_mcc = best_threshold(tr_s, tr_y)
        held = metrics(te_s, te_y, t)
        per_fold.append({"fold": fi, "threshold": t, "train_mcc": tr_mcc,
                         "n_test": len(te_y), "held_out": held})
        print("  fold %d: t=%.4f  train MCC %.3f -> held-out MCC %.3f  P %.3f  R %.3f"
              % (fi, t, tr_mcc, held["mcc"], held["precision"], held["recall"]))
        oof_s.extend(te_s)
        oof_y.extend(te_y)

    shipped = sum(f["threshold"] for f in per_fold) / len(per_fold)
    pooled = metrics(oof_s, oof_y, shipped)
    full_t, full_mcc = best_threshold(scores, labels)

    print()
    print("shipped value (mean of the five training-fold optima): %.4f" % shipped)
    print("  pooled out-of-fold at that value: MCC %.3f  P %.3f  R %.3f"
          % (pooled["mcc"], pooled["precision"], pooled["recall"]))
    print("  for reference, the in-sample pooled optimum is %.4f (MCC %.3f)" % (full_t, full_mcc))
    cur = json.load(open(os.path.join(HERE, "v3_evolutionary_production_coef.json")))["threshold"]
    at_cur = metrics(oof_s, oof_y, cur)
    print("  currently shipped %.4f scores: MCC %.3f  P %.3f  R %.3f"
          % (cur, at_cur["mcc"], at_cur["precision"], at_cur["recall"]))

    out = {"protocol": "5-fold GroupKFold by protein, MCC-optimal threshold on the training "
                       "fold applied to the held-out fold, shipped = mean of the five",
           "model": "shipped v3 coefficients, not refit",
           "n_rows": len(rows), "n_proteins": len(groups), "n_residues": len(labels),
           "n_positive": P, "folds": per_fold, "shipped_threshold": round(shipped, 4),
           "pooled_out_of_fold": pooled, "in_sample_pooled_optimum": full_t,
           "previous_threshold": cur, "previous_pooled_out_of_fold": at_cur}
    if args.json:
        with open(args.json, "w") as fh:
            json.dump(out, fh, indent=2)
        print("wrote", args.json)


if __name__ == "__main__":
    main()

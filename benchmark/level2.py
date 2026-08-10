#!/usr/bin/env python3
"""
ChamFinder Level 2 — same-paradigm modernization (single-sequence).

Adds complementary per-residue channels to the beta-propensity core and
combines them with an INTERPRETABLE logistic regression evaluated by grouped
cross-validation (no leakage). Goal: keep peptide-level strength AND close the
functional-prion / Q-N regime where all four beta-paradigm tools failed.

Channels (windowed, window 5; exact / first-principles scales):
  beta   : ChamFinder extended-structure propensity (chamfinder.py PROPENSITY)
  hydro  : Kyte-Doolittle hydropathy (canonical)
  charge : signed net charge (D,E -1; K,R +1; H +0.1)
  qn     : Gln+Asn fraction  (prion-like / Q-N richness)
  lowcx  : low-complexity = 1 - Shannon_entropy(window)/log2(20)

Evaluation:
  - single-channel AUC on every benchmark (descriptive, NO fitting)
  - combined v2 via LogisticRegression with GroupKFold (group = protein) for
    residue sets / StratifiedKFold for peptide sets; out-of-fold AUC only.
  - AmyPro by-class using out-of-fold v2 predictions (honest generalization).
"""
import csv, json, os, sys, math
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold, StratifiedKFold
from sklearn.metrics import roc_auc_score
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from chamfinder import PROPENSITY as BETA
RNG = np.random.default_rng(20260807)

KD = {'I':4.5,'V':4.2,'L':3.8,'F':2.8,'C':2.5,'M':1.9,'A':1.8,'G':-0.4,'T':-0.7,
      'S':-0.8,'W':-0.9,'Y':-1.3,'P':-1.6,'H':-3.2,'E':-3.5,'Q':-3.5,'D':-3.5,
      'N':-3.5,'K':-3.9,'R':-4.5}
CHG = {'D':-1.0,'E':-1.0,'K':1.0,'R':1.0,'H':0.1}
CHANNELS = ["beta", "hydro", "charge", "qn", "lowcx"]
WIN = 5


def _win_mean(vals, i, half, n):
    lo = max(0, i - half); hi = min(n - 1, i + half)
    return sum(vals[lo:hi + 1]) / (hi - lo + 1)


def profiles(seq):
    n = len(seq); half = WIN // 2
    beta = [BETA[c] for c in seq]
    hyd = [KD[c] for c in seq]
    chg = [CHG.get(c, 0.0) for c in seq]
    qn = [1.0 if c in "QN" else 0.0 for c in seq]
    P = {"beta": [], "hydro": [], "charge": [], "qn": [], "lowcx": []}
    for i in range(n):
        P["beta"].append(_win_mean(beta, i, half, n))
        P["hydro"].append(_win_mean(hyd, i, half, n))
        P["charge"].append(_win_mean(chg, i, half, n))
        P["qn"].append(_win_mean(qn, i, half, n))
        lo = max(0, i - half); hi = min(n - 1, i + half)
        w = seq[lo:hi + 1]; cnt = {}
        for c in w:
            cnt[c] = cnt.get(c, 0) + 1
        H = -sum((k / len(w)) * math.log2(k / len(w)) for k in cnt.values())
        P["lowcx"].append(1.0 - H / math.log2(20))
    return P


def load_pep(path):
    s, y = [], []
    for r in csv.DictReader(open(path)):
        s.append(r["sequence"]); y.append(int(r["label"]))
    return s, np.array(y)


def load_res(path):
    recs = []
    for r in csv.DictReader(open(path)):
        recs.append((r["sequence"], r["label_mask"]))
    return recs


def auc(y, s):
    y = np.asarray(y); s = np.asarray(s, float); m = ~np.isnan(s)
    return round(float(roc_auc_score(y[m], s[m])), 3) if len(np.unique(y[m])) > 1 else None


# ---------- peptide-level ----------
def pep_matrix(seqs):
    """peptide feature = max of each channel's window profile; also per-channel score."""
    X = []
    for s in seqs:
        P = profiles(s)
        X.append([max(P[c]) for c in CHANNELS])
    return np.array(X)


def eval_peptides(path):
    seqs, y = load_pep(path)
    X = pep_matrix(seqs)
    single = {c: auc(y, X[:, i]) for i, c in enumerate(CHANNELS)}
    # combined, stratified CV, out-of-fold
    oof = np.zeros(len(y))
    skf = StratifiedKFold(5, shuffle=True, random_state=0)
    for tr, te in skf.split(X, y):
        lr = LogisticRegression(max_iter=1000).fit(X[tr], y[tr])
        oof[te] = lr.predict_proba(X[te])[:, 1]
    return {"single_channel_AUC": single, "v2_combined_AUC_cv": auc(y, oof), "n": len(y)}


# ---------- residue-level ----------
def res_arrays(recs):
    feats = {c: [] for c in CHANNELS}; y = []; grp = []
    for gi, (seq, mask) in enumerate(recs):
        P = profiles(seq)
        for i in range(len(seq)):
            for c in CHANNELS:
                feats[c].append(P[c][i])
            y.append(int(mask[i])); grp.append(gi)
    X = np.column_stack([feats[c] for c in CHANNELS])
    return X, np.array(y), np.array(grp)


def eval_residue(path, amypro_json=None):
    recs = load_res(path)
    X, y, grp = res_arrays(recs)
    single = {c: auc(y, X[:, i]) for i, c in enumerate(CHANNELS)}
    oof = np.zeros(len(y))
    gkf = GroupKFold(5)
    coefs = []
    for tr, te in gkf.split(X, y, grp):
        lr = LogisticRegression(max_iter=1000, class_weight="balanced").fit(X[tr], y[tr])
        oof[te] = lr.predict_proba(X[te])[:, 1]
        coefs.append(lr.coef_[0])
    out = {"single_channel_AUC": single, "v2_combined_AUC_cv": auc(y, oof), "n": int(len(y)),
           "mean_coefficients": {c: round(float(np.mean([cc[i] for cc in coefs])), 3)
                                 for i, c in enumerate(CHANNELS)}}
    if amypro_json:
        cls = {}
        for e in json.load(open(amypro_json)):
            q = "".join(ch for ch in str(e.get("sequence", "")).upper() if ch.isalpha())
            cls[q] = e.get("class_name", "unknown")
        # map each residue to class via group index
        classes = [cls.get(recs[g][0], "unknown") for g in grp]
        byc = {}
        for lab, pr, cl, xb, xq in zip(y, oof, classes, X[:, 0], X[:, 3]):
            d = byc.setdefault(cl, {"y": [], "v2": [], "beta": [], "qn": []})
            d["y"].append(lab); d["v2"].append(pr); d["beta"].append(xb); d["qn"].append(xq)
        strat = {}
        for cl, d in byc.items():
            if len(set(d["y"])) < 2:
                continue
            strat[cl] = {"n_res": len(d["y"]), "positives": int(sum(d["y"])),
                         "v2_AUC": auc(d["y"], d["v2"]),
                         "beta_only_AUC": auc(d["y"], d["beta"]),
                         "qn_only_AUC": auc(d["y"], d["qn"])}
        out["amypro_by_class"] = dict(sorted(strat.items(), key=lambda kv: -(kv[1]["v2_AUC"] or 0)))
    return out


def main():
    d = os.path.join(HERE, "data")
    amj = "/mnt/user-data/uploads/ChamFinder/benchmark/amypro/amypro.json"
    R = {"peptide": {}, "residue": {}}
    for t, f in [("waltzdb", "waltzdb.csv"), ("cpad_all", "cpad_peptides.csv"),
                 ("cpad_waltzdb_independent", "cpad_peptides_nowaltz.csv")]:
        R["peptide"][t] = eval_peptides(os.path.join(d, f))
    R["residue"]["amypro"] = eval_residue(os.path.join(d, "amypro_residues.csv"), amj)
    R["residue"]["cpad_apr"] = eval_residue(os.path.join(d, "cpad_apr_residues.csv"))
    os.makedirs(os.path.join(HERE, "out", "level2"), exist_ok=True)
    json.dump(R, open(os.path.join(HERE, "out", "level2", "level2_results.json"), "w"), indent=2)
    print(json.dumps(R, indent=2))


if __name__ == "__main__":
    main()

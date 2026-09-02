#!/usr/bin/env python3
"""What can the chameleon track actually claim above the peptide boundary?

CHAMP withholds segment calls above 15 residues, and both the web copy and the
manuscript justify that with "AUC 0.498 (AmyPro) / 0.520 (CPAD-APR) -- chance".
This audits that justification. Three findings, in order:

 1. The pooled residue AUC is an ARTEFACT OF POOLING. Scored per protein -- which
    is how the tool is used, one sequence at a time -- the same scale on the same
    data gives a median AUC of 0.69, not 0.49.
 2. It still cannot be THRESHOLDED. A global cut-off, a per-protein z-score and a
    per-protein percentile rank all reach held-out MCC <= 0.08 under GroupKFold by
    protein. Withholding calls is the right decision, for a better reason.
 3. What it does support is RANKING. The single highest peak of the profile lands
    inside an annotated amyloid region at 2.0x chance (2.3x once the functional
    prions, whose sign is known to invert, are set aside).

Usage:  python cham_track_audit.py
"""
import json, os, re, sys
import numpy as np
from sklearn.metrics import roc_auc_score, matthews_corrcoef
from sklearn.model_selection import GroupKFold

CF = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, CF)
from chamfinder import PROPENSITY as P
H = 2                                    # deployed default window 5

def profile(seq):
    v = [P.get(c, 0.0) for c in seq]; n = len(v)
    return np.array([np.mean(v[max(0,i-H):min(n,i+H+1)]) for i in range(n)])

def load():
    out = []
    for r in json.load(open(f"{CF}/benchmark/amypro/amypro.json")):
        seq = r["sequence"].upper()
        if not seq.isalpha() or len(seq) < 30: continue
        m = np.zeros(len(seq), int)
        for reg in r["regions"].values():
            g = re.match(r"(\d+)-(\d+)", str(reg.get("region_indices", "")))
            if not g: continue
            m[max(0, int(g.group(1))-1):min(len(seq), int(g.group(2)))] = 1
        if 0 < m.sum() < len(m):
            out.append((profile(seq), m, r["class_name"], r["protein_name"]))
    return out

def main():
    prot = load()
    print(f"AmyPro proteins used: {len(prot)}\n")

    print("1. pooling vs per-protein -- same scale, same data")
    y = np.concatenate([m for _, m, _, _ in prot]); s = np.concatenate([p for p, _, _, _ in prot])
    per = [roc_auc_score(m, p) for p, m, _, _ in prot]
    print(f"   pooled across proteins   AUC {roc_auc_score(y, s):.4f}   <- what is currently quoted")
    print(f"   median per protein       AUC {np.median(per):.4f}   <- how the tool is used")
    for nm in ("Alpha-synuclein", "Tau", "Major Prion Protein"):
        for (p, m, c, n) in prot:
            if n == nm: print(f"     {nm:22} {roc_auc_score(m, p):.3f}")

    print("\n2. can it be thresholded? GroupKFold(5) by protein, fitted on train folds only")
    nopr = [x for x in prot if x[2] != "functional prion"]
    for subset, tag in ((prot, "all"), (nopr, "no functional prions")):
        for kind in ("global", "zscore", "pct"):
            X = []; Y = []; G = []
            for gi, (p, m, _, _) in enumerate(subset):
                z = p if kind == "global" else ((p-p.mean())/(p.std()+1e-9) if kind == "zscore"
                     else np.argsort(np.argsort(p))/len(p))
                X += list(z); Y += list(m); G += [gi]*len(p)
            X, Y, G = np.array(X), np.array(Y), np.array(G)
            outs = []
            for tr, te in GroupKFold(n_splits=5).split(X, Y, G):
                best = (-2, 0)
                for t in np.quantile(X[tr], np.linspace(0.5, 0.995, 80)):
                    v = matthews_corrcoef(Y[tr], (X[tr] > t).astype(int))
                    if v > best[0]: best = (v, t)
                outs.append(matthews_corrcoef(Y[te], (X[te] > best[1]).astype(int)))
            print(f"   {tag:20} {kind:8} held-out MCC {np.mean(outs):.3f} +- {np.std(outs):.3f}")

    print("\n3. ranking, which is what the chart actually shows")
    for subset, tag in ((prot, "all"), (nopr, "no functional prions"),
                        ([x for x in prot if x[2] == "functional prion"], "functional prions")):
        base = np.mean([m.mean() for _, m, _, _ in subset])
        peak = np.mean([m[np.argmax(p)] for p, m, _, _ in subset])
        top5 = np.mean([m[np.argsort(p)[-max(1, int(round(.05*len(p)))):]].mean()
                        for p, m, _, _ in subset])
        print(f"   {tag:20} peak-in-region {peak:.3f} ({peak/base:.1f}x)   top5% {top5:.3f} ({top5/base:.1f}x)")

main()

#!/usr/bin/env python3
"""Does the chameleon scale identify alpha/coil -> beta SWITCHERS?

The question CHAMP's third track is meant to answer -- "which parts of this
protein are natively alpha/coil but could become beta strand" -- is not the
question any shipped benchmark asks:

  * AmyPro / CPAD-APR label aggregation-prone REGIONS and say nothing about the
    native conformation, so a measure that deliberately down-weights
    already-beta regions is scored wrong on exactly those.
  * chseq_*_bothonly.csv labels each OCCURRENCE by the conformation it was seen
    in. 100% of its sequences appear in both classes, so no sequence-only method
    can exceed AUC 0.5 -- it is not a measurable task.

This builds the missing benchmark from PISCES cullpdb_pc25_res1.8 DSSP:

  A  switchers          k-mer seen E-dominant somewhere AND H/C-dominant elsewhere
  B* constitutive beta  seen >= 2x, ALWAYS E-dominant
  C* never beta         seen >= 2x, never E-dominant

The >=2 requirement on B*/C* matters: without it 98.6% of "constitutive beta"
k-mers are single observations, which is an observation-count artefact, not a
conformational claim.

Usage:  python switch_benchmark.py pisces_dssp.json     (built by extract_dssp_seqs.py)
"""
import collections, json, os, sys
import numpy as np
from sklearn.metrics import roc_auc_score

BB = os.path.dirname(os.path.abspath(__file__))

def groups(chains, K, maj):
    cnt = collections.Counter(); form = collections.defaultdict(set)
    for seq, ss in chains:
        for i in range(len(seq) - K + 1):
            w = ss[i:i+K]
            e, h, c = w.count('E'), w.count('H'), w.count('C')
            f = 'E' if e >= maj else ('H' if h >= maj else ('C' if c >= maj else None))
            if f is None: continue
            k = seq[i:i+K]; cnt[k] += 1; form[k].add(f)
    A  = [s for s, f in form.items() if 'E' in f and ({'H','C'} & f)]
    B  = [s for s, f in form.items() if f == {'E'} and cnt[s] >= 2]
    C  = [s for s, f in form.items() if 'E' not in f and cnt[s] >= 2]
    return A, B, C

def main():
    chains = json.load(open(sys.argv[1]))
    v = json.load(open(f"{BB}/out/propensity/propensity_scales.json"))["variants"]["P_as_C"]
    PA, PB, PC = v["H"]["chou_fasman"], v["E"]["chou_fasman"], v["C"]["chou_fasman"]
    AAS = sorted(PA)
    rng = np.random.default_rng(7)
    print(f"{'K':>3} {'A':>7} {'B*':>7} {'C*':>7} {'A vs B*':>9} {'A vs C*':>9}")
    for K, maj in [(5,4),(6,4),(7,5)]:
        A, B, C = groups(chains, K, maj)
        S = {a: (max(PA[a],PC[a])-1)+(PB[a]-1)-abs(max(PA[a],PC[a])-PB[a])/(max(PA[a],PC[a])+PB[a]) for a in AAS}
        sc = lambda s: np.array([sum(S[c] for c in x)/len(x) for x in s])
        pick = lambda g, n: list(rng.choice(g, min(n, len(g)), replace=False))
        a, b, c = pick(A,8000), pick(B,4000), pick(C,8000)
        sa = sc(a)
        ab = roc_auc_score(np.r_[np.ones(len(a)),np.zeros(len(b))], np.r_[sa, sc(b)])
        ac = roc_auc_score(np.r_[np.ones(len(a)),np.zeros(len(c))], np.r_[sa, sc(c)])
        print(f"{K:>3} {len(A):>7,} {len(B):>7,} {len(C):>7,} {ab:>9.4f} {ac:>9.4f}")

main()

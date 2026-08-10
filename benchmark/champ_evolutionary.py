#!/usr/bin/env python3
"""
CHAMP evolutionary track — compute core for web/champ.php (OPTIONAL second track).

Scope, deliberately narrow: a live MMseqs2 search against UniRef50 costs several
minutes even for one query (the fixed cost of loading a 32GB database dominates
over any per-query cost -- see uniref50-mmseqs-vs-psiblast memory), which is
incompatible with champ.php's synchronous request model (CORE_TIMEOUT = 20s).
So this track is served ONLY for sequences that exact-match one of the 323
benchmark proteins whose UniRef50-MMseqs profile is already cached
(pssm_cache_uniref50_mmseqs/) -- an O(1) file lookup, not a live search. Anything
else returns {"available": false} and champ.php must render that track as
unavailable rather than erroring.

Contract:
  stdin  : {"sequence": "..."}
  stdout : {"available": false} for a coverage miss, or
           {"available": true, "evolutionary_score": [...], "evolutionary_regions": [...],
            "evolutionary_threshold": t, "peptide_evolutionary_score": m,
            "channels": {"cons": [...], "pssm_beta": [...], "pssm_qn": [...]},
            "profile_db": "UniRef50 (MMseqs2)"}
           on bad input: {"error": "..."}

Deliberately mirrors chamfinder_v2.py's I/O contract and error style so
champ.php's existing run_core() plumbing can be reused for this second call
unchanged. Does NOT modify chamfinder_v2.py or level2.py/level3.py/
pssm_features.py -- imports them unmodified, per the standing "write new
variants, don't touch the reference scripts" rule.
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
for _p in (HERE, ROOT):
    if _p not in sys.path:
        sys.path.insert(0, _p)

# Must be set before pssm_features is imported -- it resolves CACHE at import time.
os.environ.setdefault(
    "CHAMFINDER_PSSM_CACHE",
    os.environ.get("CHAMP_EVO_CACHE") or os.path.join(HERE, "pssm_cache_uniref50_mmseqs"),
)

import level2                       # noqa: E402  (5 single-sequence channels, window 5)
import pssm_features as pf          # noqa: E402  (3 evolutionary channels, window 5)
from chamfinder_v2 import PROPENSITY  # noqa: E402  (sequence validation alphabet)

MAX_LEN = 20000

COEF_PATH = os.environ.get("CHAMP_EVO_COEF") or os.path.join(HERE, "v3_evolutionary_production_coef.json")
with open(COEF_PATH) as _fh:
    _MODEL = json.load(_fh)
CHANNELS = _MODEL["channels"]        # order: 5 v2 channels then cons, pssm_beta, pssm_qn


def score_profile(P2, P3, n):
    out = []
    for i in range(n):
        z = _MODEL["intercept"]
        for c in level2.CHANNELS:
            z += _MODEL["coef"][c] * (P2[c][i] - _MODEL["mean"][c]) / _MODEL["std"][c]
        for c in pf.PSSM_CHANNELS:
            z += _MODEL["coef"][c] * (P3[c][i] - _MODEL["mean"][c]) / _MODEL["std"][c]
        out.append(1.0 / (1.0 + math.exp(-z)))
    return out


def to_regions(mask):
    regions = []; start = None
    for i, hit in enumerate(mask):
        if hit and start is None:
            start = i
        elif not hit and start is not None:
            regions.append([start + 1, i]); start = None
    if start is not None:
        regions.append([start + 1, len(mask)])
    return regions


def build_result(seq):
    P3 = pf.profiles(seq)
    if P3 is None:
        return {"available": False}
    P2 = level2.profiles(seq)
    n = len(seq)
    score = score_profile(P2, P3, n)
    mask = [1 if s > _MODEL["threshold"] else 0 for s in score]
    return {
        "available": True,
        "evolutionary_score": [round(s, 4) for s in score],
        "evolutionary_regions": to_regions(mask),
        "evolutionary_threshold": _MODEL["threshold"],
        "peptide_evolutionary_score": round(max(score), 4),
        "channels": {
            "cons": [round(x, 3) for x in P3["cons"]],
            "pssm_beta": [round(x, 3) for x in P3["pssm_beta"]],
            "pssm_qn": [round(x, 3) for x in P3["pssm_qn"]],
        },
        "profile_db": "UniRef50 (MMseqs2)",
    }


def main():
    try:
        req = json.load(sys.stdin)
        if not isinstance(req, dict):
            raise ValueError("request must be a JSON object")
        seq = req.get("sequence")
        if not isinstance(seq, str) or seq == "":
            raise ValueError("sequence is missing or empty")
        seq = seq.strip().upper()
        bad = sorted({c for c in seq if c not in PROPENSITY})
        if bad:
            raise ValueError("sequence contains non-standard amino acids: " + " ".join(bad))
        if len(seq) > MAX_LEN:
            raise ValueError("sequence longer than %d residues" % MAX_LEN)
    except (ValueError, TypeError, json.JSONDecodeError) as exc:
        json.dump({"error": str(exc)}, sys.stdout)
        return 1
    json.dump(build_result(seq), sys.stdout)
    return 0


if __name__ == "__main__":
    sys.exit(main())

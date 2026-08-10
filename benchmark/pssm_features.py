#!/usr/bin/env python3
"""
Level-3 evolutionary channels, derived from the cached PSI-BLAST PSSMs.

Three per-residue channels, then smoothed with EXACTLY the same windowed mean as
level2.py (window 5, edge-truncated) so they are directly comparable to the
existing beta / qn / lowcx channels:

  cons       per-position information content, in bits, straight from the PSSM
             (0 = no constraint, up to log2(20)=4.32 = fully conserved column)
  pssm_beta  sum_aa p(aa | position) * PROPENSITY[aa]
             the beta propensity of the evolutionary PROFILE rather than of the
             single observed residue
  pssm_qn    p(Q) + p(N) at the position
             profile-weighted Q/N richness -- the prion-regime signal that
             carried Level 2, now averaged over the alignment

A sequence with no usable PSSM yields None; callers must drop it and report it as
a coverage gap. Nothing is imputed here.
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

# Which database's profiles to read. Set CHAMFINDER_PSSM_CACHE to point the whole
# Level-3 analysis at a different database's cache (e.g. the UniRef50 run) without
# touching the SwissProt results, so the two are directly comparable.
CACHE = os.environ.get("CHAMFINDER_PSSM_CACHE") or os.path.join(HERE, "pssm_cache")

# chamfinder.py lives at the repo ROOT, not inside benchmark/. level2.py only
# adds benchmark/ to sys.path, which is why it cannot import the core in this
# checkout; we add both so the real, unmodified core is the one used.
for _p in (HERE, ROOT):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from pssm_build import PSSM_AA, seq_key   # noqa: E402  (column order + cache key)
from chamfinder import PROPENSITY          # noqa: E402  (v1 beta scale, unchanged)

PSSM_CHANNELS = ["cons", "pssm_beta", "pssm_qn"]
WIN = 5
MAX_INFO = math.log2(20)

_I_Q = PSSM_AA.index("Q")
_I_N = PSSM_AA.index("N")
# beta propensity laid out in PSSM column order, so it dots straight onto p(aa)
_BETA_VEC = [PROPENSITY[a] for a in PSSM_AA]


def _win_mean(vals, i, half, n):
    """Identical to level2.py::_win_mean -- window 5, truncated at the termini."""
    lo = max(0, i - half)
    hi = min(n - 1, i + half)
    return sum(vals[lo:hi + 1]) / (hi - lo + 1)


def load_cached(seq):
    """-> parsed PSSM dict for this sequence, or None if absent/failed."""
    path = os.path.join(CACHE, seq_key(seq) + ".json")
    if not os.path.exists(path):
        return None
    with open(path) as fh:
        rec = json.load(fh)
    return rec.get("pssm")


def raw_channels(pssm):
    """Un-smoothed per-position values for the three evolutionary channels."""
    cons, pbeta, pqn = [], [], []
    for p, info in zip(pssm["pct"], pssm["info"]):
        cons.append(info)
        pbeta.append(sum(pi * bi for pi, bi in zip(p, _BETA_VEC)))
        pqn.append(p[_I_Q] + p[_I_N])
    return {"cons": cons, "pssm_beta": pbeta, "pssm_qn": pqn}


def is_degenerate(pssm):
    """True when PSI-BLAST returned no usable alignment.

    Such a run still writes a structurally valid PSSM, but every column has zero
    information content and the channels come out constant along the whole
    sequence. Treating that as a real profile would be wrong twice over: it
    contributes no within-protein signal, and being constant per protein it can
    act as a weak protein identifier under GroupKFold. We count it as a coverage
    gap instead.
    """
    return max(pssm["info"]) <= 1e-9


def status_of(seq):
    """-> 'ok' | 'missing' | 'degenerate' for one sequence."""
    pssm = load_cached(seq)
    if not pssm or len(pssm["pct"]) != len(seq):
        return "missing"
    return "degenerate" if is_degenerate(pssm) else "ok"


def profiles(seq):
    """Windowed evolutionary channels for `seq`, or None when unusable.

    Returns {channel: [value per residue]} with len == len(seq). Returns None for
    both absent and degenerate profiles -- callers must drop those proteins and
    report them as coverage gaps. Nothing is imputed.
    """
    pssm = load_cached(seq)
    if not pssm:
        return None
    if len(pssm["pct"]) != len(seq):
        # length disagreement means the cache entry is not this sequence
        return None
    if is_degenerate(pssm):
        return None
    raw = raw_channels(pssm)
    n = len(seq)
    half = WIN // 2
    return {c: [_win_mean(raw[c], i, half, n) for i in range(n)]
            for c in PSSM_CHANNELS}


def coverage(seqs):
    """-> dict with the usable sequences and a breakdown of the gaps."""
    have, missing, degenerate = [], [], []
    for s in seqs:
        st = status_of(s)
        (have if st == "ok" else missing if st == "missing" else degenerate).append(s)
    return {"usable": have, "missing": missing, "degenerate": degenerate}


def sanity_check(seq):
    """Assert the channels sit in their theoretical ranges. Returns a dict."""
    P = profiles(seq)
    if P is None:
        return None
    lo_b, hi_b = min(PROPENSITY.values()), max(PROPENSITY.values())
    assert all(0.0 <= v <= MAX_INFO + 1e-9 for v in P["cons"]), "cons out of [0, log2 20]"
    assert all(lo_b - 1e-9 <= v <= hi_b + 1e-9 for v in P["pssm_beta"]), "pssm_beta outside PROPENSITY range"
    assert all(0.0 <= v <= 1.0 + 1e-9 for v in P["pssm_qn"]), "pssm_qn out of [0,1]"
    return {c: (round(min(P[c]), 4), round(max(P[c]), 4)) for c in PSSM_CHANNELS}

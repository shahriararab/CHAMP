#!/usr/bin/env python3
"""
ChamFinder v2 compute core (Level 2) — single-sequence, standard library only.

Extends the v1 beta-propensity core with four complementary per-residue channels
and an interpretable logistic combiner, so it covers BOTH aggregation regimes:
the classic beta-driven amyloid core AND the Q/N-rich / low-complexity prion-like
regime that a pure beta scale (and TANGO, AGGRESCAN, FoldAmyloid) miss.

Contract (same style as chamfinder.py):
  stdin  : {"sequence": "...", "window": 5}   (window optional, default 5)
  stdout : per-residue profiles + regions; on bad input {"error": "..."}

Channels (windowed mean, exact/first-principles scales):
  beta   : ChamFinder extended-structure propensity (v1 core; PROPENSITY)
  hydro  : Kyte-Doolittle hydropathy
  charge : signed net charge (D,E -1; K,R +1; H +0.1)
  qn     : Gln+Asn fraction (prion-like / Q-N richness)   <- dominant new signal
  lowcx  : low-complexity = 1 - Shannon_entropy(window)/log2(20)

v2 score = logistic( sum_k coef_k * (channel_k - mean_k)/std_k + intercept ),
coefficients fit on AmyPro+CPAD-APR residues (balanced LABEL classes -- sklearn
class_weight='balanced' over aggregating vs non-aggregating residues, NOT over
AmyPro's biological classes) and validated by
grouped and cross-dataset CV (functional-prion AUC 0.37 -> 0.74; see LEVEL2_REPORT).

Validation of the combiner is external (out-of-fold / cross-dataset); the shipped
coefficients are the production fit on all residue data.
"""
import json
import math
import sys

PROPENSITY = {
    'A': -0.15, 'R': -0.08, 'N': -0.31, 'D': -0.51, 'C':  0.55,
    'Q': -0.19, 'E': -0.28, 'G': -0.11, 'H':  0.01, 'I':  0.93,
    'L':  0.33, 'K': -0.24, 'M':  0.12, 'F':  0.59, 'P': -0.40,
    'S': -0.03, 'T':  0.40, 'W':  0.52, 'Y':  0.58, 'V':  1.10,
}
KD = {'I': 4.5, 'V': 4.2, 'L': 3.8, 'F': 2.8, 'C': 2.5, 'M': 1.9, 'A': 1.8,
      'G': -0.4, 'T': -0.7, 'S': -0.8, 'W': -0.9, 'Y': -1.3, 'P': -1.6,
      'H': -3.2, 'E': -3.5, 'Q': -3.5, 'D': -3.5, 'N': -3.5, 'K': -3.9, 'R': -4.5}
CHG = {'D': -1.0, 'E': -1.0, 'K': 1.0, 'R': 1.0, 'H': 0.1}

# --- production combiner (fit on AmyPro+CPAD-APR residues; see v2_production_coef.json)
CH = ["beta", "hydro", "charge", "qn", "lowcx"]
MEAN = {"beta": 0.085, "hydro": -0.4614, "charge": -0.0125, "qn": 0.1049, "lowcx": 0.5371}
STD = {"beta": 0.2046, "hydro": 1.3603, "charge": 0.2121, "qn": 0.1546, "lowcx": 0.0847}
COEF = {"beta": 0.166, "hydro": 0.1686, "charge": 0.1106, "qn": 0.5224, "lowcx": 0.1742}
INTERCEPT = -0.1509
# --- thresholds, all three recalibrated 2026-08-20 under one protocol
# (benchmark/level6_threshold_calibration.py -> out/level6/threshold_calibration.json):
# 5-fold CV on the track's own dataset, scored with THIS module's functions;
# threshold = MCC maximum on each training fold, applied unchanged to the held-out
# fold; the shipped value is the mean of the five training-fold optima. Metrics
# quoted below are out-of-fold. Peptide sets use StratifiedKFold, residue sets
# GroupKFold by protein.
#
# The fold-refit variant of the same protocol is a DIAGNOSTIC, not a deployment
# value: refitting per fold moves the intercept, so its optimum (0.7035 for the
# amyloid track) belongs to a model that is not the one shipped here.
V2_THRESHOLD = 0.7745        # held-out MCC 0.168, P 0.387, R 0.107 (AmyPro+CPAD-APR)
BETA_THRESHOLD = 0.4349      # PEPTIDE ONLY -- held-out MCC 0.491, P 0.608, R 0.808
                             # on WaltzDB. There is deliberately NO protein-level
                             # beta threshold: this scale's residue-level AUC is
                             # 0.498 on AmyPro and 0.520 on CPAD-APR, i.e. chance,
                             # and forcing an MCC optimum there is degenerate --
                             # every fold runs to 0.9058 with recall 0.003. Above
                             # the peptide boundary the beta profile is a
                             # descriptive sequence property, not a classifier,
                             # and the web layer suppresses its segment calls.

# --- dedicated AMYLOID-CORE track (beta + hydrophobicity), fit on WaltzDB amyloid
# hexapeptides; validated CPAD 0.81, CPAD-WaltzDB-free 0.78, AmyPro beta-amyloid
# classes 0.60. Identifies amyloid-fibril-prone segments specifically.
AMY_CH = ["beta", "hydro"]
AMY_MEAN = {"beta": 0.391, "hydro": 1.057}
AMY_STD = {"beta": 0.314, "hydro": 1.714}
AMY_COEF = {"beta": 1.084, "hydro": 0.501}
AMY_INTERCEPT = -0.848
AMY_THRESHOLD = 0.3845       # held-out MCC 0.513, P 0.642, R 0.777 (WaltzDB)

WINDOWS = (3, 5, 7)
MAX_LEN = 20000


def _wmean(vals, i, half, n):
    lo = max(0, i - half); hi = min(n - 1, i + half)
    return sum(vals[lo:hi + 1]) / (hi - lo + 1)


def channel_profiles(seq, window):
    n = len(seq); half = window // 2
    beta = [PROPENSITY[c] for c in seq]
    hyd = [KD[c] for c in seq]
    chg = [CHG.get(c, 0.0) for c in seq]
    qn = [1.0 if c in "QN" else 0.0 for c in seq]
    P = {c: [] for c in CH}
    for i in range(n):
        P["beta"].append(_wmean(beta, i, half, n))
        P["hydro"].append(_wmean(hyd, i, half, n))
        P["charge"].append(_wmean(chg, i, half, n))
        P["qn"].append(_wmean(qn, i, half, n))
        lo = max(0, i - half); hi = min(n - 1, i + half)
        w = seq[lo:hi + 1]; cnt = {}
        for c in w:
            cnt[c] = cnt.get(c, 0) + 1
        H = -sum((k / len(w)) * math.log2(k / len(w)) for k in cnt.values())
        P["lowcx"].append(1.0 - H / math.log2(20))
    return P


def v2_profile(P, n):
    out = []
    for i in range(n):
        z = INTERCEPT
        for c in CH:
            z += COEF[c] * (P[c][i] - MEAN[c]) / STD[c]
        out.append(1.0 / (1.0 + math.exp(-z)))
    return out


def amyloid_profile(P, n):
    """Per-residue amyloid-fibril-core propensity (beta + hydrophobicity)."""
    out = []
    for i in range(n):
        z = AMY_INTERCEPT
        for c in AMY_CH:
            z += AMY_COEF[c] * (P[c][i] - AMY_MEAN[c]) / AMY_STD[c]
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


def build_result(seq, window):
    n = len(seq)
    P = channel_profiles(seq, window)
    v2 = v2_profile(P, n)
    amy = amyloid_profile(P, n)
    beta = P["beta"]
    v2_mask = [1 if s > V2_THRESHOLD else 0 for s in v2]
    amy_mask = [1 if s > AMY_THRESHOLD else 0 for s in amy]
    beta_mask = [1 if b > BETA_THRESHOLD else 0 for b in beta]
    return {
        "n": n, "window": window, "sequence": seq,
        # amyloid-fibril-core track (beta+hydrophobicity): the amyloidogenic segment
        "amyloid_core_score": [round(s, 4) for s in amy],
        "amyloid_regions": to_regions(amy_mask),
        "amyloid_threshold": AMY_THRESHOLD,
        "peptide_amyloid_score": round(max(amy), 4),
        # v2 combined (prion-aware) aggregation track
        "v2_score": [round(s, 4) for s in v2],
        "v2_regions": to_regions(v2_mask),
        "v2_threshold": V2_THRESHOLD,
        "peptide_v2_score": round(max(v2), 4),
        # classic beta track
        "beta_profile": [round(b, 3) for b in beta],
        "beta_regions": to_regions(beta_mask),
        "beta_threshold": BETA_THRESHOLD,
        "channels": {c: [round(x, 3) for x in P[c]] for c in CH},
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
        window = req.get("window", 5)
        if window not in WINDOWS:
            raise ValueError("window must be one of %s" % (", ".join(map(str, WINDOWS))))
        if len(seq) < window:
            window = len(seq) if len(seq) % 2 else len(seq) - 1
    except (ValueError, TypeError, json.JSONDecodeError) as exc:
        json.dump({"error": str(exc)}, sys.stdout)
        return 1
    json.dump(build_result(seq, window), sys.stdout)
    return 0


if __name__ == "__main__":
    sys.exit(main())

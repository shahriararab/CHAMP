#!/usr/bin/env python3
"""
ChamFinder compute core (PROTEUS).

Identifies chameleon / aggregation-prone segments in a protein sequence from
per-residue extended-structure (beta) propensities, using the sliding-window
averaging scheme of the original ChamFinder web server
(Nouri & Arab, Bioinformatics Research Group, Tarbiat Modares University).

Contract
--------
stdin  : one JSON object  {"sequence": "...", "window": 3|5|7, "threshold": float}
stdout : one JSON object  (see build_result); on bad input, {"error": "..."}
exit   : 0 on success, 1 on a rejected/failed request

The process is spawned WITHOUT a shell by the PHP front controller
(/var/www/proteus-cmm/chamfinder/chamfinder.php), reads only stdin, writes only
stdout, touches no files and needs no network. Standard library only.

Differences from the legacy chamfinder.py (deliberate, see "Method notes" on
the web page):
  1. Window 5 averaged a truncated final window (`while i < len-3`, which lets
     the last window run past the end of the sequence and be averaged over 4
     residues instead of 5). Windows 3 and 7 were correct. Every window is now
     full-length or not scored at all.
  2. The legacy thresholds were inconsistent between window sizes: window 3
     flagged any mean > 0 while windows 5 and 7 used > 0.16. The threshold is
     now a single explicit parameter (0.035 by default for all window sizes;
     it was 0.16 while the pre-2026-08-24 scale shipped -- see the scale note
     below, and do not compare the two numbers directly).
  3. The reported propensity is the residue's own window mean. The legacy code
     printed the rectified value at the index of the *dilated* mask, so
     residues pulled in by the dilation step were reported with a propensity of
     0 -- a number that was neither their window mean nor the reason they were
     selected. Residues too close to a terminus to carry a full window have no
     window mean and are reported as null.
  4. The dilation step now covers the whole sequence. The legacy mask was seeded
     with half a window of hard zeros and its loop stopped early, so neither the
     first 1-3 nor the last 2-6 residues could ever be called chameleon, however
     strong the propensity of the segment they belong to.
  5. The threshold is applied to the window mean itself. The legacy code rounded
     the mean to two decimals first, so a segment averaging 0.164 was rejected
     while an identical segment averaging 0.165 was accepted. Rounding is now
     applied only to the reported numbers, never to the decision.
  6. `import numpy as np` inside the window-7 branch was unused but made numpy a
     hard dependency of the default option: on a host without numpy the tool
     silently reported "no chameleon residue found". Removed.
"""

import json
import sys

# Chameleon propensity scale. Regenerated 2026-08-24 by
# benchmark/build_chameleon_scale.py -- do not edit these numbers by hand; run
# that script and paste what it emits.
#
# Derived from PISCES cullpdb_pc25_res1.8 (25% sequence identity, <= 1.8 A,
# X-ray only): 6,960 chains, 1,659,688 residues, mkdssp 4.x, DSSP states reduced
# H,G,I -> helix / E,B -> extended / T,S,blank,P -> coil. Chou-Fasman
# propensities are combined per residue by
#
#     P(R) = (m - 1) + (P_beta - 1) - |m - P_beta| / (m + P_beta),  m = max(P_a, P_c)
#
# the last term being a normalised distance penalty, so a residue scores high
# only when its two propensities are both above 1 AND close together.
#
# This REPLACES the scale that shipped until 2026-08-24. That scale came from an
# implementation which dropped the absolute value above, turning the penalty into
# a beta-dominance bonus; it correlated with beta propensity alone at r = 0.987
# and ranked valine first even though valine's helix and coil propensities are
# both below 1. The two scales correlate at r = 0.923. Because the new scale has
# a much smaller positive range (max 0.45 vs 1.10) and a lower mean, THRESHOLDS
# DO NOT CARRY OVER: the default moved from 0.16 to 0.035, which is both the
# MCC-optimal point on ChSeq chameleon detection (0.034) and the value that
# reproduces the old operating point (0.031).
PROPENSITY = {
    'A': -0.15, 'R': -0.03, 'N': -0.31, 'D': -0.48, 'C':  0.11,
    'Q': -0.20, 'E': -0.25, 'G': -0.08, 'H':  0.06, 'I':  0.45,
    'L':  0.34, 'K': -0.22, 'M':  0.15, 'F':  0.23, 'P': -0.38,
    'S': -0.06, 'T':  0.26, 'W':  0.27, 'Y':  0.21, 'V':  0.34,
}

WINDOWS = (3, 5, 7)
MAX_LEN = 20000


def analyse(sequence, window, threshold):
    """Return the per-residue analysis for one sequence.

    Three stages, matching the published method:
      1. map each residue to its propensity;
      2. slide a window of `window` residues, assign the arithmetic mean to the
         window's central residue (residues nearer a terminus than half a window
         get no mean -- there is no full window to centre on them);
      3. flag centres whose mean exceeds `threshold`, then dilate each flag over
         its own window, so a flagged centre marks the whole segment it summarises.
    """
    n = len(sequence)
    half = window // 2

    values = [PROPENSITY[ch] for ch in sequence]

    means = [None] * n
    for centre in range(half, n - half):
        chunk = values[centre - half: centre + half + 1]
        means[centre] = sum(chunk) / len(chunk)

    flags = [1 if (m is not None and m > threshold) else 0 for m in means]

    chameleon = [0] * n
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n - 1, i + half)
        if any(flags[lo: hi + 1]):
            chameleon[i] = 1

    return means, flags, chameleon


def to_regions(chameleon):
    """Contiguous runs of chameleon residues as inclusive 1-based [start, end]."""
    regions = []
    start = None
    for i, hit in enumerate(chameleon):
        if hit and start is None:
            start = i
        elif not hit and start is not None:
            regions.append([start + 1, i])
            start = None
    if start is not None:
        regions.append([start + 1, len(chameleon)])
    return regions


def build_result(sequence, window, threshold):
    means, flags, chameleon = analyse(sequence, window, threshold)
    regions = to_regions(chameleon)
    return {
        'n': len(sequence),
        'window': window,
        'threshold': threshold,
        'sequence': sequence,
        # `mean` is the residue's own window mean (null at the termini, where no
        # full window can be centred). `flag` marks the centres that exceeded the
        # threshold; `chameleon` is `flag` dilated over the window.
        'mean': [None if m is None else round(m, 2) for m in means],
        'flag': flags,
        'chameleon': chameleon,
        'regions': regions,
        'count': sum(chameleon),
        'scored_from': min((i + 1 for i, m in enumerate(means) if m is not None), default=0),
        'scored_to': max((i + 1 for i, m in enumerate(means) if m is not None), default=0),
    }


def main():
    try:
        request = json.load(sys.stdin)
        if not isinstance(request, dict):
            raise ValueError('request must be a JSON object')

        sequence = request.get('sequence')
        if not isinstance(sequence, str) or sequence == '':
            raise ValueError('sequence is missing or empty')
        sequence = sequence.strip().upper()

        bad = sorted({ch for ch in sequence if ch not in PROPENSITY})
        if bad:
            raise ValueError('sequence contains characters outside the standard 20 '
                             'amino acids: ' + ' '.join(bad))
        if len(sequence) > MAX_LEN:
            raise ValueError('sequence is longer than %d residues' % MAX_LEN)

        window = request.get('window')
        if window not in WINDOWS:
            raise ValueError('window must be one of %s' % (', '.join(map(str, WINDOWS))))
        if len(sequence) < window:
            raise ValueError('sequence is shorter than the %d-residue window' % window)

        threshold = request.get('threshold', 0.035)
        if not isinstance(threshold, (int, float)) or isinstance(threshold, bool):
            raise ValueError('threshold must be a number')
        threshold = float(threshold)
        if not (-2.0 <= threshold <= 2.0):
            raise ValueError('threshold must be between -2 and 2')

    except (ValueError, TypeError, json.JSONDecodeError) as exc:
        json.dump({'error': str(exc)}, sys.stdout)
        return 1

    json.dump(build_result(sequence, window, threshold), sys.stdout)
    return 0


if __name__ == '__main__':
    sys.exit(main())

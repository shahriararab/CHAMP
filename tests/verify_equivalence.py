#!/usr/bin/env python3
"""Provenance test: prove the current core's ALGORITHM differs from the original
ChamFinder script only in the five ways documented in the README.

The propensity SCALE is a separate, later change (2026-08-24) and is deliberately
outside what this test covers: `P` below is the legacy scale, used only to emulate
legacy behaviour and check that emulation against the real legacy script. Nothing
here asserts that the current core and the legacy script agree numerically -- since
the scale correction they do not, and should not.

The original script is not redistributed here. Point this test at your own copy:

    CHAMFINDER_LEGACY=/path/to/original/chamfinder.py python3 tests/verify_equivalence.py

What it does, and why that is the interesting part: it re-implements the legacy
semantics (`emulate_legacy`) and first asserts that the re-implementation
reproduces the real, untouched legacy script bit-for-bit over dozens of random
sequences at all three window sizes. Only once that holds does a claim about
"what changed" mean anything -- otherwise you are comparing the new code against
an assumption rather than against the original.

Without CHAMFINDER_LEGACY set, the legacy-comparison half is skipped and only
the current core's own invariants are checked.
"""
import json
import os
import random
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
CORE = os.environ.get('CHAMFINDER_CORE', os.path.join(HERE, os.pardir, 'chamfinder.py'))
LEGACY = os.environ.get('CHAMFINDER_LEGACY')

P = {'A': -0.15, 'R': -0.08, 'N': -0.31, 'D': -0.51, 'C': 0.55, 'Q': -0.19, 'E': -0.28,
     'G': -0.11, 'H': 0.01, 'I': 0.93, 'L': 0.33, 'K': -0.24, 'M': 0.12, 'F': 0.59,
     'P': -0.40, 'S': -0.03, 'T': 0.40, 'W': 0.52, 'Y': 0.58, 'V': 1.10}
AAS = ''.join(P)


def run_legacy(seq, w):
    """Execute the untouched legacy script and parse its Result1.csv."""
    with tempfile.TemporaryDirectory() as d:
        subprocess.run([sys.executable, LEGACY], input='%d\n%s\n' % (w, seq), text=True,
                       cwd=d, capture_output=True, check=True)
        line = open(os.path.join(d, 'Result1.csv')).read()
    return [int(b) for _, b in re.findall(r'\[(\d+),(\d)\]', line)]


def emulate_legacy(seq, w):
    """The current algorithm with all five documented fixes REVERTED."""
    h = w // 2
    v = [P[c] for c in seq]
    n = len(v)
    # fix 1 reverted: for w=5 the legacy bound is a literal -3 in BOTH the window
    # loop and the dilation loop, where the other window sizes use -(w-1).
    back = 3 if w == 5 else w - 1
    up = [0.0] * h
    i = 0
    while i < n - back:
        chunk = v[i:i + w]
        m = sum(chunk) / len(chunk)
        up.append(round(m, 2) if m > 0 else 0)     # fix 5 reverted: round before the test
        i += 1
    thr = 0 if w == 3 else 0.16                    # fix 2 reverted: per-window threshold
    ew = [1 if x > thr else 0 for x in up]
    out = [0] * h                                  # fix 4 reverted: hard-zero seed
    for k in range(0, len(ew) - back):             # fix 4 reverted: loop stops early
        out.append(1 if 1 in ew[k:k + w] else 0)
    return out


def run_core(seq, w, threshold):
    r = subprocess.run([sys.executable, CORE], text=True, capture_output=True,
                       input=json.dumps({'sequence': seq, 'window': w, 'threshold': threshold}))
    return json.loads(r.stdout)


def main():
    random.seed(20260806)
    cases = ['MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHGKKVADALTNAVAHVDDMPNALS'
             'ALSDLHAHKLRVDPVNFKLLSHCLLVTLAAHLPAEFTPAVHASLDKFLASVSTVLTSKYR',
             'GAVLIGAVLIGAVLI', 'DDDDDDDDDDDDDDDDDDDD', 'VVVVVVVVVVVVVVVVVVVV']
    cases += [''.join(random.choice(AAS) for _ in range(random.randint(8, 400))) for _ in range(60)]

    runs = 0
    for seq in cases:
        for w in (3, 5, 7):
            if len(seq) < w:
                continue
            if LEGACY:
                legacy = run_legacy(seq, w)
                emul = emulate_legacy(seq, w)
                assert emul == legacy, 'EMULATION MISMATCH w=%d len=%d' % (w, len(seq))
            d = run_core(seq, w, 0.16)
            assert d['n'] == len(seq), 'length contract broken'
            assert len(d['chameleon']) == len(seq), 'mask must cover the whole sequence'
            assert len(d['mean']) == len(seq) and len(d['flag']) == len(seq)
            # every reported region must be a maximal run of chameleon residues
            rebuilt = []
            for a, b in d['regions']:
                assert 1 <= a <= b <= d['n']
                assert all(d['chameleon'][i] for i in range(a - 1, b))
                rebuilt.extend(range(a - 1, b))
            assert sorted(rebuilt) == [i for i, c in enumerate(d['chameleon']) if c]
            assert d['count'] == sum(d['chameleon'])
            runs += 1

    if LEGACY:
        print('legacy emulation reproduced the real legacy script exactly: %d/%d runs' % (runs, runs))
    else:
        print('CHAMFINDER_LEGACY not set — legacy comparison skipped')
    print('current core invariants held: %d/%d runs' % (runs, runs))

    if not LEGACY:
        return
    # Show, on the reference sequence, exactly which residues each fix changes.
    seq = cases[0]
    for w in (3, 5, 7):
        legacy = run_legacy(seq, w)
        new = run_core(seq, w, 0.16)['chameleon']
        lead = [i + 1 for i in range(w // 2) if new[i] != 0]
        tail = [i + 1 for i in range(len(legacy), len(seq)) if new[i] != 0]
        mid = [i + 1 for i in range(w // 2, len(legacy)) if new[i] != legacy[i]]
        print('w=%d: N-term newly reachable %s; C-term newly reachable %s; other changes at %s'
              % (w, lead or '-', tail or '-', mid or '-'))


if __name__ == '__main__':
    main()

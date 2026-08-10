#!/usr/bin/env python3
"""
Build and cache PSI-BLAST PSSMs for the ChamFinder Level-3 (evolutionary) channel.

One PSSM per UNIQUE sequence, cached under benchmark/pssm_cache/ keyed by the
sha256 of the uppercased sequence, so re-runs are free and the heavy step is
done exactly once.

PSI-BLAST settings follow the Level-3 task spec:
    -num_iterations 3   -evalue 1e-3

The ASCII PSSM written by `-out_ascii_pssm` has, per position:
    col 0        position index
    col 1        query residue
    cols 2-21    log-odds scores            (the 20 aa, in PSSM_AA order)
    cols 22-41   weighted observed percent  (the 20 aa, integers summing to ~100)
    col 42       information content (bits)
    col 43       gapless match column weight
We keep the observed-percentage block and the information content, which is all
the Level-3 features need (see pssm_features.py).

Sequences with no PSSM (PSI-BLAST failure, or too few hits for a profile) are
recorded in the cache as a null marker so they are reported as coverage gaps
rather than silently imputed.
"""
import argparse
import csv
import hashlib
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))

# Cache directory is selectable so profiles from different databases never mix.
# SwissProt lives in the default `pssm_cache/`; UniRef50 gets its own directory,
# which keeps the two runs directly comparable instead of one overwriting the
# other. Override with --cache or CHAMFINDER_PSSM_CACHE.
CACHE = os.environ.get("CHAMFINDER_PSSM_CACHE") or os.path.join(HERE, "pssm_cache")

# Column order used by BLAST+ in the ASCII PSSM header.
PSSM_AA = "ARNDCQEGHILKMFPSTWYV"


def seq_key(seq):
    return hashlib.sha256(seq.strip().upper().encode()).hexdigest()


def parse_ascii_pssm(path):
    """-> {'seq': str, 'pct': [[20 floats] per position], 'info': [float]}"""
    rows, seq = [], []
    with open(path) as fh:
        for line in fh:
            parts = line.split()
            # data lines: index, residue, 20 log-odds, 20 percentages, info, weight
            if len(parts) < 44 or not parts[0].isdigit() or len(parts[1]) != 1:
                continue
            seq.append(parts[1])
            pct = [float(x) for x in parts[22:42]]
            tot = sum(pct)
            # normalise to a probability vector; fall back to uniform if empty
            pct = [p / tot for p in pct] if tot > 0 else [1.0 / 20] * 20
            rows.append({"pct": pct, "info": float(parts[42])})
    if not rows:
        return None
    return {"seq": "".join(seq),
            "pct": [r["pct"] for r in rows],
            "info": [r["info"] for r in rows]}


def build_one(seq, db, threads=4, timeout=3600):
    """Run PSI-BLAST for one sequence; return parsed PSSM dict or None."""
    with tempfile.TemporaryDirectory() as td:
        fa = os.path.join(td, "q.fa")
        pssm = os.path.join(td, "q.pssm")
        with open(fa, "w") as fh:
            fh.write(">q\n%s\n" % seq)
        cmd = ["psiblast", "-query", fa, "-db", db,
               "-num_iterations", "3", "-evalue", "1e-3",
               "-out_ascii_pssm", pssm, "-out", os.devnull,
               "-num_threads", str(threads)]
        try:
            p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
        except subprocess.TimeoutExpired:
            return None, "timeout"
        if not os.path.exists(pssm):
            err = (p.stderr or "").strip().splitlines()
            return None, (err[-1][:200] if err else "no pssm produced")
        parsed = parse_ascii_pssm(pssm)
        return parsed, ("ok" if parsed else "unparsable pssm")


def collect_sequences(paths):
    """Unique sequences across the given residue-level CSVs."""
    seqs = {}
    for p in paths:
        with open(p) as fh:
            for r in csv.DictReader(fh):
                s = r["sequence"].strip().upper()
                if s:
                    seqs.setdefault(s, []).append(os.path.basename(p))
    return seqs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inputs", nargs="+", required=True,
                    help="residue-level CSVs with a 'sequence' column")
    ap.add_argument("--db", required=True, help="BLAST db path (e.g. ~/blastdb/swissprot)")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--limit", type=int, default=0, help="stop after N new sequences (0=all)")
    ap.add_argument("--cache", default=None,
                    help="cache dir (default pssm_cache/; use a separate one per database)")
    a = ap.parse_args()

    global CACHE
    if a.cache:
        CACHE = a.cache
    os.makedirs(CACHE, exist_ok=True)
    print("cache dir: %s" % CACHE, flush=True)

    # Repair pass: drop any cache entry that does not parse, plus leftover .tmp
    # files. Needed because a run killed mid-write (before the atomic-write fix,
    # or by a hard power-off) can leave a truncated record that resume would
    # otherwise skip as "done".
    bad = 0
    for f in os.listdir(CACHE):
        p = os.path.join(CACHE, f)
        if f.endswith(".tmp"):
            os.remove(p); bad += 1; continue
        if not f.endswith(".json"):
            continue
        try:
            with open(p) as fh:
                json.load(fh)
        except (ValueError, OSError):
            os.remove(p); bad += 1
    if bad:
        print("repaired cache: removed %d incomplete/corrupt entries (will be redone)"
              % bad, flush=True)
    seqs = collect_sequences(a.inputs)
    print("unique sequences to profile: %d" % len(seqs), flush=True)

    done = fail = skipped = 0
    for i, (s, srcs) in enumerate(sorted(seqs.items(), key=lambda kv: len(kv[0])), 1):
        k = seq_key(s)
        out = os.path.join(CACHE, k + ".json")
        if os.path.exists(out):
            skipped += 1
            continue
        if a.limit and done + fail >= a.limit:
            break
        parsed, status = build_one(s, a.db, a.threads)
        rec = {"key": k, "len": len(s), "sources": sorted(set(srcs)), "status": status,
               "pssm": parsed}
        # Atomic write: a kill in the middle of json.dump would otherwise leave a
        # truncated file that resume treats as "already done" (it only checks
        # existence), silently dropping that protein from the analysis. Write to a
        # temp file in the same directory, then rename -- rename is atomic, so the
        # cache only ever contains complete records.
        tmp = out + ".tmp"
        with open(tmp, "w") as fh:
            json.dump(rec, fh)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp, out)
        if parsed:
            done += 1
        else:
            fail += 1
        if (done + fail) % 10 == 0 or len(s) > 1500:
            print("  [%d/%d] len=%d  ok=%d fail=%d cached=%d"
                  % (i, len(seqs), len(s), done, fail, skipped), flush=True)

    print("PSSMs built: %d new, %d failed, %d already cached" % (done, fail, skipped))


if __name__ == "__main__":
    sys.exit(main())

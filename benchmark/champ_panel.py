#!/usr/bin/env python3
"""
CHAMP construct-panel core - compare a set of constructs against a wild type.

A multi-record FASTA whose records are constructs of ONE protein is not the same
problem as a batch of unrelated sequences. The question is not "what does each
one score" but "where these constructs differ from the wild type, does the
aggregation pattern change". So this core:

  1. scores every record with chamfinder_v2 (the same core the single-sequence
     page uses, unmodified);
  2. aligns every construct to the FIRST record, which is the wild type, so that
     everything downstream is reported in WILD-TYPE residue numbering;
  3. reports, per construct and per track, what the sequence differences did to
     the profile and to the segment calls.

Contract:
  stdin  : {"records":[{"name":..,"seq":..}, ...],   # records[0] is the wild type
            "window":5,
            "min_region_len":5,      # segment floor, decided by the web layer
            "v2_min_len":15,         # prion-track domain floor, likewise
            "epsilon":0.05,          # smallest score change worth reporting
            "min_identity":0.4,      # below this a record is not comparable
            "track_policy":{"amyloid":"calls","v2":"calls","cham":"profile_only"},
            "alignment_out":"/path/alignment.fasta"}   # optional
  stdout : the panel result, or {"error": "..."}

WHY THE POLICY COMES IN RATHER THAN BEING DECIDED HERE
chamfinder_v2.py emits raw profiles and raw regions and nothing else; the rules
that decide which of those may be READ as calls (the segment length floor, the
prion track's length domain, the chameleon track being profile-only on proteins) live
in the web layer on purpose, and are documented there. Re-deriving them here
would put the same policy in two places, where they would drift. They arrive as
parameters instead, and this file only obeys them.

WHY THE DELTA IS STORED SPARSELY
Every track is a windowed mean, so a substitution at position p can only move the
profile inside [p-half, p+half], and an indel can only move it around its own
junction: after the junction the construct's own residues are unchanged, so its
own windowed values are unchanged too. The difference against the wild type is
therefore ZERO almost everywhere, and storing it densely for 1000 constructs
would cost tens of megabytes to say nothing. Only the non-zero positions are
kept. The full construct profile is never stored at all: re-running the core on
one sequence costs about 6 ms, so the per-construct detail page and its CSV/JSON
downloads are regenerated on demand instead.

WHAT IS LOCAL AND WHAT IS NOT
The SCORE change is always local, for the reason above. The CALL change need not
be: if a construct's difference falls inside a run that was above threshold, it
can split that run in two, and each half may then fall under the length floor, so
a segment can be lost at positions whose score did not move at all. Both are
reported, separately, because conflating them would misdescribe the result.
"""
import json
import os
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import chamfinder_v2 as core

# Tracks compared here, and the chamfinder_v2 keys they live under. The
# evolutionary track is deliberately absent: it only covers the 323 benchmark
# sequences, so on a panel of constructs it would be unavailable for every row
# but the occasional wild type, which is noise rather than information.
TRACKS = {
    "amyloid": {"score": "amyloid_core_score", "region": "amyloid_regions",
                "thresh": "amyloid_threshold", "peptide": "peptide_amyloid_score"},
    "v2":      {"score": "v2_score", "region": "v2_regions",
                "thresh": "v2_threshold", "peptide": "peptide_v2_score"},
    "cham":    {"score": "cham_profile", "region": "cham_regions",
                "thresh": "cham_threshold", "peptide": None},
}

# Ceilings for a single panel. These are DEFAULTS: champ.php owns the policy and
# passes its own values in the request (see run()), the same way it already owns
# min_region_len, v2_min_len and track_policy. They are kept here so the core
# still refuses an absurd panel when it is driven directly, from a test or from
# the command line, rather than through the web layer.
#
# Sizing, measured on proteus: scoring is O(total residues) and needle is one
# batch exec whose cost is the sum over aligned records of len(wt) * len(record),
# so both scale linearly in MAX_TOTAL for a fixed reference length. 5000000
# residues is 10000 constructs of a 500-residue protein, about 66 s of scoring
# plus 34 s of alignment. MAX_WT_LEN deliberately does NOT rise with the record
# count: alignment cost is the PRODUCT of the two lengths, so raising both would
# be a quadratic increase rather than a linear one.
MAX_RECORDS = 10000
MAX_WT_LEN = 2000
MAX_TOTAL = 5000000
NEEDLE = os.environ.get("CHAMP_NEEDLE", "/usr/bin/needle")
# Must stay BELOW champ.php's PANEL_CORE_TIMEOUT so the outer kill is the one
# that fires and the user gets the web layer's error rather than a truncated
# child. champ.php sets 600 s; this stays comfortably under it.
NEEDLE_TIMEOUT = int(os.environ.get("CHAMP_NEEDLE_TIMEOUT", "480"))
# Equal-length records are compared position by position with no alignment at
# all, which is exact for a substitution panel and is the overwhelmingly common
# case. It stops being exact if a construct happens to carry a balanced
# insertion and deletion, which positional comparison would read as a long run
# of substitutions; past this mismatch fraction the record is sent to the real
# aligner instead.
POSITIONAL_MAX_MISMATCH = 0.25
# Fewest shared residues a record must have with the reference before its
# identity means anything at all. Capped by the reference's own length, because
# a panel of hexapeptide variants is a real use of this page and a flat floor of
# ten would declare every one of its records incomparable.
MIN_OVERLAP_COLS = 10


# ------------------------------------------------------------------ alignment

def _needle_available():
    return os.path.isfile(NEEDLE) and os.access(NEEDLE, os.X_OK)


def _read_fasta(text):
    """Minimal FASTA reader. Returns [(name, seq)] preserving order and gaps."""
    out, name, buf = [], None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if name is not None:
                out.append((name, "".join(buf)))
            name, buf = line[1:].strip(), []
        elif name is not None:
            buf.append(line.strip())
    if name is not None:
        out.append((name, "".join(buf)))
    return out


def needle_align(wt, seqs, workdir):
    """Align every sequence in `seqs` against `wt` in ONE needle run.

    EMBOSS needle takes a multi-record -bsequence and aligns the single
    -asequence against each of them, which is exactly the star alignment this
    panel wants: one wild type, many constructs, one process. 1000 constructs of
    500 aa take about 3.5 s.

    Sequences are written under generated names (v0, v1, ...) rather than the
    submitter's FASTA headers. Nothing user-controlled then reaches the
    alignment file, the pairs cannot be mis-paired by a duplicated or truncated
    header, and the mapping back is by position.
    """
    if not seqs:
        return []
    apath = os.path.join(workdir, "wt.fa")
    bpath = os.path.join(workdir, "variants.fa")
    opath = os.path.join(workdir, "aln.fa")
    with open(apath, "w") as fh:
        fh.write(">wt\n%s\n" % wt)
    with open(bpath, "w") as fh:
        for i, s in enumerate(seqs):
            fh.write(">v%d\n%s\n" % (i, s))
    subprocess.run(
        [NEEDLE, "-asequence", apath, "-bsequence", bpath,
         "-gapopen", "10", "-gapextend", "0.5",
         "-aformat3", "fasta", "-outfile", opath, "-auto"],
        stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
        timeout=NEEDLE_TIMEOUT, check=True)
    with open(opath) as fh:
        recs = _read_fasta(fh.read())
    if len(recs) != 2 * len(seqs):
        raise RuntimeError("aligner returned %d records for %d pairs"
                           % (len(recs), len(seqs)))
    return [(recs[2 * i][1].upper(), recs[2 * i + 1][1].upper())
            for i in range(len(seqs))]


def trivial_align(wt, var):
    """Resolve a pure terminal or internal indel by trimming, with no DP.

    Constructs are usually the wild type with one piece removed or one piece
    added. After trimming the common prefix and the common suffix, one side of
    what is left is empty, and the alignment is then forced: there is exactly
    one way to place a gap. Returns None when both sides still hold residues,
    which is the case that needs a real aligner.
    """
    if wt == var:
        return wt, var
    i = 0
    while i < len(wt) and i < len(var) and wt[i] == var[i]:
        i += 1
    j = 0
    while (j < len(wt) - i and j < len(var) - i
           and wt[len(wt) - 1 - j] == var[len(var) - 1 - j]):
        j += 1
    mid_wt = wt[i:len(wt) - j]
    mid_var = var[i:len(var) - j]
    if mid_wt and mid_var:
        return None
    pre, suf = wt[:i], wt[len(wt) - j:]
    if not mid_var:                       # deletion from the wild type
        return pre + mid_wt + suf, pre + "-" * len(mid_wt) + suf
    return pre + "-" * len(mid_var) + suf, pre + mid_var + suf


def positional_align(wt, var):
    """Equal-length records, compared column by column. No gaps by definition."""
    return wt, var


# ------------------------------------------------- alignment -> maps and diffs

def _aa_span(s):
    """First and last non-gap column of an aligned string, or (None, None)."""
    first = last = None
    for k, c in enumerate(s):
        if c != "-":
            if first is None:
                first = k
            last = k
    return first, last


def build_mapping(a_wt, a_var):
    """Turn one aligned pair into the coordinate maps and the difference list.

    Everything is reported in WILD-TYPE numbering, 1-based, because that is the
    numbering a person who designed the constructs is already using.

    identity is measured over the columns where BOTH sequences have a residue,
    inside the overlap between the two. Neither terminal nor internal gaps count
    against it. Both exclusions are deliberate, and both exist because a
    construct panel is full of the cases they would otherwise mis-score: a
    construct covering residues 100-200 of a 500 residue protein is a perfect
    match over its own extent, and one with the middle domain deleted is still
    the same protein. Counting gaps would score them 20% and 50% identical and
    push them under the comparability gate. What the gate is really asking is
    "are these the same protein", and only mismatched RESIDUES answer that.
    Coverage reports the missing parts separately, which is where that belongs.
    """
    wt_to_var = []          # per wild-type position: variant position, 0 if absent
    var_to_wt = []          # per variant position: wild-type position, 0 if inserted
    diffs = []
    matched = aligned_cols = 0

    wt_first, wt_last = _aa_span(a_wt)
    var_first, var_last = _aa_span(a_var)
    lo = max(wt_first if wt_first is not None else 0,
             var_first if var_first is not None else 0)
    hi = min(wt_last if wt_last is not None else -1,
             var_last if var_last is not None else -1)

    wi = vi = 0
    pending_del = None      # [wt_start, wt_end, residues]
    pending_ins = None      # [after_wt_pos, var_start, residues]

    def flush():
        nonlocal pending_del, pending_ins
        if pending_del:
            diffs.append({"type": "del", "wt_start": pending_del[0],
                          "wt_end": pending_del[1], "seq": pending_del[2]})
            pending_del = None
        if pending_ins:
            diffs.append({"type": "ins", "after_wt": pending_ins[0],
                          "var_start": pending_ins[1], "seq": pending_ins[2]})
            pending_ins = None

    for k in range(len(a_wt)):
        cw, cv = a_wt[k], a_var[k]
        if cw != "-" and cv != "-":
            flush()
            wi += 1
            vi += 1
            wt_to_var.append(vi)
            var_to_wt.append(wi)
            if lo <= k <= hi:
                aligned_cols += 1
                if cw == cv:
                    matched += 1
            if cw != cv:
                diffs.append({"type": "sub", "wt_pos": wi, "wt_aa": cw, "var_aa": cv})
        elif cv == "-":                      # residue present in wild type only
            if pending_ins:
                flush()
            wi += 1
            wt_to_var.append(0)
            if pending_del and pending_del[1] == wi - 1:
                pending_del[1] = wi
                pending_del[2] += cw
            else:
                flush()
                pending_del = [wi, wi, cw]
        else:                                # residue present in construct only
            if pending_del:
                flush()
            vi += 1
            var_to_wt.append(0)
            if pending_ins and pending_ins[1] + len(pending_ins[2]) == vi:
                pending_ins[2] += cv
            else:
                flush()
                pending_ins = [wi, vi, cv]
    flush()

    span = [0, 0]
    covered = [i + 1 for i, v in enumerate(wt_to_var) if v]
    if covered:
        span = [covered[0], covered[-1]]
    return {
        "wt_to_var": wt_to_var,
        "var_to_wt": var_to_wt,
        "diffs": diffs,
        "identity": round(matched / aligned_cols, 4) if aligned_cols else 0.0,
        "aligned_cols": aligned_cols,
        "coverage": round(len(covered) / len(wt_to_var), 4) if wt_to_var else 0.0,
        "span": span,
    }


def diff_label(diffs, n_wt):
    """Compact human-readable summary, in wild-type numbering."""
    if not diffs:
        return "identical to WT"
    parts = []
    for d in diffs:
        if d["type"] == "sub":
            parts.append("%s%d%s" % (d["wt_aa"], d["wt_pos"], d["var_aa"]))
        elif d["type"] == "del":
            a, b = d["wt_start"], d["wt_end"]
            where = ""
            if a == 1:
                where = "N-term "
            elif b == n_wt:
                where = "C-term "
            parts.append("%sdel %d-%d" % (where, a, b) if b > a
                         else "%sdel %d" % (where, a))
        else:
            parts.append("ins %d aa after %d" % (len(d["seq"]), d["after_wt"]))
    if len(parts) > 6:
        return "; ".join(parts[:6]) + "; +%d more" % (len(parts) - 6)
    return "; ".join(parts)


# ------------------------------------------------------------------ comparison

def segments(regions, min_len):
    return [r for r in regions if r[1] - r[0] + 1 >= min_len]


def short_runs(regions, min_len):
    return [r for r in regions if r[1] - r[0] + 1 < min_len]


def map_region_to_wt(region, var_to_wt):
    """A construct region, expressed in wild-type coordinates.

    Returns None when the region lies entirely inside an insertion, that is
    inside residues the wild type does not have. Those are reported separately
    rather than being forced onto coordinates where they do not exist.
    """
    hits = [var_to_wt[i - 1] for i in range(region[0], region[1] + 1)
            if 0 < i <= len(var_to_wt) and var_to_wt[i - 1]]
    if not hits:
        return None
    return [min(hits), max(hits)]


def overlaps(a, b):
    return a[0] <= b[1] and b[0] <= a[1]


def deleted_runs(wt_to_var):
    """Wild-type positions the construct does not have, as merged ranges.

    Derived from the alignment, so it is the same for every track. It used to be
    computed inside the per-track comparison, which stored three identical
    copies per construct.
    """
    out = []
    for i, j in enumerate(wt_to_var):
        if j:
            continue
        if out and out[-1][1] == i:
            out[-1][1] = i + 1
        else:
            out.append([i + 1, i + 1])
    return out


def compare_track(key, wt_res, var_res, mapping, min_len, eps, policy, peptide_mode):
    """One track, one construct, against the wild type."""
    f = TRACKS[key]
    wt_score = wt_res[f["score"]]
    var_score = var_res[f["score"]]
    thr = float(wt_res[f["thresh"]])
    wt_to_var = mapping["wt_to_var"]
    var_to_wt = mapping["var_to_wt"]

    out = {"policy": policy}

    # --- sparse difference, in wild-type coordinates
    pos, val = [], []
    for i, j in enumerate(wt_to_var):
        if not j:
            continue
        d = var_score[j - 1] - wt_score[i]
        if abs(d) > 5e-5:
            pos.append(i + 1)
            val.append(round(d, 4))
    out["delta"] = {"pos": pos, "val": val}
    if val:
        k = max(range(len(val)), key=lambda x: abs(val[x]))
        out["max_abs_delta"] = abs(val[k])
        out["max_delta"] = val[k]
        out["max_delta_pos"] = pos[k]
    else:
        out["max_abs_delta"] = 0.0
        out["max_delta"] = 0.0
        out["max_delta_pos"] = None

    if policy == "unavailable":
        out["verdict"] = "unavailable"
        return out

    if peptide_mode:
        wt_p = wt_res.get(f["peptide"]) if f["peptide"] else None
        var_p = var_res.get(f["peptide"]) if f["peptide"] else None
        if wt_p is None:
            wt_p = max(wt_score)
        if var_p is None:
            var_p = max(var_score)
        out["wt_peptide"] = round(float(wt_p), 4)
        out["var_peptide"] = round(float(var_p), 4)
        out["peptide_delta"] = round(float(var_p) - float(wt_p), 4)
        crossed = (float(var_p) > thr) != (float(wt_p) > thr)
        out["crossed"] = crossed
        out["verdict"] = ("crossed" if crossed else
                          "score_shift" if abs(out["peptide_delta"]) >= eps else
                          "unchanged")
        return out

    if policy == "profile_only":
        # The chameleon track has no calibrated threshold on proteins, so it has no
        # calls to gain or lose. It is compared on the profile alone, which is
        # the same thing the single-sequence page does with it.
        out["verdict"] = ("score_shift" if out["max_abs_delta"] >= eps
                          else "unchanged")
        return out

    wt_segs = segments(wt_res[f["region"]], min_len)
    # Every construct segment carries BOTH coordinate systems. Its own
    # coordinates are what the per-construct detail page and the construct's own
    # CSV show; the wild-type projection is the only frame in which it can be
    # compared with anything. Reporting one without the other has bitten this
    # kind of table before: a segment sitting mostly inside an insertion
    # projects onto one or two wild-type positions, and shown alone that reads
    # as a two-residue segment rather than as the long one it is.
    var_segs, ins_segs = [], []
    for r in segments(var_res[f["region"]], min_len):
        m = map_region_to_wt(r, var_to_wt)
        if m is None:
            ins_segs.append(list(r))
        else:
            var_segs.append({"wt": m, "var": list(r)})

    span = mapping["span"]
    gained, lost, outside, shifted = [], [], [], []
    for s in var_segs:
        if not any(overlaps(s["wt"], w) for w in wt_segs):
            gained.append(s)
    for w in wt_segs:
        hit = [s for s in var_segs if overlaps(s["wt"], w)]
        if not hit:
            if span == [0, 0] or w[1] < span[0] or w[0] > span[1]:
                outside.append(list(w))
            else:
                lost.append(list(w))
            continue
        ext = [min(s["wt"][0] for s in hit), max(s["wt"][1] for s in hit)]
        if ext != list(w):
            shifted.append({"wt": list(w), "var_wt": ext,
                            "d_start": ext[0] - w[0], "d_end": ext[1] - w[1]})

    # Only the DIFFERENCES are stored, not both segment lists. The wild type's
    # own segments are identical for every row and already sit once under
    # wt.tracks; repeating them per construct per track cost more than half the
    # stored panel at 1000 constructs and said nothing new. The construct's full
    # segment list is likewise omitted: its detail page re-runs the core, which
    # is cheaper than carrying the list for every row of a panel nobody will
    # open more than a handful of rows of.
    out.update({
        "insertion_segments": ins_segs,
        "gained": gained, "lost": lost, "outside": outside, "shifted": shifted,
        "n_wt_segments": len(wt_segs), "n_var_segments": len(var_segs),
    })
    out["verdict"] = (
        "gained" if gained and not lost else
        "lost" if lost and not gained else
        "changed" if gained and lost else
        "shifted" if shifted else
        "score_shift" if out["max_abs_delta"] >= eps else
        "unchanged")
    return out


VERDICT_RANK = {"unavailable": -1, "not_comparable": -1, "unchanged": 0,
                "score_shift": 1, "shifted": 2, "crossed": 3,
                "gained": 3, "lost": 3, "changed": 4}


# ------------------------------------------------------------------------ main

def run(req):
    # Limits come from the request when the web layer supplies them, so there is
    # ONE place that decides how big a panel may be. The module constants are the
    # fallback for direct/CLI use. Do not re-hardcode these: champ.php has its own
    # PANEL_MAX_* constants and the two silently disagreeing is exactly the trap
    # this indirection removes.
    max_records = max(2, int(req.get("max_records") or MAX_RECORDS))
    max_total = max(1, int(req.get("max_total") or MAX_TOTAL))
    max_wt_len = max(1, int(req.get("max_wt_len") or MAX_WT_LEN))

    records = req.get("records")
    if not isinstance(records, list) or len(records) < 2:
        raise ValueError("a construct panel needs at least two records")
    if len(records) > max_records:
        raise ValueError("at most %d records" % max_records)
    window = req.get("window", 5)
    if window not in core.WINDOWS:
        raise ValueError("window must be one of %s" % (core.WINDOWS,))
    min_len = max(1, int(req.get("min_region_len", 5)))
    v2_min_len = max(1, int(req.get("v2_min_len", 15)))
    eps = float(req.get("epsilon", 0.05))
    min_identity = float(req.get("min_identity", 0.4))
    peptide_mode = bool(req.get("peptide_mode", False))
    policy = dict(req.get("track_policy") or {})
    for k in TRACKS:
        policy.setdefault(k, "calls")

    seqs = []
    for r in records:
        s = (r.get("seq") or "").strip().upper()
        if not s:
            raise ValueError("record '%s' has no sequence" % (r.get("name") or "?"))
        seqs.append(s)
    total = sum(len(s) for s in seqs)
    if total > max_total:
        raise ValueError("panel is %d residues; the limit is %d" % (total, max_total))
    wt = seqs[0]
    if len(wt) > max_wt_len:
        raise ValueError("the reference sequence is %d residues; the limit for a "
                         "construct panel is %d" % (len(wt), max_wt_len))

    # --- score everything once, in this process
    results = [core.build_result(s, window if len(s) >= window else
                                 (len(s) if len(s) % 2 else len(s) - 1)) for s in seqs]
    wt_res = results[0]

    # --- decide how each construct is aligned
    plans = []                     # (index, kind) with kind in positional/trivial/needle
    need_aligner = []
    for i in range(1, len(seqs)):
        v = seqs[i]
        if len(v) == len(wt):
            mism = sum(1 for a, b in zip(wt, v) if a != b)
            if not mism or mism <= POSITIONAL_MAX_MISMATCH * len(wt):
                plans.append((i, "positional", positional_align(wt, v)))
                continue
        t = trivial_align(wt, v)
        if t is not None:
            plans.append((i, "trivial", t))
        else:
            plans.append((i, "needle", None))
            need_aligner.append(i)

    stats = {"positional": 0, "trivial": 0, "needle": 0, "unaligned": 0}
    aligner_error = None
    if need_aligner:
        if _needle_available():
            try:
                with tempfile.TemporaryDirectory(prefix="champ_panel_") as td:
                    pairs = needle_align(wt, [seqs[i] for i in need_aligner], td)
                for slot, pair in zip(need_aligner, pairs):
                    for p, (idx, kind, _) in enumerate(plans):
                        if idx == slot:
                            plans[p] = (idx, "needle", pair)
                            break
            except Exception as exc:                       # noqa: BLE001
                aligner_error = "%s: %s" % (type(exc).__name__, exc)
        else:
            aligner_error = "EMBOSS needle is not installed"

    # --- alignment file, wild type first, star layout
    aln_out = req.get("alignment_out")
    aln_fh = None
    if aln_out:
        try:
            aln_fh = open(aln_out, "w")
        except OSError:
            aln_fh = None

    variants = []
    for idx, kind, pair in plans:
        name = records[idx].get("name") or ("record %d" % (idx + 1))
        v_res = results[idx]
        row = {"i": idx, "name": name, "n": len(seqs[idx]), "align": kind}
        if pair is None:
            stats["unaligned"] += 1
            row.update({
                "comparable": False,
                "reason": ("could not be aligned to the reference (%s)" % aligner_error)
                          if aligner_error else "could not be aligned to the reference",
                "identity": None, "coverage": None,
                "diff_label": "not aligned",
                "tracks": {},
            })
            variants.append(row)
            continue
        stats[kind] += 1
        a_wt, a_var = pair
        m = build_mapping(a_wt, a_var)
        row["identity"] = m["identity"]
        row["aligned_cols"] = m["aligned_cols"]
        row["coverage"] = m["coverage"]
        row["span"] = m["span"]
        row["diffs"] = m["diffs"]
        row["diff_label"] = diff_label(m["diffs"], len(wt))
        row["n_sub"] = sum(1 for d in m["diffs"] if d["type"] == "sub")
        row["n_del"] = sum(d["wt_end"] - d["wt_start"] + 1
                           for d in m["diffs"] if d["type"] == "del")
        row["n_ins"] = sum(len(d["seq"]) for d in m["diffs"] if d["type"] == "ins")
        row["identical"] = not m["diffs"]
        row["deleted"] = deleted_runs(m["wt_to_var"])

        if aln_fh:
            aln_fh.write(">%s\n%s\n>%s\n%s\n" % (
                records[0].get("name") or "WT", a_wt, name, a_var))

        # Identity alone is not enough of a gate. It is measured over the
        # residues the two sequences actually share, so a record overlapping the
        # reference in six residues and matching all six scores 100% while being
        # no construct of it at all. A floor on the overlap itself closes that.
        if m["aligned_cols"] < min(MIN_OVERLAP_COLS, len(wt)):
            row["comparable"] = False
            row["reason"] = ("overlaps the reference in only %d residues"
                             % m["aligned_cols"])
            row["tracks"] = {}
            variants.append(row)
            continue
        if m["identity"] < min_identity:
            row["comparable"] = False
            row["reason"] = ("only %.0f%% identical to the reference over the "
                             "%d residues they share" % (100 * m["identity"],
                                                         m["aligned_cols"]))
            row["tracks"] = {}
            variants.append(row)
            continue

        row["comparable"] = True
        tracks = {}
        for k in TRACKS:
            p = policy[k]
            if k == "v2" and len(seqs[idx]) < v2_min_len:
                p = "unavailable"
            tracks[k] = compare_track(k, wt_res, v_res, m, min_len, eps, p, peptide_mode)
        row["tracks"] = tracks
        row["rank"] = max(VERDICT_RANK.get(t["verdict"], 0) for t in tracks.values())
        row["max_abs_delta"] = round(max(t["max_abs_delta"] for t in tracks.values()), 4)
        variants.append(row)

    if aln_fh:
        aln_fh.close()

    wt_tracks = {}
    for k, f in TRACKS.items():
        wt_tracks[k] = {
            "score": wt_res[f["score"]],
            "threshold": float(wt_res[f["thresh"]]),
            "segments": [list(r) for r in segments(wt_res[f["region"]], min_len)],
            "short_runs": [list(r) for r in short_runs(wt_res[f["region"]], min_len)],
            "peptide": wt_res.get(f["peptide"]) if f["peptide"] else round(max(wt_res[f["score"]]), 4),
            "policy": policy[k],
        }

    return {
        "panel": True,
        "window": window,
        "min_region_len": min_len,
        "v2_min_len": v2_min_len,
        "epsilon": eps,
        "min_identity": min_identity,
        "peptide_mode": peptide_mode,
        "n_records": len(records),
        "wt": {"name": records[0].get("name") or "WT", "n": len(wt),
               "sequence": wt, "tracks": wt_tracks},
        "variants": variants,
        "aligner": {"stats": stats, "needle": _needle_available(),
                    "error": aligner_error},
    }


def main():
    try:
        req = json.load(sys.stdin)
        if not isinstance(req, dict):
            raise ValueError("request must be a JSON object")
        out = run(req)
    except (ValueError, TypeError, KeyError, json.JSONDecodeError) as exc:
        json.dump({"error": str(exc)}, sys.stdout)
        return 1
    json.dump(out, sys.stdout)
    return 0


if __name__ == "__main__":
    sys.exit(main())

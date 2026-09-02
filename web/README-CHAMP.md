# CHAMP — web application

**CHameleon · Amyloid · Misfolding · Prion**

A sequence-based multi-track predictor. First public release.

## What it reports

CHAMP runs one sequence and returns **up to four independent tracks**, because a
single combined score hides which regime a segment belongs to:

| track | predicts |
|---|---|
| **Amyloid-fibril core** | segments forming the cross-β core of an amyloid fibril (β-propensity + hydrophobicity, fitted on WaltzDB hexapeptides) |
| **Aggregation (prion-aware)** | general aggregation-prone regions in *full-length proteins*, including Q/N-rich prion-like domains that a pure β scale misses — fitted on AmyPro/CPAD-APR; **not validated on short peptides, see below** |
| **Chameleon propensity** | rewards residues whose extended-structure propensity is high AND close to their best of helix or coil, so a residue capable of two conformations outranks one that only ever forms strand — **thresholded below 15 residues only**, see below |
| **Evolutionary (UniRef50)** | adds a UniRef50 evolutionary profile (conservation + profile-averaged β/Q-N) — see below for its coverage limit |

Each track has its own calibrated threshold and its own region list.

## Construct panels

Uploading a FASTA with **two records or more** switches the report from "what
does this sequence score" to **"what did these constructs change"**. The first
record is taken as the reference (the wild type), every other record is aligned
to it, and everything is reported in reference residue numbering: the sequence
differences (`A30P`, `del 61-95`, `ins 12 aa after 60`), a difference map with
one row per construct, an overlay of any construct against the reference, and a
per-track verdict saying whether a segment was gained, lost or moved, or whether
only the score shifted.

Three things about it are load-bearing:

- **A score change is always local; a call change need not be.** Every track is
  a sliding-window mean, so a substitution at *p* can only move the profile
  inside *p ± half-window*, and an indel only around its own junction. Segment
  calls are different: a difference landing inside an above-threshold run can
  split it, and each half may then fall under the length floor, so a segment can
  be lost at positions whose score never moved. The report keeps the two apart.
- **Lost is not the same as absent.** A reference segment outside the stretch a
  construct covers is counted as *outside the construct*, not as lost. Only a
  segment inside the covered stretch that is no longer called counts as lost.
  Without this every truncation would read as a catastrophic loss of signal.
- **Identity is measured over the residues the two share.** Neither a truncation
  nor an internal deletion counts against it, because the question the
  comparability gate asks is "is this the same protein", and only mismatched
  residues answer that. Coverage reports the missing parts separately.

The evolutionary track is not run on a panel: it covers only the 323 benchmark
sequences, so it would report *not available* for every construct.

Limits: 1000 records, a 2000-residue reference, 500000 residues in total, 2 MB
of upload. A panel of 1000 constructs of a 500-residue protein takes about 9 s.

### The aggregation (prion-aware) track is tuned for full proteins, not peptides

Its label says "general," but that only holds at the length it was fitted at.
The 5-channel combiner is fit on **full-length** AmyPro/CPAD-APR proteins (the
APR/prion regime), and its single largest weight is Q/N richness — a signal
that is protein-level context, not a peptide-scale one. Measured directly from
the shipped coefficients with zero refitting (`benchmark/LEVEL5_FIXED_MODEL.md`,
`level5_fixed_model.py`, scored via `chamfinder_v2.py`'s own functions):

| dataset | this track, as shipped | raw chameleon propensity (zero fitted parameters) |
|---|---|---|
| WaltzDB (peptides) | **AUC 0.51** | AUC 0.81 |

On a short peptide this track is worse than the single-scale chameleon track it was
meant to complement — submit `KLVFFA` and the amyloid-fibril-core track calls
the VFF core while this one stays silent across the whole sequence, which reads
as "amyloid core but not generally aggregation-prone." That reading is
backwards: this track simply does not apply at peptide length. **For a peptide
or hexapeptide, read the amyloid-fibril-core track; use this one for full-length
protein sequences.**

### The chameleon track is not thresholded above the peptide boundary

All three thresholds were recalibrated on 2026-09-02 under one protocol
(`benchmark/level6_threshold_calibration.py`): 5-fold CV on each track's own
dataset, scored with the deployed core, threshold taken as the MCC maximum on
each training fold and applied unchanged to the held-out fold, shipped value the
mean of the five fold optima. Peptide sets use StratifiedKFold, residue sets
GroupKFold by protein.

| track | threshold | held-out MCC | P | R | scope |
|---|---|---|---|---|---|
| amyloid-fibril core | **0.4921** | 0.523 | 0.619 | 0.839 | all lengths |
| aggregation (prion-aware) | **0.7709** | 0.172 | 0.391 | 0.111 | ≥ 15 residues |
| chameleon | **0.1641** | 0.526 | 0.616 | 0.851 | **< 15 residues only** |

The chameleon track has no protein-level threshold on purpose — but not for the
reason this file used to give. The old text quoted a pooled residue AUC of ~0.50
and called the scale uninformative on proteins. **Pooling is the wrong unit.** The
tool is used one sequence at a time, and scored per protein the same scale on the
same data gives a median AUC of **0.68** across AmyPro (α-synuclein 0.85, tau 0.83,
PrP 0.80). The absolute level is not comparable between proteins, which is all the
pooled number was measuring.

What the scale cannot carry is a *decision*. Under GroupKFold by protein, a global
cut-off, a per-protein z-score and a per-protein percentile rank all reach held-out
MCC ≤ 0.08: an AUC near 0.68 at this class imbalance (~20% of residues annotated)
does not survive being turned into a hard call.

So above the boundary CHAMP withholds calls and reports **ranking**, which is the
part that holds up: the highest peak of the profile lands inside an annotated
amyloid region at **2.3× chance** once functional prions are set aside — and those
invert, at 0.6×, the sign reversal this tool exists to document. The UI says
*Ranked, not called* and lists the protein's own highest peaks, best first, with no
threshold line and no segment calls. `champ_track_applicability.ranked_peaks`
carries the same list in the JSON download.

Reproduce with `benchmark/cham_track_audit.py`.

Implemented as `track_profile_only()` in `web/champ.php`, deliberately distinct
from `track_unavailable()` — an unavailable track is dropped from the chart, a
profile-only one is not. The JSON download distinguishes all three states in
`champ_track_applicability`: `applicable:true, thresholded:true`,
`applicable:true, thresholded:false`, and `applicable:false`.

A variant of the same protocol that re-estimates the logistic coefficients per
fold is kept as a diagnostic; its optima (0.6793, 0.7690) are **not** deployment
values, because refitting shifts the intercept and the resulting threshold belongs
to a model other than the one shipped here.

### Below 15 residues the input is a peptide, not a short protein

That boundary does two things, because it answers one question. A hexapeptide is
not a sequence to localise a core *within* — it **is** the unit of prediction,
and that is how the amyloid-core track was fitted and validated: WaltzDB entries
carry whole-peptide labels. Demanding a 5-residue segment inside a 6-residue
input is a category error, not a filter: it means the VFF core of `KLVFFA` can
never be called however strong it is, and the track reports "0 segments" for a
peptide the model considers amyloidogenic.

So below `CHAMP_V2_MIN_LEN` residues (default 15, floored at twice the segment
minimum so a wider window can never escape it) CHAMP reports a **whole-peptide
score per track** — `peptide_*_score`, which the core already emits as the
maximum of the profile — against the same threshold, instead of a segment list.
`KLVFFA` now reads *Above threshold, whole-peptide score 0.545 (threshold
0.394)*.

### …and the prion-aware track is withheld there rather than merely caveated

Documenting that limit was not enough: a user reads the number, not the blurb.
So the track is now **gated**. Below `CHAMP_V2_MIN_LEN` residues (default 15) it
reports *Not applicable* — in the verdict box, in its tab, and by dropping out
of the chart, ribbon and region tables — instead of a score that is worse than
the single scale it was meant to improve on. This is deliberately the same
mechanism the evolutionary track uses for a coverage miss, with a different
reason attached: that one is *Not available* (no cached profile), this one is
*Not applicable* (outside the fitted domain).

- Configure with `CHAMP_V2_MIN_LEN` (default `15`); set it to `1` to disable.
- Like the segment-length filter, the gate lives **entirely in the web layer**;
  `chamfinder_v2.py` is unmodified and its raw profile and regions are stored
  and served unchanged.
- Nothing is hidden: the CSV still carries `v2_score` for every residue, and the
  JSON download adds a `champ_track_applicability` block recording which tracks
  were withheld and why, next to the untouched core output.

### The evolutionary track only covers 323 sequences, by design

A live MMseqs2 search against UniRef50 costs several minutes even for a single
query — the fixed cost of loading the 32GB database dominates over any per-query
cost — which is incompatible with CHAMP's synchronous request model
(`CORE_TIMEOUT = 20`). So this track is served **only** for the 323 sequences
used in the CHAMP benchmark (AmyPro + CPAD-APR), whose UniRef50-MMseqs profile is
already cached; it is an O(1) exact-sequence-match lookup, not a live search.
Anything else is rendered as **"not available for this sequence"**, in the
verdict box and the track's own tab — never as an error, and never silently
dropped from the UI. See `benchmark/LEVEL2_PSSM_UNIREF50_MMSEQS.md` for why
UniRef50 built with MMseqs (not UniRef90, not PSI-BLAST) was chosen: it beats
both on this benchmark and is 32GB rather than 738GB to host.

Outputs: an interactive per-residue plot with toggleable tracks and shaded
regions, a region table per track (1-based inclusive), a sequence ribbon
underlined per calling track, and CSV/JSON downloads containing every profile,
every region and the five underlying channels.

## Architecture

A PHP front controller (`web/champ.php`) wrapping the stdlib-only compute core
(`benchmark/chamfinder_v2.py`). PHP was chosen over a separate Python service so
CHAMP drops into the existing nginx/PHP-FPM deployment with no new runtime, and
so it can reuse the security posture already hardened in `chamfinder.php`.

Construct panels go to a **third** core, `benchmark/champ_panel.py`, which
imports `chamfinder_v2.py` as a library and scores the whole panel in one
process: at 1000 records the interpreter start-up dominates everything else, so
one process per record would turn 9 s into minutes. Which tracks may be read as
calls is decided in the web layer, as it is everywhere else in CHAMP, and passed
in as parameters rather than re-derived there. EMBOSS `needle` is a soft
dependency, used in a single batch call for the constructs that carry an indel;
substitution-only and pure-truncation constructs never reach an aligner, and
without EMBOSS the rest are listed as not aligned instead of failing the panel.
Full construct profiles are never stored: the panel file keeps only the sparse
difference against the reference, and a construct's own detail page re-runs the
core, which costs about 6 ms.

The evolutionary track is a **second, optional** core (`benchmark/champ_evolutionary.py`),
run as a best-effort second `proc_open()` call after the main core. It never
throws and never fails the request: a missing interpreter, missing script,
timeout, or coverage miss all just mean `evolutionary_available = false`. It
needs two extra files deployed alongside it (not shipped with `chamfinder_v2.py`,
so remember them separately): the UniRef50-MMseqs cache directory
(`benchmark/pssm_cache_uniref50_mmseqs/`, ~70MB) and the fitted production
combiner (`benchmark/v3_evolutionary_production_coef.json`).

Single-file frontend. Chart.js is loaded from cdnjs with SRI; there is **no
localStorage** and no other external asset.

## Security

The front controller is the only untrusted-input surface, and keeps the same
guarantees as `chamfinder.php`:

- The core is spawned with `proc_open()` and an **argument array** — no shell
  ever parses user data — and the request arrives as **JSON on stdin**.
- Sequences are normalised and validated to the standard 20 amino acids before
  going anywhere. Alignment gaps are *rejected* rather than stripped, because
  removing them would silently renumber every residue after them.
- UniProt lookups go to a **fixed** https host with a path built from an
  accession validated against the official UniProtKB pattern; redirects are
  refused, so a submitter cannot steer the fetch. Oversized bodies abort
  mid-transfer.
- Results live in a **CSPRNG-named job directory, mode 0750, outside the
  document root**, retrievable at `?job=<id>`. The job id is shape-checked
  (`^[a-f0-9]{32}$`) before the filesystem is touched.
- Uploads are extension- and size-limited (1 MB); the residue cap (10,000) bites
  first.

## Run locally

```bash
export CHAMP_JOBS_DIR=/tmp/champ_jobs
export CHAMP_CORE="$PWD/benchmark/chamfinder_v2.py"
export CHAMP_PYTHON=python3          # any python3 ; the core is stdlib-only

# Optional: evolutionary track (CHAMP_PYTHON above is shared by both cores).
# champ_evolutionary.py imports level2.py, which imports scikit-learn at module
# level even though this script doesn't call any of it directly — so CHAMP_PYTHON
# must point at an env with sklearn (e.g. the chamfinder-pssm conda env) for this
# track to work. Omit CHAMP_EVO_CORE and the track just always reports
# unavailable; the rest of CHAMP is unaffected either way.
export CHAMP_EVO_CORE="$PWD/benchmark/champ_evolutionary.py"

mkdir -p "$CHAMP_JOBS_DIR"

php -S 127.0.0.1:8787 -t web
```

Then open **<http://127.0.0.1:8787/champ.php>**.

The three demo buttons (amyloid hexapeptide, Q/N prion segment, α-synuclein) fill
the box in one click, which is the fastest way to see the tracks separate.

## Tests

```bash
php tests/test_champ.php
```

Covers the FASTA parser (BOM, numbering, gaps, multi-record, over-length,
non-standard residues), the accession validator (entry names, traversal, URLs,
injection-shaped input), job-id shape checking, the no-shell core wrapper, the
CSV writer, the evolutionary track's coverage gating (known sequence available,
arbitrary sequence not, never an exception), and backward compatibility with a
job result stored before the evolutionary track existed.

Set `CHAMP_PYTHON` to an sklearn-enabled interpreter before running the tests
(e.g. the `chamfinder-pssm` conda env) or the evolutionary-track tests will
correctly report "unavailable" for the known sequence too — the module import
fails the same way it would in production without that dependency.

## Deployment

See the CHAMP section of `deploy/INSTALL.md` and `deploy/nginx-champ.conf`. CHAMP
installs alongside `/chamfinder` and does not modify it.

## Not included

Structural chameleon prediction (CSSP) needs a 3D structure as input, not a
sequence — sequence-only scores are mathematically capped at AUC 0.5 on the
"which conformation does this segment adopt here" task. It is marked in the UI as
a future advanced tab rather than shipped as a sequence feature.

## Minimum segment length

Thresholding a smoothed profile directly lets a single residue that grazes the
cutoff appear as a "region". That is an artefact of the smoothing, not a
prediction — amyloid and β cores are multi-residue by definition, and every value
in a sub-window run was computed from overlapping residues, so the run carries no
independent evidence.

CHAMP therefore calls a threshold crossing a **segment** only if it spans at least
`max(window, CHAMP_MIN_REGION_LEN)` residues (default 5). Shorter runs are shown
greyed in the region tables and faintly shaded in the plot, labelled *above
threshold but shorter than N aa — not a segment*.

- Configure with `CHAMP_MIN_REGION_LEN` (default `5`).
- The filter lives **entirely in the web layer**; `chamfinder_v2.py` is unmodified
  and its raw regions are stored and served unchanged.
- Nothing is hidden: the **raw per-residue profile is never filtered**, the CSV
  carries `<track>_score` (raw) alongside `<track>_segment` and
  `<track>_short_run`, and the JSON download adds a `champ_region_filter` block
  listing both segments and short runs next to the untouched core output.

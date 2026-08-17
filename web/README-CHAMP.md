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
| **Classic β propensity** | the original single-scale extended-structure propensity, kept for continuity |
| **Evolutionary (UniRef50)** | adds a UniRef50 evolutionary profile (conservation + profile-averaged β/Q-N) — see below for its coverage limit |

Each track has its own calibrated threshold and its own region list.

### The aggregation (prion-aware) track is tuned for full proteins, not peptides

Its label says "general," but that only holds at the length it was fitted at.
The 5-channel combiner is fit on **full-length** AmyPro/CPAD-APR proteins (the
APR/prion regime), and its single largest weight is Q/N richness — a signal
that is protein-level context, not a peptide-scale one. Measured directly from
the shipped coefficients with zero refitting (`benchmark/LEVEL5_FIXED_MODEL.md`,
`level5_fixed_model.py`, scored via `chamfinder_v2.py`'s own functions):

| dataset | this track, as shipped | raw β propensity (zero fitted parameters) |
|---|---|---|
| WaltzDB (peptides) | **AUC 0.54** | AUC 0.83 |

On a short peptide this track is worse than the single-scale β track it was
meant to complement — submit `KLVFFA` and the amyloid-fibril-core track calls
the VFF core while this one stays silent across the whole sequence, which reads
as "amyloid core but not generally aggregation-prone." That reading is
backwards: this track simply does not apply at peptide length. **For a peptide
or hexapeptide, read the amyloid-fibril-core track; use this one for full-length
protein sequences.**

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

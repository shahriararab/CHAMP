# CHAMP — CHameleon · Amyloid · Misfolding · Prion

A sequence-based, multi-track predictor covering chameleon segments, amyloid
aggregation, and prion-like regions in one tool. Built on top of ChamFinder
(chameleon-sequence detection); CHAMP extends it with a prion-aware combiner and
an optional evolutionary track.

This repository holds exactly what the deployed web app needs to run — compute
cores, the PHP front controllers, tests, and deploy configs. It does not include
the research/benchmark pipeline that produced the underlying scales and
combiners (a separate, much larger private repository).

## What's here

```
chamfinder.py                              v1 core — β-propensity chameleon finder (stdlib only)
benchmark/chamfinder_v2.py                 v2 core — 5-channel prion-aware combiner (stdlib only)
benchmark/champ_evolutionary.py            optional 4th track: UniRef50 evolutionary profile
benchmark/level2.py                        v2's channel definitions (imported by champ_evolutionary.py)
benchmark/pssm_features.py                 evolutionary channel definitions (cons/pssm_beta/pssm_qn)
benchmark/pssm_build.py                    PSSM cache key + column-order constants
benchmark/v3_evolutionary_production_coef.json   fitted combiner for the evolutionary track
benchmark/pssm_cache_uniref50_mmseqs/      precomputed UniRef50 profiles, 323 benchmark sequences only
web/chamfinder.php                         v1 web front controller (/chamfinder)
web/champ.php                              v2+ web front controller, 4 tracks (/champ)
web/README-CHAMP.md                        what each track predicts, architecture, security model
tests/verify_equivalence.py                v1 core provenance test against the retired original
tests/test_champ.php                       CHAMP web app test suite (46 assertions)
deploy/INSTALL.md                          full deployment guide for both tools
deploy/nginx-chamfinder.conf               nginx location block for /chamfinder
deploy/nginx-champ.conf                    nginx location block for /champ
```

Live instance: **https://proteus.cmm.uga.edu/chamfinder** (v1) and
**https://proteus.cmm.uga.edu/champ** (CHAMP).

## The four CHAMP tracks

| track | predicts |
|---|---|
| Amyloid-fibril core | segments forming the cross-β core of an amyloid fibril |
| Aggregation (prion-aware) | general aggregation-prone regions in **full-length proteins**, including Q/N-rich prion-like domains; withheld below 15 residues |
| Chameleon propensity | rewards residues whose extended-structure propensity is high AND close to their best of helix or coil, so a residue capable of two conformations outranks one that only ever forms strand; thresholded below 15 residues only, reported as a profile above |
| Evolutionary (UniRef50) | adds a UniRef50 conservation profile — **only for the 323 sequences in the CHAMP benchmark**; a live search costs minutes, not seconds, so it can't run per-request for an arbitrary sequence yet |

Full details, architecture, and the security model: [web/README-CHAMP.md](web/README-CHAMP.md).

## Deploy

See [deploy/INSTALL.md](deploy/INSTALL.md) — step-by-step for both `/chamfinder`
and `/champ` (including the optional evolutionary track in step 1b), plus the
nginx location blocks in `deploy/`.

## Tests

```bash
php tests/test_champ.php
python3 tests/verify_equivalence.py
```

## Security note

Both front controllers spawn their compute core with `proc_open()` and an
**argument array** — no shell ever parses user input — and the request arrives
as JSON on stdin. Job results live in a CSPRNG-named directory, mode `0750`,
outside the document root. See `web/README-CHAMP.md` for the full model.

## Citation

For background on chameleon sequences see Li W, Kinch LN, Karplus PA, *et al.*
*ChSeq: a database of chameleon sequences.* Protein Sci 2015;24:1075–86.

ChamFinder v1 was developed by S. Niloufar Nouri and S. Shahriar Arab,
Bioinformatics Research Group, Faculty of Biological Sciences, Tarbiat Modares
University.

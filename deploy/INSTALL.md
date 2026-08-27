# Deploying ChamFinder

Reference deployment: nginx + PHP-FPM 8.3 + Python 3.12 on Ubuntu 24.04. There
are no Python dependencies to install and no compiled components.

## 1. Compute core

```bash
sudo mkdir -p /opt/chamfinder
sudo install -m 644 -o root -g root chamfinder.py /opt/chamfinder/chamfinder.py
```

The core needs no execute bit — the front controller invokes it as
`/usr/bin/python3 /opt/chamfinder/chamfinder.py`. Keeping it out of the document
root and root-owned means the web user can run it but never modify it.

## 2. Job directory

```bash
sudo install -d -o www-data -g www-data -m 0750 \
    /var/www/proteus-cmm/data/chamfinder_jobs
```

This must not be reachable over HTTP. On the reference host everything under
`data/` is denied wholesale in nginx.

## 3. Front controller

```bash
sudo install -d -m 755 /var/www/proteus-cmm/chamfinder
sudo install -m 644 -o root -g root web/chamfinder.php \
    /var/www/proteus-cmm/chamfinder/chamfinder.php
```

If your paths differ, adjust the constants at the top of the file: `JOBS_BASE`,
`CORE`, `PYTHON`, and the caps `MAX_UPLOAD` / `MAX_LEN` / `CORE_TIMEOUT`.

The file starts with `require_once __DIR__ . '/../job_registry.php';`, the
PROTEUS job-logging shim. Off PROTEUS, either supply that file with
`record_user_job()`, `update_user_job_status()` and `proteus_current_uid()`, or
delete the `require_once` together with the three calls to those functions.

## 4. nginx

Include `nginx-chamfinder.conf` inside the `server{}` that serves the site, **before**
any generic `location ~ \.php$` — regex locations match in file order, so a generic
PHP handler placed earlier would win.

```bash
sudo nginx -t && sudo systemctl reload nginx
```

## 5. Retention

Results are advertised as being kept for 7 days, so something has to enforce it.
On the reference host one cron entry sweeps every tool's job area, matching only
directories named like a job id so a stray file can never be swept up by accident:

```cron
15 4 * * * root find /var/www/proteus-cmm/data/chamfinder_jobs -mindepth 1 -maxdepth 1 \
    -type d -regextype posix-extended -regex '.*/[a-f0-9]{32}' -mtime +7 -exec rm -rf {} + 2>/dev/null
```

## 6. Check it

```bash
# core, straight from the shell
echo '{"sequence":"MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHF","window":7,"threshold":0.16}' \
    | python3 /opt/chamfinder/chamfinder.py

# web, end to end
curl -sS -D- -o /dev/null -X POST https://your.host/chamfinder \
     -d source=uniprot -d window=7 -d acc=P69905      # expect a 303 to ?job=<32 hex>
```

Then confirm the job area is not web-readable — this must return 404, not JSON:

```bash
curl -so /dev/null -w '%{http_code}\n' https://your.host/data/chamfinder_jobs/
```

## Notes from the reference host

- **No mbstring.** `mb_substr()` is unavailable there, so the front controller
  carries a `clip_utf8()` helper built on PCRE's own UTF-8 mode. If your PHP has
  mbstring, the helper still works — leave it alone.
- **Source-tab switching is CSS-only** (`:checked ~` sibling selectors, with the
  radios hoisted to direct children of the form), so the form works with
  JavaScript disabled. There is no client-side JavaScript on the page at all.
- **The chart is server-rendered inline SVG.** The original results page pulled
  Google Charts from `gstatic.com`, which leaked every result view to a third
  party and broke on an air-gapped host.
- **Upload limits.** 1 MB fits under the stock `upload_max_filesize` (2M) and
  `post_max_size` (8M). If you raise `MAX_UPLOAD` past those, you must also pass
  `PHP_VALUE` in the nginx location — raising `client_max_body_size` alone is not
  enough, and the failure looks like the user not having chosen a file at all.

---

# CHAMP — install (multi-track front controller)

CHAMP deploys exactly like ChamFinder: a second PHP front controller behind the
same nginx/PHP-FPM stack, calling the multi-track core over stdin. Installing it
does not touch the existing `/chamfinder` tool.

## 1. Compute core

```bash
sudo mkdir -p /opt/champ
sudo install -m 644 -o root -g root benchmark/chamfinder_v2.py /opt/champ/chamfinder_v2.py
```

The core is stdlib-only and is spawned as
`/usr/bin/python3 /opt/champ/chamfinder_v2.py` with an argument array — never a
shell. Keeping it outside the document root means it can never be served.

Smoke test (this is exactly what the front controller does):

```bash
echo '{"sequence":"KLVFFA","window":5}' | python3 /opt/champ/chamfinder_v2.py
# -> "amyloid_regions":[[3,5]]
```

## 1b. Evolutionary track (OPTIONAL — skip and CHAMP runs fine without it)

A fourth track that adds a UniRef50 evolutionary profile, but **only for the
323 sequences used in the CHAMP benchmark** — a live MMseqs2 search against
UniRef50 takes minutes, not seconds, so it cannot run per-request. See
`benchmark/LEVEL2_PSSM_UNIREF50_MMSEQS.md` for why. If skipped, the track just
always reports "not available"; nothing else in CHAMP is affected.

```bash
sudo install -m 644 -o root -g root benchmark/champ_evolutionary.py /opt/champ/champ_evolutionary.py
sudo install -m 644 -o root -g root benchmark/v3_evolutionary_production_coef.json /opt/champ/v3_evolutionary_production_coef.json
sudo install -d -m 755 /opt/champ/pssm_cache_uniref50_mmseqs
sudo install -m 644 benchmark/pssm_cache_uniref50_mmseqs/*.json /opt/champ/pssm_cache_uniref50_mmseqs/
sudo install -m 644 -o root -g root benchmark/level2.py benchmark/pssm_features.py benchmark/pssm_build.py /opt/champ/
sudo install -m 644 -o root -g root chamfinder.py /opt/champ/chamfinder.py   # level2.py imports this; chamfinder_v2.py is already in /opt/champ from step 1
```

`champ_evolutionary.py` imports `level2.py`, which imports scikit-learn at
module level even though this script never calls it directly. The interpreter
that runs it (`CHAMP_EVO_PYTHON`, defaulting to `CHAMP_PYTHON` if unset) must
therefore have sklearn installed — `/usr/bin/python3` on a typical minimal
server will NOT have it (confirmed on this project's dev machine: no system
Python had scikit-learn). Point `CHAMP_EVO_PYTHON` at a venv/conda env that
does, or install scikit-learn for the interpreter you use. This is deliberately
a SEPARATE constant from `CHAMP_PYTHON` so the main core's "stdlib-only, no new
runtime" property is not affected by this optional track's extra dependency.

Smoke test:

```bash
echo '{"sequence":"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWELVMGDGERLEPHTQ"}' \
  | /path/to/sklearn/python3 /opt/champ/champ_evolutionary.py
# -> {"available": false}   (arbitrary sequence, correctly not covered)
```

## 1c. Construct panels (multi-record FASTA)

Uploading a FASTA with two records or more reads it as a panel of CONSTRUCTS of
one protein: the first record is the reference, every other record is aligned to
it, and the report is differential, in reference residue numbering.

```bash
sudo install -m 644 -o root -g root benchmark/champ_panel.py /opt/champ/champ_panel.py
```

It imports `chamfinder_v2.py` as a sibling, so it must live in the same
directory, and it runs under the same stdlib-only `CHAMP_PYTHON` as the main
core. It does NOT use the evolutionary track: that track covers only the 323
benchmark sequences, so on a panel of constructs it would be unavailable for
every row.

**EMBOSS is a soft dependency.** Constructs that differ from the reference by
substitutions alone are compared position by position, and a construct that is
purely the reference with a piece removed or a piece added is resolved by
trimming; neither reaches an aligner. Anything else is aligned with EMBOSS
`needle`, in ONE batch call for the whole panel:

```bash
sudo apt-get install -y emboss      # provides /usr/bin/needle
```

Without it those constructs are listed and reported as not aligned, with the
reason on the page, and the rest of the panel is unaffected. Override the path
with `CHAMP_NEEDLE` if it is somewhere else.

Smoke test:

```bash
printf '{"records":[{"name":"wt","seq":"KLVFFAEDVGSNKGAIIGLMVGGVV"},{"name":"m","seq":"KLVFFAEDVGSNKGAIIGLPVGGVV"}],"window":5,"min_region_len":5,"v2_min_len":15,"epsilon":0.05,"min_identity":0.4,"track_policy":{"amyloid":"calls","v2":"calls","beta":"calls"}}' \
  | python3 /opt/champ/champ_panel.py
# -> "diff_label":"V20P"   and a verdict per track
```

Limits: 10000 records, a reference of 2000 residues, 5000000 residues in total,
20 MB of upload. `web/champ.php` OWNS these (`PANEL_MAX_RECORDS`,
`PANEL_MAX_TOTAL`, `PANEL_MAX_WT_LEN`, `MAX_UPLOAD`) and passes the three panel
caps into the core with the request. `champ_panel.py` carries its own `MAX_*`
constants as a fallback for direct and command-line use only.

**Do not raise one without the other.** Before the caps were made
request-driven, editing only `web/champ.php` changed the error message and
nothing else, because the core still enforced its own hardcoded 1000. If you
change a cap, change it in `web/champ.php`; only touch the Python constants if
you also drive the core directly.

`PANEL_MAX_TOTAL` is usually the one that binds: it divided by
`PANEL_MAX_RECORDS` is the average record length the cap actually permits
(today 500 aa). Raising the record count alone only ever buys more, shorter
records. `PANEL_MAX_WT_LEN` deliberately did NOT rise with the record count,
because alignment cost is the product of the two lengths.

A panel of 10000 constructs of a 500-residue protein measures about 78 s of
core time on proteus and produces a 17 MB `panel.json`, a 9 MB page (1.7 MB
gzipped) and a ~200 MB PHP peak. That is why the nginx block below raises
`fastcgi_read_timeout` AND passes a `PHP_VALUE` override for `memory_limit`,
`upload_max_filesize` and `post_max_size`. The stock 128M `memory_limit` fatals
on `json_decode` of the result before the page is ever built.

## 2. Job directory (NOT web-served)

```bash
sudo install -d -m 0750 -o www-data -g www-data /var/www/proteus-cmm/data/champ_jobs
```

It sits under `data/`, which the site config already denies wholesale, so no
extra nginx rule is needed. Each job gets a CSPRNG-named subdirectory, mode 0750.

## 3. Front controller

```bash
sudo install -d -m 755 /var/www/proteus-cmm/champ
sudo install -m 644 web/champ.php          /var/www/proteus-cmm/champ/champ.php
sudo install -m 644 web/chart.umd.min.js   /var/www/proteus-cmm/champ/chart.umd.min.js
sudo install -m 644 web/champ_logo.png     /var/www/proteus-cmm/champ/champ_logo.png
```

Both static files are required. `chart.umd.min.js` is Chart.js 4.4.1, vendored
here instead of fetched from cdnjs: a CDN fetch tells a third party the IP of
everyone who views a result, and if cdnjs is unreachable the browser drops the
script silently, leaving an empty plot with no error anywhere on the page. The
file is byte-identical to the cdnjs build (its SHA-512 was checked against the
`integrity=` value before installing), so `integrity`/`crossorigin` are dropped
as meaningless same-origin.

Both `<script src>` and the hero `<img src>` are root-absolute (`/champ/...`).
The canonical URL is `/champ` with **no** trailing slash, so a relative path
resolves against the parent and requests `/chart.umd.min.js`, which 404s and
leaves the plot silently empty: the exact failure the vendoring prevents.

Paths are overridable by environment variable (`CHAMP_JOBS_DIR`, `CHAMP_CORE`,
`CHAMP_PYTHON`, `CHAMP_PANEL_CORE` for the construct-panel core, and for the
optional evolutionary track, `CHAMP_EVO_CORE` / `CHAMP_EVO_PYTHON`); the built-in defaults are the PROTEUS paths above, so no
edit is required for a standard install. `CHAMP_EVO_CORE` defaults to
`/opt/champ/champ_evolutionary.py` — if step 1b was skipped, that file simply
does not exist, `proc_open()` fails to start it, and `run_evo_core()` treats that
the same as any other failure: `evolutionary_available = false`, not an error.

Two further variables tune reporting rather than paths, and neither needs to be
set for a standard install. `CHAMP_MIN_REGION_LEN` (default `5`) is the shortest
run of above-threshold residues that counts as a segment rather than a short run;
the effective floor is `max(window, CHAMP_MIN_REGION_LEN)`. `CHAMP_V2_MIN_LEN`
(default `15`) is the peptide/protein boundary. Below it two things follow: the
prion-aware track reads *Not applicable*, because it is fitted on full-length
proteins and scores worse than the plain β scale on peptides; and every track
reports a whole-peptide score rather than a segment list, because a segment
meeting the floor would have to span most of the input. Set either to `1` to
disable it. Both act only on presentation: `chamfinder_v2.py`'s
raw output is stored and served unchanged either way, and both are recorded as
metadata in the JSON download.

The page also carries the PROTEUS site chrome (masthead, footer, sign-in state)
and links `/proteus_logo.png`, `/favicon.ico` and `/api/whoami.php` at the site
root. All three are optional: a missing `whoami.php` just leaves the header's
sign-in links at their static defaults, since the `fetch()` failure is caught and
ignored. On a host that is not PROTEUS, replace the `header`/`footer` blocks.

`job_registry.php` (one directory up) is **optional**: if it is absent, CHAMP
defines no-op `record_user_job()` / `update_user_job_status()` and runs
standalone. On PROTEUS it is present and jobs appear in the central table.

## 4. nginx

Include `deploy/nginx-champ.conf` in the serving `server{}` block, before any
generic `location ~ \.php$`, then `sudo nginx -t && sudo systemctl reload nginx`.

## 5. Result retention

```
15 4 * * * root find /var/www/proteus-cmm/data/champ_jobs -mindepth 1 -maxdepth 1 \
  -type d -mtime +7 -exec rm -rf {} +
```

## 6. Tests

```bash
php tests/test_champ.php      # parser, accession validator, no-shell core wrapper
```

If step 1b was done, set `CHAMP_PYTHON` (or `CHAMP_EVO_PYTHON`) to the
sklearn-enabled interpreter first, or the evolutionary-track tests will
correctly report "unavailable" even for a known sequence — the same failure
mode a misconfigured production deploy would hit.

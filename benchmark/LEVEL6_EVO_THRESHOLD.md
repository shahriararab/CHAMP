# Evolutionary track: threshold provenance

`v3_evolutionary_production_coef.json` ships `"threshold": 0.76`. Unlike the three
thresholds recalibrated in df8965a, this one had no reproducible derivation in this
repository, so it was re-derived from scratch under exactly that commit's protocol:
`level6_evo_threshold_calibration.py`.

## Result: the shipped value is confirmed, not replaced

| | threshold | pooled out-of-fold MCC | P | R |
|---|---|---|---|---|
| shipped | 0.7600 | 0.255 | 0.358 | 0.257 |
| mean of the five training-fold optima | 0.7548 | 0.255 | 0.351 | 0.263 |
| in-sample pooled optimum | 0.7628 | (in-sample MCC 0.256) | | |

Per-fold training optima: 0.7628, 0.8326, 0.6521, 0.7591, 0.7675.

The protocol reproduces the shipped number to within 0.005, and the difference is
invisible in every metric. **0.76 stays.** Re-shipping 0.7548 would churn the deployed
core for no measurable gain, which is the opposite of what df8965a was for.

Dataset: 398 rows over 323 distinct proteins, 173723 residues, 7.6% positive. That
matches the `n_residues` recorded in the coefficient file, so this is the same residue
table the model was fit on. All 323 proteins have a cached UniRef50 MMseqs profile.

## Read `threshold_mcc_full_data` carefully

The same file records `"threshold_mcc_full_data": 0.2551` directly under
`"threshold": 0.76`. That is **the MCC achieved at 0.76 on the full data**, not an
alternative threshold. Scoring the full residue table at 0.76 in-sample returns MCC
0.2551, P 0.3577, R 0.2568, i.e. the field reproduces to four decimals. Read as a
threshold it invites the opposite conclusion, and 0.2551 as an actual cut-off puts
essentially every residue above the line: 138 of α-synuclein's 140.

## Why the track looks silent on α-synuclein

Its recall at the calibrated threshold is 0.26 by design: the model fires on the most
confident residues and is quiet elsewhere. Consequences visible in the web layer, all
correct behaviour rather than defects:

* Across the 323 covered proteins, only 134 (41.5%) contain at least one run of 5+
  consecutive residues above 0.76; at a floor of 7 it is 76 (23.5%). The majority of
  covered sequences therefore report **0 segments plus some short runs**.
* α-synuclein, which is the built-in demo placeholder, is one of them: 7 residues of 140
  clear the threshold, in six runs of 1 to 2 residues, so nothing reaches the reporting
  floor of `max(window, CHAMP_MIN_REGION_LEN)`.

Anyone re-deriving this should reproduce with:

    venv/bin/python benchmark/level6_evo_threshold_calibration.py

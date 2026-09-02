# AmyPro — local copy

Downloaded 2026-08-06 from the AmyPro database, https://amypro.net

| file | source URL | bytes | sha256 |
|---|---|---|---|
| `amypro.fasta` | https://amypro.net/data/amypro.fasta | 60,959 | `4ea90ec3c3863295d7bdb095b9f7fbb932c0d1dd229a3e91310f60e0c38b5d23` |
| `amypro.json` | https://amypro.net/data/amypro.json | 115,711 | `9b7d31b89406499611cbd6d349eaaaa8cdd4d065c3fc964c5bbfd51379770cdd` |

These are the site's own bulk files. AmyPro publishes no version string or release
date with them, so the download date above is the only version marker; re-check
the checksums before relying on a comparison made against an older copy.

## Contents

125 proteins, 156 experimentally annotated amyloidogenic regions.

| class | entries |
|---|---|
| pathogenic | 49 |
| functional amyloid | 45 |
| functional prion | 16 |
| not known | 9 |
| biologically not relevant | 6 |

Top species: *Homo sapiens* (60), *S. cerevisiae* (13), *E. coli* K12 (4).
Sequence length 11–2699 aa (median 153). Region length 4–381 aa (median 17).
15 of the 125 entries carry no annotated region.

## JSON schema

A flat JSON array of 125 objects. All 14 fields are present on every entry:

| field | type | note |
|---|---|---|
| `entry_id` | str | `APxxxxx` accession |
| `sequence` | str | full protein sequence |
| `regions` | dict | `region_1`, `region_2`, … → `{region_indices, region_sequence}` |
| `protein_name`, `species`, `description`, `class_name` | str | |
| `uniprot_id`, `uniprot_start`, `uniprot_end` | str | offsets are strings, not ints |
| `pdb_id`, `prion_domain` | str | `"N/A"` / `"True"`-style strings, not null/bool |
| `pubmed_ids`, `mutations` | list | |

`region_indices` is a `"start-end"` string, **inclusive and 1-based** — the same
convention as `regions` in `chamfinder.py`, so the two can be compared directly
without an off-by-one adjustment.

## Integrity checks run at download time

- FASTA and JSON contain the same 125 accessions, and all 125 sequences are identical between the two files.
- All 156 `region_indices` spans are well-formed and within their sequence bounds.
- All 156 `region_sequence` values equal the corresponding slice of the parent sequence.
- No sequence contains a letter outside the standard 20 amino acids, so every entry can be fed to `chamfinder.py` unmodified.

## Citation

Varadi M, De Baets G, Vranken W, Tompa P, Pancsa R. *AmyPro: a database of
proteins with validated amyloidogenic regions.* Nucleic Acids Research
2018;46(D1):D387–D392. doi:10.1093/nar/gkx950

The site states no explicit reuse licence. Cite the paper above in any work
derived from these files, and check with the authors before redistributing them.

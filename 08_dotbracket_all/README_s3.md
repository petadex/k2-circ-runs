# k2-circ rod screen: MFE structures of every screened circle

The circular MFE structure of each of the 161,292,329 circles screened in the November
2026 run (`../run-2026-11/04_rod_screen/screen.parquet`), both `rod` and `not_rod`
calls. Stage 4 of the screen folded every circle but kept only features computed from
each structure, so these were refolded afterwards (2026-11-20 to 23, watson) with the
command stage 4 used: `RNAfold --circ --noPS` (ViennaRNA 2.7.2).

| file | rows | what |
|---|---:|---|
| `screen_dotbracket.tsv.zst` | 161,292,329 | `sample_name, length, mfe, dot_bracket` |
| `MD5SUMS` | | Checksum of the file above |

- Rows are in the same order as `screen.parquet`; join on `sample_name` (unique).
- `length` is the length screened, after the overlap trim; `dot_bracket` has one
  character per nucleotide. `mfe` is in kcal/mol.
- The rod rows are identical to `../run-2026-11/07_dotbracket/rods_dotbracket.tsv.zst`
  (checked on all 11,308,939).
- Sequences are not stored here; see `../run-2026-11/README.md` for how to rebuild them
  from the Logan selfloops archive.

Only circles that reached the screen are covered: Kraken2-unclassified records of 200 to
6,000 nt after the trim. The other ~739M of the 900,042,456 source records were never
folded.

Code: `08_dotbracket_all/run_dotbracket_all.sh` in the k2-circ-runs repo.

# Step 1 - Ingest report

Generated 2026-12-03 18:07 by `scripts/1_ingest.R`.

## Data
- 36 of 36 recordings have exported data; missing: .
- All recordings use the original WormLab exports (no hand-repaired re-export with a `repair` suffix found yet).
- 2193 data files read (30 per-ring metrics + 3 per-track files per worm track). All metric files agree on which frames each track is present in.
- 14 fps, 8400 frames (600 s) per recording. Pixel size from each WormLab project: 6.67-6.71 um/px. The conditions sheet gives no scale, so it was not cross-checked.

## File names
**0 files have non-standard names; `rename_files.csv` lists each one with a suggested name.** Renaming is optional: the pipeline reads both forms and never renames raw data.

Standard form: `BatchExport_<Metric>[Track_<n>].csv`. Files are matched on the metric name (and track number) only: WormLab adds `.csv_` after the prefix in some exports (`BatchExport.csv_Speed.csv`) and not in others, and either form is accepted without a rename. Videos and projects: `DAYdd_ROUNDdd_RINGdd_...` with single underscores (3-digit rounds such as `ROUND010` are accepted).

| problem | files | recordings |
|---|---|---|

Content checks passed for every ring (all metrics present; track counts agree across files and with WormLab's Track Summary).

## Metadata
- Samplesheet `Date` matches the imaging (video) date for 36 of 36 recordings and the L4 plating date for 0.
- D1_R02_RG1: conditions 'Time Imaged' != video file timestamp (HH:MM)
- D2_R03_RG1: no genotype in the unblinded sample sheet (excluded from step 4)
- D2_R03_RG1: acclimation 11 min (typical 10)
- D2_R03_RG2: no genotype in the unblinded sample sheet (excluded from step 4)
- D2_R03_RG3: no genotype in the unblinded sample sheet (excluded from step 4)
- D2_R04_RG1: no genotype in the unblinded sample sheet (excluded from step 4)
- D2_R04_RG1: conditions 'Time Imaged' != video file timestamp (HH:MM)
- D2_R04_RG2: no genotype in the unblinded sample sheet (excluded from step 4)
- D2_R04_RG3: no genotype in the unblinded sample sheet (excluded from step 4)
- D3_R06_RG1: conditions 'Time Imaged' != video file timestamp (HH:MM)
- D6_R11_RG1: conditions 'Time Imaged' != video file timestamp (HH:MM)
- WormLab detection settings differ between the 36 projects (range across projects; size limits in pixels; 10000 / 0 = limit switched off): maxArea 8750-12000; maxLength 182-218; maxWidth 14.4-17.4; minArea 510-780; minLength 92.3-118; minWidth 7.34-9.27; thresholdLevel 80-100.

## Raw WormLab tracks (before repair)
Debris-like = shorter than 1 s and moving < 100 um. Jump = centroid moving > 1000 um/s between two frames.

| recording_id | raw_tracks | debris_like | longer_than_60s | longest_s | pct_frames_jump | pct_frames_near_edge |
|---|---|---|---|---|---|---|
| D1_R01_RG1 | 5 | 0 | 5 | 600 | 0.00 | 0.0 |
| D1_R01_RG2 | 18 | 0 | 8 | 600 | 0.00 | 0.0 |
| D1_R01_RG3 | 10 | 0 | 8 | 600 | 0.02 | 0.0 |
| D1_R02_RG1 | 11 | 0 | 7 | 600 | 0.01 | 21.7 |
| D1_R02_RG2 | 39 | 0 | 10 | 600 | 0.03 | 0.0 |
| D1_R02_RG3 | 5 | 0 | 5 | 600 | 0.01 | 0.0 |
| D2_R03_RG1 | 7 | 0 | 7 | 600 | 0.01 | 0.0 |
| D2_R03_RG2 | 6 | 0 | 5 | 600 | 0.00 | 0.0 |
| D2_R03_RG3 | 17 | 0 | 12 | 407 | 0.08 | 0.0 |
| D2_R04_RG1 | 9 | 0 | 6 | 600 | 0.03 | 0.0 |
| D2_R04_RG2 | 11 | 0 | 8 | 600 | 0.00 | 0.0 |
| D2_R04_RG3 | 8 | 0 | 8 | 600 | 0.01 | 0.0 |
| D3_R05_RG1 | 5 | 0 | 5 | 600 | 0.01 | 0.0 |
| D3_R05_RG2 | 8 | 0 | 8 | 600 | 0.01 | 0.0 |
| D3_R05_RG3 | 11 | 0 | 9 | 600 | 0.01 | 0.0 |
| D3_R06_RG1 | 9 | 0 | 9 | 600 | 0.03 | 0.0 |
| D3_R06_RG2 | 8 | 0 | 8 | 600 | 0.01 | 0.0 |
| D3_R06_RG3 | 8 | 0 | 8 | 600 | 0.01 | 0.0 |
| D4_R07_RG1 | 5 | 0 | 5 | 600 | 0.02 | 0.0 |
| D4_R07_RG2 | 5 | 0 | 5 | 600 | 0.00 | 0.0 |
| D4_R07_RG3 | 6 | 0 | 6 | 600 | 0.00 | 0.0 |
| D4_R08_RG1 | 9 | 0 | 7 | 600 | 0.00 | 0.0 |
| D4_R08_RG2 | 21 | 0 | 7 | 600 | 0.01 | 2.9 |
| D4_R08_RG3 | 11 | 0 | 9 | 600 | 0.01 | 0.0 |
| D5_R09_RG1 | 7 | 0 | 5 | 600 | 0.00 | 0.0 |
| D5_R09_RG2 | 8 | 0 | 8 | 600 | 0.01 | 0.0 |
| D5_R09_RG3 | 16 | 0 | 13 | 600 | 0.03 | 0.0 |
| D5_R10_RG1 | 8 | 0 | 8 | 600 | 0.05 | 0.0 |
| D5_R10_RG2 | 16 | 0 | 11 | 600 | 0.02 | 0.0 |
| D5_R10_RG3 | 9 | 0 | 9 | 600 | 0.00 | 0.0 |
| D6_R11_RG1 | 6 | 0 | 6 | 600 | 0.00 | 0.0 |
| D6_R11_RG2 | 8 | 0 | 8 | 600 | 0.01 | 0.0 |
| D6_R11_RG3 | 7 | 0 | 7 | 600 | 0.01 | 0.0 |
| D6_R12_RG1 | 8 | 0 | 8 | 600 | 0.00 | 0.0 |
| D6_R12_RG2 | 17 | 0 | 14 | 460 | 0.01 | 0.0 |
| D6_R12_RG3 | 9 | 0 | 8 | 600 | 0.00 | 0.0 |


# espaulding_002.DUP229_DUP239_DUP248

WormLab tracking of *C. elegans* strains DUP229, DUP239, DUP248 and N2 (reference).
- 12 plates (= rounds) × 3 rings, 5 worms per ring: 36 recordings.
- 2 plates per day over 6 days: rounds 1–2 = day 1, 3–4 = day 2, … 11–12 = day 6.
- Each ring holds one strain. Strains are spread evenly over the 6 rings of each day: N2 has 1 ring in 6 (30 worms), and each DUP strain has 50 worms.
- Which strain is in which ring is read from the unblinded sample sheet; the cipher letters (A–F) can change between rounds.
- **Rounds 3 and 4 (day 2) have no strain record** (confirmed by the lab, Dec 2026). Their rings are still read, tracked and QC'd in steps 1–3, but step 4 leaves them out. That leaves 30 recordings for the comparison: N2 5 rings, DUP229 8, DUP239 8, DUP248 9. If the strains are found, fill them into the unblinded sample sheet and rerun; nothing else needs to change.

The pipeline is the one developed for the N2 vs RM2209 experiment (`espaulding_001.RM2209`). It has been generalised for any number of strains and rounds; everything specific to this dataset is in `scripts/config.yml`.

## Folders

The pipeline (`scripts/`, `output/`, this README) sits in `espaulding_002.DUP229_DUP239_DUP248/`. The raw `WORMLAB_*` folders sit one level up, in the experiment folder (`2026_DUP229_DUP239_DUP248_N2/`). The scripts find them there.

| Folder | Contents |
|---|---|
| `WORMLAB_DATA_FILES/` | Raw WormLab CSV exports, `ROUND_x/RING_y/` (**read-only**) |
| `WORMLAB_METADATA/` | Sample sheets and conditions (xlsx) |
| `WORMLAB_PROJECT_FILES/` | WormLab projects; only the settings in the `.wpr` files are read |
| `WORMLAB_VIDEO_FILES/`, `WORMLAB_SCALE_IMAGES/` | Videos and scale images (not read by the pipeline) |
| `scripts/` | The pipeline: 4 R scripts, `config.yml` (all settings), `R/` (helpers) |
| `output/` | One folder per script, with the same name. Each opens with a short `*_REPORT.md`. |

## Run it

From this folder:

```
Rscript scripts/run_all.R        # all 4 steps (step 1 reads every file from the share and takes longest)
Rscript scripts/run_all.R 2      # from step 2 on (e.g. after changing repair settings)
```

The raw data are never modified. Each run writes a log to `output/logs/`. `output/_cache/` holds machine-only data passed between steps; it is not meant for review.

## The 4 steps

**Start each step's folder by reading its report.**

| Step | Reads | What it does | Writes (`output/<step>/`) |
|---|---|---|---|
| **1 · `1_ingest.R`** | raw CSVs, metadata sheets, `.wpr` settings | Uses each ring's hand-repaired re-export if there is one; checks every file name; builds one row per recording from all the metadata (strain and cipher from the sample sheets) and logs any disagreements; reads every CSV layout; summarises the raw WormLab tracks | `INGEST_REPORT.md`, `recordings.csv`, `rename_files.csv` (each badly named file → suggested name) |
| **2 · `2_track_repair.R`** | step 1 | Re-joins fragmented tracks into worms (below); detects touching, crossing and clumping; lists every event to check while repairing tracks in WormLab | `REPAIR_REPORT.md`, `review_queue.csv` (the work list), `track_mapping.csv` (WormLab track → worm), `plots/<recording>.png` |
| **3 · `3_build_dataset.R`** | steps 1–2 | Builds the analysis tables; applies worm QC (≥ 30 s, coverage, normal size); counts worms against the known 5 per ring; summarises contact | `DATASET_REPORT.md`, `worms_frames.csv.gz`, `worms_summary.csv`, `recordings_summary.csv`, `contacts.csv`, `posture_frames.csv.gz`, `plots/` |
| **4 · `4_genotype_compare.R`** | step 3 | Summarises every metric by strain and compares the strains with a mixed model, so the worms of a ring and the rings of a plate are not treated as independent: an overall strain test, then every pair of strains (each strain vs N2 first). Metrics are reported in three families (below) | `GENOTYPE_REPORT.md`, `strain_summary.csv`, `genotype_stats.csv`, `genotype_pairs.csv`, `plots/vs_reference.png`, `plots/genotype_violins.png`, `plots/genotype_violins_other.png`, `plots/spread_by_recording.png` |

**For analysis, use `3_build_dataset/worms_frames.csv.gz`.** It has one row per worm per frame. Keep rows where `worm_qc_pass` and `frame_qc_ok` are TRUE.

## Metrics compared between strains (step 4)

Each worm contributes one value per metric: its mean over the frames in which it was tracked on its own.

| Family | Metrics |
|---|---|
| **Priority** | Activity, wave initiation rate (both analysed on a log scale, so the comparison is a ratio), center-point speed (signed: tail-first movement counts as negative) |
| **Additional** | Dynamic amplitude / stretch, asymmetry, self-contact distance, body area, body width |
| **Other** | Speed over 1 s windows (unsigned), reversals and omega bends per minute, fraction idle, body length, contact and clumping |

Multiple-testing correction (Holm) is applied within each family, and within each metric across the 6 pairs of strains. Signed center-point speed depends on WormLab's head/tail call, so it is provisional until direction has been corrected by hand in WormLab.

## Settings for this dataset (`scripts/config.yml`)

- `metadata_files`: the three sheet names.
- `design`: 12 rounds, 3 rings, the day of each round, and `strains` (N2 first = the reference for comparisons). A recording whose strain is missing from the sample sheet, or not in this list, is reported in step 1 and left out of step 4.
- `files.smoothing_word`: this dataset's exports are named `BatchExport_<Metric>.csv` (no `KALMANSMOOTHED`).
- `files.per_ring_metrics`: the 30 per-ring exports every ring is checked for. This includes 12 WormLab swimming metrics; five of them (Activity, Wave Initiation Rate, Dynamic Amplitude (Stretch), Asymmetry, Self Contact Dist) are carried through to the worm tables and compared in step 4.

## How track repair works (short version)

WormLab loses a worm when it touches another worm, leaves the frame edge, or is mis-detected, and then starts a new track. Step 2 decides which fragments belong to the same worm.

1. **Rules.** Tracks are cut at impossible jumps. Each fragment is classed as worm, clump (2+ worms seen as one) or debris.
2. **Scoring.** Every possible re-join within a few seconds and within reach is scored by a simple statistical model: a logistic regression on distance, direction, speed and body size, plus context such as edge, turning and crowding.
3. **Training without human labels.** The model learns from WormLab's own long, unbroken tracks in this dataset. Gaps are cut into them, so the right answer is known.
4. **Testing.** It is tested on recordings it was not trained on, and compared against a simple nearest-position rule.
5. **Linking.** Links are chosen one-to-one. Each link carries a **confidence**: its estimated probability of being right, given the competing options.

`2_track_repair/REPAIR_REPORT.md` explains the model's exact form and weights, its training data and key assumption, its test results and its limits.

## Finishing the repair in WormLab

The automatic repair above is a guide; the final repair is done by hand in WormLab, where direction (head/tail) is also set.

1. Open `output/2_track_repair/review_queue.csv`. It is a work list sorted by recording, then worm, then frame.
2. For each recording, open its WormLab project (`recording_name`). Work through worm W01's rows in frame order, then W02, and so on. At each row, go to `frame_lost` / `frame_found`, answer `what_to_check`, and fix the track if needed. A crossing is listed under both of its worms. `(from clump)` after a worm ID means WormLab first saw that worm coming out of a clump, so who it was before is unknown.
3. Add direction to the tracks.
4. Re-export all data with a `repair` suffix, in the file names (e.g. `..._Area_repair.csv`) or the folder name. The `RING_x_REPAIRED/` folders already in `WORMLAB_DATA_FILES/` are recognised; while they are empty, the original export is used.
5. Run `Rscript scripts/run_all.R`. Step 1 uses the repaired files for every ring that has them and ignores that ring's original export. `recordings.csv` (`data_version`) and `INGEST_REPORT.md` say which recordings are repaired.

If a ring is not recognised as repaired, the matching rule is `paths.repair_pattern` in `config.yml`. Forward/reverse metrics are still excluded until the repaired data with corrected direction have been checked.

## File names

Data files are identified by the metric name in the file name (e.g. `Curvature MapTrack_3`, `Direction`). Whether WormLab wrote `.csv_` after the prefix (`BatchExport.csv_Speed.csv` vs `BatchExport_Speed.csv`) does not matter and is never flagged.

`1_ingest/rename_files.csv` lists every file whose name has a real problem (wrong prefix, misspelled metric, double underscores), with a suggested name and the reason. Renaming is optional: the pipeline reads both forms and never renames raw data. Rounds 10–12 are written `ROUND010`–`ROUND012` in video and project names; this is accepted.

## Caveats

- WormLab often swaps head and tail, so its forward/reverse fractions are not used. Speed is measured from centroid displacement over 1 s.
- Without rounds 3–4, N2 has 5 rings and the DUP strains 8–9 each. Power depends on the number of rings, so comparisons against N2 are the least precise.

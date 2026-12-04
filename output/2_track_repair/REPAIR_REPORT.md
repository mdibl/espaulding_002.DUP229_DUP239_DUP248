# Step 2 - Track repair report

Generated 2026-12-03 18:09 by `scripts/2_track_repair.R`. Settings: `scripts/config.yml` (sections `repair`, `link_model`, `contact`). Model code: `scripts/R/utils_linkmodel.R`.

## Summary
- 371 WormLab tracks became 371 fragments: 0 debris, 31 clumps (2+ touching worms detected as one object), 340 worm fragments.
- 98 links re-joined worm fragments, giving 242 worm identities for 36 recordings x 5 worms = 180 real worms.
- `review_queue.csv` lists 406 events to check while repairing the tracks in WormLab (641 rows, because a crossing is listed under both worms): 235 crossing, 71 unlinked fragment, 87 gap link, 2 small object, 11 clump link.
- On held-out recordings the link model picked the right continuation 99.9% of the time; the simple nearest-position rule 99.7%. The model is not more accurate than common sense at *choosing*; what it adds is a calibrated confidence for each call, which shows which calls in the review queue are least certain.

## 1. What the repair does
Rules (fixed thresholds in `config.yml`, no learning):
1. **Cut** each WormLab track where its centroid jumps > 250 um in one frame or its area suddenly changes by > 50% (another worm merging or leaving).
2. **Classify** each fragment: *debris* (< 14 frames and moving < 100 um, or impossible size), *clump* (area or length > 1.6x the recording's typical single worm), otherwise *worm*.
3. **Candidates**: fragment B is a candidate continuation of fragment A if B starts 1-70 frames (5 s) after A ends - up to 420 frames if both are at the frame edge - and within reach (300 um + 400 um/s x gap).

Learned (the link model, sections 2-6):
4. **Score** every candidate with the probability that it is the same worm.
5. **Choose** links one-to-one across the whole recording so the total probability is highest (Hungarian algorithm), never linking two fragments that overlap in time, and only if the probability is at least 0.2.
6. **Clumps and crossings**: match worms going into and out of clumps on body size; for every crossing, estimate whether the two worms kept their identities.

## 2. Why a model
Fixed rules have to guess how much each cue matters - e.g. how far a worm can plausibly move during a 3 s gap, or whether body size or position should win when they disagree - and the right answer changes near the frame edge (only part of the body is visible) or during a turn (position is hard to predict). Instead of guessing, the weights are fitted to cases where the right answer is known, and the result is a probability that can be checked against held-out data.

## 3. What the model is
Two **logistic regressions** - the same kind of model as a standard dose-response or presence/absence fit, not a neural network. Each one adds up a few measured differences, each multiplied by a fitted weight, and converts the sum into a probability between 0 and 1. A small ridge penalty (shrinking weights towards 0) is used because clean training data separate the classes almost perfectly, which would otherwise make the weights unstable.

- **Motion model** (gaps up to 5 s, or 30 s at the frame edge): `p = logistic( b0 + b1*distance + b2*gap + b3*direction change + b4*speed change + b5*length diff + b6*area diff + b7*width diff + b8*edge + b9*turning + b10*omega + b11*crowding + distance x (gap, edge, turning, crowding) )`
- **Identity model** (clumps and long gaps, where position is no longer informative): body length, area and width differences, gap length, and size x gap.

What is measured (all from the 1 s of track either side of the break; 3 s, 1 s away from the clump, for the identity model):

| feature | measures |
|---|---|
| f_logdist | log(1 + distance in um between B's first position and A's velocity-extrapolated position) |
| f_loggap | log(gap in frames between A's last and B's first frame) |
| f_heading | direction change between A's last 1 s of motion and B's first 1 s (0 = same, 1 = opposite; 0.5 if either is barely moving) |
| f_speedratio | |log speed ratio| between A's last 1 s and B's first 1 s |
| f_dlen | |log ratio| of median body length (A's last 1 s vs B's first 1 s) |
| f_darea | |log ratio| of median body area |
| f_dwidth | |log ratio| of median body width |
| f_edge | log(1 + distance of A's end from the frame edge, um) |
| f_turn | how sharply A was turning in its last 1 s (radians) |
| f_omega | A was in an omega bend in its last 1 s |
| f_crowd | number of other worms within contact.crowd_radius_um of A's end |

Fitted weights, per 1 standard deviation of each measure (comparable across measures). Negative = makes a link less likely. Largest first:

| motion_model | weight |
|---|---|
| distance from predicted position | -3.78 |
| distance x edge distance | -3.56 |
| gap length | 1.38 |
| body area difference | -0.92 |
| distance x worms nearby | -0.91 |
| body width difference | -0.79 |
| other worms nearby | -0.44 |
| change of direction | -0.40 |
| distance x turning | 0.38 |
| turning before the break | -0.28 |
| omega bend before the break | 0.28 |
| change of speed | -0.26 |
| distance from frame edge | 0.22 |
| body length difference | 0.10 |
| distance x gap | -0.01 |

How to read the top motion terms: the further fragment B starts from where A was heading, the less likely the link (distance -3.78). The distance x edge-distance term (-3.56) means distance counts more when the break happens far from the frame edge, i.e. near the edge larger jumps are tolerated, because only part of the worm is visible there.

| identity_model | weight |
|---|---|
| body area difference | -3.67 |
| area difference x gap | 1.65 |
| body width difference | -0.85 |
| length difference x gap | 0.70 |
| gap length | -0.15 |
| body length difference | 0.03 |

## 4. Where the training answers come from
- **No human labels.** WormLab follows most worms without a break for long stretches. 285 such tracks (each at least 40 s long) are taken as ground truth.
- **Artificial breaks.** In each track up to 30 points are chosen and a gap of 1 to 70 frames is cut out (up to 420 near the edge). The piece after the gap is the right answer. Points near the frame edge, in turns or omega bends, or with another worm within 1 mm are 4x more likely to be chosen, because that is where real breaks happen: 3739 of 8026 breaks were at such places.
- **Wrong answers.** Every other worm visible at the moment the gap ends, and within reach, is a wrong candidate (1936 in total). For the identity model, the same worm 5-200 s later is the right answer and every other worm at that time is wrong (2430 tests).
- **Key assumption:** WormLab's unbroken tracks are correct. If WormLab silently swapped two worms inside a track, the model learned from that mistake. The crossing check (section 6) and the repair of every queued event in WormLab are the safeguards.

## 5. How it was tested
The model was fitted on 19 recordings and tested on the other 17 (split within each strain), so every test break comes from recordings it never saw. The final model used on the data was then refitted on all recordings. The nearest-position rule (pick the candidate closest to where the worm was heading) is shown as a common-sense baseline.

| situation | breaks | model_correct_pct | nearest_rule_correct_pct |
|---|---|---|---|
| all held-out breaks | 3750 | 99.9 | 99.7 |
| easy | 2040 | 100.0 | 100.0 |
| hard: near edge / turning / other worm close | 1710 | 99.7 | 99.4 |

| situation | tests | model_correct_pct | closest_size_rule_correct_pct |
|---|---|---|---|
| held-out long-gap identity tests | 1160 | 44.1 | 47.7 |

Does the confidence mean what it says? Held-out links grouped by their confidence (motion model):

| confidence | links | mean_confidence | fraction_correct |
|---|---|---|---|
| [0.5,0.7) | 51 | 0.600 | 0.902 |
| [0.7,0.8) | 41 | 0.748 | 1.000 |
| [0.8,0.9) | 78 | 0.858 | 1.000 |
| [0.9,0.95) | 86 | 0.928 | 1.000 |
| [0.95,0.99) | 233 | 0.975 | 1.000 |
| [0.99,1] | 3261 | 1.000 | 1.000 |

**Reading this:** for short gaps both the model and the simple rule are almost always right; the model's advantage is that it says *how sure* it is, shown as `confidence` in the review queue. For clumps and long gaps, body size separates same-strain worms only weakly (see the identity row), so those links are rarely made and appear in the review queue as unlinked fragments.

## 6. How it is used on the real data
- **Confidence of a link** = its probability / (its probability + probabilities of all competing candidates for the same end or start + 7.8e-05 for 'none of them'). With no competitor and a high probability it is close to 1; two similar candidates give about 0.5 each.
- **Clumps**: every way of matching worms in to worms out (including 'left unseen') is weighed by the identity model; a link's confidence is the share of the total weight held by matchings that contain it.
- **Crossings**: when two worms cross and WormLab keeps both tracks, the before/after ends are scored both ways; confidence = probability the identities were kept. Swaps are never changed automatically.
- **Simple-rule check**: for each applied link, the report checks whether the nearest-position rule (links) or closest-body-size rule (clump links) would have made the same call. 8 of 98 applied links disagree: D1_R01_RG2 W06 (t13 -> t14, frame 1416); D1_R02_RG2 W07 (t8 -> t9, frame 1565); D1_R02_RG2 W07 (t10 -> t11, frame 1687); D1_R02_RG2 W07 (t12 -> t13, frame 1738); D1_R02_RG2 W07 (t23 -> t24, frame 3615); D1_R02_RG2 W07 (t25 -> t26, frame 3796); D1_R02_RG2 W07 (t27 -> t28, frame 3867); D1_R02_RG2 W07 (t36 -> t37, frame 5546). These are worth a closer look in WormLab.

## 7. Limits - when not to trust it
- Artificial breaks in clean tracks are easier than real ones, which happen at collisions and edges. Expect real accuracy to be somewhat lower than the test table, especially for edge re-entries with long gaps (beyond most training gaps).
- Body size barely tells same-strain worms apart, so identity after a long clump is genuinely uncertain. Those cases are left unlinked rather than guessed.
- Crossing confidence uses only the positions just before and after the crossing, not WormLab's continuous tracking through it, so it is pessimistic for long crossings.
- Debris / clump classes are threshold rules; `small_object` items in the queue are worm-sized-but-small detections that were excluded.

## 8. Results per recording
| recording_id | tracks | fragments | debris | clumps | links | identities | lowest_conf | review_events |
|---|---|---|---|---|---|---|---|---|
| D1_R01_RG1 | 5 | 5 | 0 | 0 | 0 | 5 | - | 3 |
| D1_R01_RG2 | 18 | 18 | 0 | 0 | 9 | 9 | 0.44 | 18 |
| D1_R01_RG3 | 10 | 10 | 0 | 1 | 3 | 6 | 0.95 | 14 |
| D1_R02_RG1 | 11 | 11 | 0 | 3 | 1 | 7 | 1.00 | 11 |
| D1_R02_RG2 | 39 | 39 | 0 | 0 | 31 | 8 | 0.20 | 38 |
| D1_R02_RG3 | 5 | 5 | 0 | 0 | 0 | 5 | - | 9 |
| D2_R03_RG1 | 7 | 7 | 0 | 0 | 0 | 7 | - | 11 |
| D2_R03_RG2 | 6 | 6 | 0 | 0 | 1 | 5 | 1.00 | 4 |
| D2_R03_RG3 | 17 | 17 | 0 | 3 | 3 | 11 | 0.57 | 24 |
| D2_R04_RG1 | 9 | 9 | 0 | 2 | 0 | 7 | - | 7 |
| D2_R04_RG2 | 11 | 11 | 0 | 0 | 2 | 9 | 1.00 | 11 |
| D2_R04_RG3 | 8 | 8 | 0 | 0 | 0 | 8 | - | 11 |
| D3_R05_RG1 | 5 | 5 | 0 | 0 | 0 | 5 | - | 8 |
| D3_R05_RG2 | 8 | 8 | 0 | 1 | 1 | 6 | 0.96 | 8 |
| D3_R05_RG3 | 11 | 11 | 0 | 1 | 2 | 8 | 1.00 | 16 |
| D3_R06_RG1 | 9 | 9 | 0 | 1 | 2 | 6 | 0.94 | 11 |
| D3_R06_RG2 | 8 | 8 | 0 | 1 | 0 | 7 | - | 7 |
| D3_R06_RG3 | 8 | 8 | 0 | 0 | 2 | 6 | 1.00 | 14 |
| D4_R07_RG1 | 5 | 5 | 0 | 0 | 0 | 5 | - | 4 |
| D4_R07_RG2 | 5 | 5 | 0 | 0 | 0 | 5 | - | 5 |
| D4_R07_RG3 | 6 | 6 | 0 | 0 | 0 | 6 | - | 1 |
| D4_R08_RG1 | 9 | 9 | 0 | 1 | 1 | 7 | 0.97 | 7 |
| D4_R08_RG2 | 21 | 21 | 0 | 12 | 1 | 8 | 1.00 | 10 |
| D4_R08_RG3 | 11 | 11 | 0 | 0 | 4 | 7 | 1.00 | 17 |
| D5_R09_RG1 | 7 | 7 | 0 | 0 | 1 | 6 | 1.00 | 4 |
| D5_R09_RG2 | 8 | 8 | 0 | 0 | 1 | 7 | 1.00 | 9 |
| D5_R09_RG3 | 16 | 16 | 0 | 1 | 8 | 7 | 0.59 | 18 |
| D5_R10_RG1 | 8 | 8 | 0 | 0 | 2 | 6 | 1.00 | 12 |
| D5_R10_RG2 | 16 | 16 | 0 | 3 | 5 | 8 | 0.63 | 16 |
| D5_R10_RG3 | 9 | 9 | 0 | 0 | 2 | 7 | 1.00 | 9 |
| D6_R11_RG1 | 6 | 6 | 0 | 0 | 0 | 6 | - | 4 |
| D6_R11_RG2 | 8 | 8 | 0 | 0 | 1 | 7 | 1.00 | 21 |
| D6_R11_RG3 | 7 | 7 | 0 | 0 | 1 | 6 | 1.00 | 17 |
| D6_R12_RG1 | 8 | 8 | 0 | 0 | 3 | 5 | 1.00 | 6 |
| D6_R12_RG2 | 17 | 17 | 0 | 0 | 9 | 8 | 1.00 | 14 |
| D6_R12_RG3 | 9 | 9 | 0 | 1 | 2 | 6 | 0.78 | 7 |

## 9. How to use the review queue
Track repair is finished by hand in WormLab. The research tech uses `review_queue.csv` as a work list while repairing the tracks (and adding direction) in WormLab, then re-exports all data into the data folder with a `repair` suffix. Step 1 then reads the repaired files instead of the originals.
1. Open `review_queue.csv`. It is sorted by recording, then worm, then frame.
2. Open the recording's WormLab project (`recording_name`). Take worm W01 first and step through its rows in frame order, then W02, and so on; then go on to the next recording.
3. At each row, go to `frame_lost` / `frame_found`, answer `what_to_check`, and fix the track in WormLab if needed. The full-frame plots in `plots/` show every track and link for comparison.
4. When all recordings are done, re-export all data with the `repair` suffix and rerun `Rscript scripts/run_all.R`.

### Columns of `review_queue.csv`
| column | meaning |
|---|---|
| `recording_name` | WormLab project to open (the `.wpr` file name). |
| `confidence` | The model's estimated probability that the automatic call is right (section 6). **Blank = not scored**: a crossing where one track starts or ends inside it, an unlinked fragment with no earlier fragment free to continue it, or a small object (a size rule, not a link). |
| `event_type` | `edge_reentry` (worm left the frame and came back), `gap_link` (track lost and found again inside the frame), `clump_link` (worm matched across a clump), `unlinked_fragment` (new identity mid-recording, not linked), `crossing` (two tracked worms crossed; listed under each of the two worms), `small_object` (too small to be a whole worm). |
| `recording_id`, `video_file` | The pipeline's recording ID and the video. |
| `worm_id` | Worm identity after the automatic repair. `(from clump)` = WormLab first saw this worm coming out of a clump of merged worms, so who it was before the clump is unknown. This label appears only in this file. |
| `tracks` | WormLab track numbers: `t3 -> t8` = track 3 was linked to track 8; `t2 & t5` = tracks 2 and 5 crossed. |
| `frame_lost`, `frame_found` | Frame where the worm was lost and where it was found again. For a crossing: the first and last frame of the overlap. |
| `what_to_check` | The question to answer in WormLab, in plain words. For a crossing it starts with the other worm, e.g. `Crossed W05.` |


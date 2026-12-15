# SMI analysis code

Code for the analyses of the Synchrony Modulation Index (SMI) in parent-child
fNIRS hyperscanning data. The SMI of a brain region measures how much the
intra-brain node strength of the region differs between periods of high and
periods of low inter-brain synchrony of the same region.

The MATLAB steps compute the measures; the R scripts compute the statistics
and draw the figures.

## Requirements

- MATLAB (written and run with R2024b), with the Statistics and Machine
  Learning Toolbox.
- R, for the statistical tests and the figures, with the packages dplyr,
  tidyr, ggplot2, rstatix, MBESS, effsize, afex, patchwork, scales,
  ggpubr and car.

## Input data

1. Wavelet transforms: a folder with two `.mat` files per dyad, one per
   participant, holding the continuous wavelet transform of the HbO and
   HbR signal of every region of interest, the time stamps of the samples
   and the event markers. Every file in the folder is processed; the
   folder defines the sample. The file names hold the dyad and the
   subject number (`..._grp=<dyad>_ses=<session>_sub=<subject>.mat`). The
   participant with the odd subject number is the parent.
2. Game records for the window matrices (step 1): the start time of every
   game (`trial_game_start_times.csv`) and the positions of the
   two players over time (`trial_game_positions.csv`).
3. Game records for the behavioral measures (step 5): the positions of the
   two players over time (`game_positions.csv`) and the list of the games of
   every dyad (`game_list.csv`).

## Setup

1. Copy `config/local_paths_template.m` to `config/local_paths.m`.
2. Edit the paths in `config/local_paths.m` so that they point to the data.

All settings of the analysis are in `config/smi_config.m`.

## Run order

Run the steps from the `matlab` folder, in this order.

| Step | Script | What it does | Output (in `output/`) |
|---|---|---|---|
| 1 | `step1_build_wtc_matrices` | Wavelet transform coherence between and within the two brains of every dyad, averaged in sliding windows, for HbO and HbR | `wtc_window_matrices_<signal>.mat`, `build_excluded_dyads_<signal>.csv`, `build_messages_<signal>.csv` |
| 2 | `step2_compute_smi` | SMI per dyad, role and region | `smi_<signal>.csv` |
| 3 | `step3_smi_shuffle_null` | Null distribution of the SMI: the SMI computed again after circular time shifts of one participant of every dyad (a long computation) | `smi_shuffle_null_<signal>.csv`, `smi_shuffle_per_dyad_<signal>.csv`, `smi_shuffle_excluded_dyads_<signal>.csv` |
| 4 | `step4_specificity` | Specificity scores: modulation of every region by the inter-brain synchrony of every seed region | `specificity_<signal>.csv` |
| 5 | `step5_behavior` | Mean directional alignment and alignment stability of every game and dyad | `behavior_per_game.csv`, `behavior_per_dyad.csv` |
| 6 | `step6_smi_by_threshold` | SMI with alternative thresholds of inter-brain synchrony, and the number of trials behind the low and the high set | `smi_by_threshold_<signal>.csv`, `trials_per_set_by_threshold_<signal>.csv` |
| 7 | `step7_smi_graded` | Graded versions of the SMI (bins, and one weight per window) | `smi_graded_<signal>.csv` |
| 8 | `step8_smi_by_block` | SMI computed separately for the blocks of trials | `smi_by_block_<signal>.csv` |
| 9 | `step9_intra_brain_difference` | Mean intra-brain difference matrices: coherence of every pair of regions in windows of high minus low inter-brain synchrony of each seed region | `intra_brain_difference_<signal>.csv` |

Steps 2, 4, 6, 7, 8 and 9 each need only the output of step 1. Step 3 reads
the wavelet transforms directly. Step 5 needs the output of step 2 for the
list of dyads.

Step 3 needs the Parallel Computing Toolbox to run the shifts of a dyad in
parallel; without it the shifts run one after the other.

## Statistics and figures (R)

Run the R scripts from the `R` folder, after the MATLAB steps, in the order
of their numbers (`03_specificity.R` reads the table of `01_smi_against_zero.R`,
and `04_behavior.R` the table of `03_specificity.R`). They read
the tables in `output/` and write their tables to `output/stats/` and their
figures to `output/figures/`.

| Script | What it does |
|---|---|
| `01_smi_against_zero.R` | One-sample t-tests of the SMI against zero per region and role, FDR correction, Hedges g, figures |
| `02_smi_shuffle.R` | Test of the SMI against its null under circular time shifts: p-values with FDR correction, null distributions with the observed means, and the figure of uncorrected against corrected p-values |
| `03_specificity.R` | Specificity analysis for the seeds with a significant SMI: repeated-measures ANOVA over the target regions, tests against zero, contrasts of the seed region against the other regions, figure |
| `04_behavior.R` | SMI and behavior: forward stepwise regression of each behavioral measure on the SMI of the seeds with a significant specificity ANOVA, with cross-validation, bootstrap and assumption checks, scatter plots |
| `05_smi_by_threshold.R` | Tests of the SMI against zero at every pair of thresholds, heat maps, and the trials behind the low and the high set |
| `06_smi_graded.R` | Tests of the graded versions of the SMI, heat maps, and the agreement of the continuous version with the SMI across dyads |
| `07_smi_by_block.R` | Paired comparison of the SMI between the two blocks, repeated-measures ANOVA, figure |
| `08_intra_brain_difference.R` | Figure of the mean intra-brain difference matrices, parents and children |

## Folders

- `config/`: paths and settings.
- `matlab/`: one script per step, and the functions they call in
  `matlab/functions/`.
- `matlab/functions/third_party/`: `smoothwavelet.m` by Aslak Grinsted
  (MIT License, see the notice in the file).
- `R/`: one script per analysis, and the functions they call in
  `R/functions/`.
- `output/`: created by the steps; not tracked by git.

## License

The code is released under the MIT License (see `LICENSE`), copyright SANS
Lab, University of Haifa. `matlab/functions/third_party/smoothwavelet.m` is
by Aslak Grinsted and carries its own MIT License notice.

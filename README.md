# Random forest classification of anatomical origin

These scripts reproduce the human classification workflow underlying Figure 4, starting with the ASV count table. The separate cross-study analysis in Figure 7E and figure and table formatting are outside this workflow.

## Requirements

The study used R 4.5.3 and randomForest 4.7-1.2. Steps 05 and 07 require randomForest. All other packages are distributed with R. If needed, install the package with `install.packages("randomForest")` and check its version with `packageVersion("randomForest")`.

## Input files

Place the eight scripts and all three CSVs in one working directory. This code package contains the strategy definitions. The two sample-level input files are required separately. The raw sequencing reads referenced in the article require upstream processing before use here.

- `metadata.csv` contains SampleID, SampleType and CadaverID. Each of 19 cadavers contributes one sample per site. X denotes cardiac blood and is excluded if present. The seven site codes are P1 (EAC), P2 (NC), P3 (OC), P4 (AN), Q (TR), F1 (PH) and C2 (TC).
- `asv_table_noX.csv` has ASV_ID as the first column, followed by 133 columns of nonnegative integer counts with headers matching the non-blood SampleID values. The study input contains 30,536 ASV rows before fold-specific filtering.
- `Strategies.csv` defines 95 candidate groupings. Semicolons separate classes and underscores join sites. The aliases organ and surfaces (or surfaces_group) represent TC/PH/TR and EAC/NC/OC/AN, respectively. Omitted sites are excluded from that strategy.

Preserve the original ordering of the metadata, ASV and strategy rows for exact replication. Step 05 uses the strategy row index when assigning random seeds.

## Running the analysis

In a fresh RStudio session, set the working directory to the folder containing the scripts and input files. Run this block from the console.

```r
source("01_input_audit.R")
source("02_outer_folds.R")
source("03_inner_folds.R")
source("04_rf_preprocessing.R")
source("05_rf_inner_tuning.R")
source("06_strategy_selection.R")
source("07_outer_predictions.R")
source("08_outer_performance.R")
```

Alternatively, run each script in order with Rscript from the same directory. Outputs are written to the working directory. Keep the filename `04_rf_preprocessing.R` unchanged because steps 05 and 07 load its functions.

## Workflow

1. Check sample identifiers, counts, site assignments and uniqueness of anatomical partitions. The audit is recommended. Later steps do not read its output.
2. Assign cadavers to five outer folds in each of five repeats using seed 42.
3. Within each outer training set, assign cadavers to four inner folds using seed 43.
4. Determine training-specific feature filters and six candidate mtry rules. Normalization uses each sample's total count before filtering.
5. Tune mtry for every strategy using mean inner-fold accuracy. Each forest contains 1,000 trees. This is the most time-consuming step. Two workers are used by default. For one worker, run `Rscript 05_rf_inner_tuning.R . . 1` from a terminal. Rerunning the step can resume from matching checkpoints in `05_rf_checkpoints/`.
6. Rank strategies using mean inner accuracy multiplied by the square root of the retained class fraction and by the retained training sample fraction. Select one strategy per outer training set.
7. Refit the fixed models and the chosen strategy on each outer training set. Predict on held-out cadavers.
8. Summarize predictions within each repeat and average across repeats. Compute percentile confidence intervals by resampling whole cadavers 5,000 times with their held-out predictions, without refitting.

## Reference results

- `06_strategy_selection.csv` contains 2,375 rows with 25 selections. The highest mean Practical Score was 0.5801 for merge_PH_TR.
- `07_outer_predictions.csv` contains 1,995 rows across three model roles, five repeats and 133 samples.
- `08_outer_performance.csv` reports mean accuracies of 88.12% for fixed_binary, 53.83% for fixed_seven and 61.80% for selected_strategy. The last estimate evaluates the selection procedure. The chosen grouping can vary across training sets.

The audit, fold assignments and prediction files contain study identifiers. Review data-sharing permissions before publishing sample-level files.

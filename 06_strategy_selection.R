# Step 06. Rank strategies within each outer training set using inner accuracy.
select_strategies <- function(input_dir, output_dir) {
  read_input <- function(filename) {
    read.csv(file.path(input_dir, filename), stringsAsFactors = FALSE,
             fileEncoding = "UTF-8-BOM", check.names = FALSE)
  }
  tuning <- read_input("05_rf_inner_tuning.csv")
  prep <- read_input("04_rf_preprocessing.csv")
  schemes <- read_input("Strategies.csv")
  alpha <- 0.5
  beta <- 1
  rules <- c("sqrt_p", "pct10", "pct25", "pct50", "pct75", "all_p")
  key <- c("Repeat", "OuterTestFold", "Scheme")
  stopifnot(nrow(schemes) == 95L, !anyDuplicated(schemes$Scheme),
            nrow(tuning) == 14250L, !anyNA(tuning),
            !anyDuplicated(tuning[c(key, "MtryRule")]),
            setequal(tuning$MtryRule, rules), setequal(tuning$Scheme, schemes$Scheme),
            all(tuning$Repeat %in% 1:5), all(tuning$OuterTestFold %in% 1:5),
            all(tuning$NTrees == 1000), is.logical(tuning$Selected))
  n <- as.matrix(tuning[paste0("Nvalid_F", 1:4)])
  correct <- as.matrix(tuning[paste0("Ncorrect_F", 1:4)])
  stopifnot(all(n > 0), all(correct >= 0 & correct <= n),
            all(abs(rowMeans(correct / n) - tuning$MeanInnerAccuracy) < 1e-12))

  selected <- tuning[tuning$Selected, c(key, "MtryRule", "MeanInnerAccuracy")]
  stopifnot(nrow(selected) == 2375L, !anyDuplicated(selected[key]))
  grid_cols <- paste0("mtry_", rules)
  refit <- prep[prep$Stage == "outer_refit" & prep$InnerValidationFold == 0,
                c(key, "TrainCadavers", "TrainSamples", "RetainedASVs", grid_cols)]
  stopifnot(nrow(refit) == 2375L, !anyDuplicated(refit[key]))
  out <- merge(selected, refit, by = key)
  out <- merge(out, schemes[c("Scheme", "Number_of_Groups", "Group_Names")], by = "Scheme")
  stopifnot(nrow(out) == 2375L, !anyNA(out), all(table(out$Repeat, out$OuterTestFold) == 95L))
  grid <- as.matrix(out[grid_cols])
  out$RefitMtry <- grid[cbind(seq_len(nrow(out)), match(out$MtryRule, rules))]
  out[grid_cols] <- NULL

  # The seven-class baseline retains all eligible samples in each outer training set.
  fold_key <- c("Repeat", "OuterTestFold")
  baseline <- out[out$Scheme == "original_7_classes", c(fold_key, "TrainSamples")]
  names(baseline)[3] <- "EligibleTrainSamples"
  stopifnot(nrow(baseline) == 25L, !anyDuplicated(baseline[fold_key]))
  out <- merge(out, baseline, by = fold_key)
  stopifnot(all(out$EligibleTrainSamples == 7L * out$TrainCadavers),
            all(out$TrainSamples > 0 & out$TrainSamples <= out$EligibleTrainSamples),
            all(out$Number_of_Groups %in% 2:7), all(out$RefitMtry <= out$RetainedASVs))
  out$Coverage <- out$TrainSamples / out$EligibleTrainSamples
  out$Alpha <- alpha
  out$Beta <- beta
  out$PracticalScore <- out$MeanInnerAccuracy * (out$Number_of_Groups / 7)^alpha *
                        out$Coverage^beta

  # Preserve ties in ScoreRank and mark one reproducible choice for later refitting.
  # Rank to 12 decimal places to avoid ordering floating-point rounding differences.
  split_id <- interaction(out$Repeat, out$OuterTestFold, drop = TRUE)
  ranked <- lapply(split(out, split_id), function(fold) {
    score <- round(fold$PracticalScore, 12)
    fold$ScoreRank <- rank(-score, ties.method = "min")
    ordering <- order(-score, -round(fold$MeanInnerAccuracy, 12), fold$Scheme, method = "radix")
    fold <- fold[ordering, ]
    fold$SelectedStrategy <- seq_len(nrow(fold)) == 1L
    fold
  })
  result <- do.call(rbind, ranked)
  # Ensure numeric repeat/fold order while preserving the within-fold tie-break order.
  result <- result[order(result$Repeat, result$OuterTestFold, method = "radix"), ]
  result <- result[c(fold_key, "ScoreRank", "SelectedStrategy", "Scheme", "Group_Names",
                     "Number_of_Groups", "MtryRule", "RefitMtry", "RetainedASVs",
                     "TrainCadavers", "TrainSamples", "EligibleTrainSamples", "Coverage",
                     "MeanInnerAccuracy", "Alpha", "Beta", "PracticalScore")]
  stopifnot(nrow(result) == 2375L, sum(result$SelectedStrategy) == 25L,
            all(result$ScoreRank[result$SelectedStrategy] == 1L))
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  destination <- file.path(output_dir, "06_strategy_selection.csv")
  write.csv(result, destination, row.names = FALSE)
  message("Saved ", nrow(result), " strategy scores and 25 selections to ", destination)
  invisible(result)
}
args <- commandArgs(trailingOnly = TRUE)
input_dir <- if (length(args)) args[1] else getwd()
output_dir <- if (length(args) >= 2L) args[2] else input_dir
select_strategies(input_dir, output_dir)

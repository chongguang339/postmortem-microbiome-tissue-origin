# Repeated outer five-fold cross-validation grouped by cadaver.
args <- commandArgs(trailingOnly = TRUE)
input_dir <- if (length(args) >= 1L) args[1L] else getwd()
output_dir <- if (length(args) >= 2L) args[2L] else input_dir

meta <- read.csv(file.path(input_dir, "metadata.csv"), colClasses = "character",
                 fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
required <- c("SampleID", "CadaverID", "SampleType")
stopifnot(all(required %in% names(meta)), !anyNA(meta[required]),
          all(vapply(meta[required], function(x) all(nzchar(trimws(x))), logical(1))),
          !anyDuplicated(meta$SampleID))
meta <- meta[meta$SampleType != "X", required, drop = FALSE]
sites <- c("P1", "P2", "P3", "P4", "Q", "F1", "C2")
stopifnot(setequal(unique(meta$SampleType), sites))
# Sort before shuffling so the fold assignment is independent of CSV row order.
ids <- sort(unique(meta$CadaverID), method = "radix")
counts <- table(factor(meta$CadaverID, levels = ids),
                factor(meta$SampleType, levels = sites))
stopifnot(length(ids) == 19L, all(counts == 1L))

n_folds <- 5L
n_repeats <- 5L
set.seed(42L, kind = "Mersenne-Twister", normal.kind = "Inversion",
         sample.kind = "Rejection")
fold_labels <- rep(seq_len(n_folds), length.out = length(ids))
runs <- vector("list", n_repeats)
for (r in seq_len(n_repeats)) {
  fold <- sample(fold_labels, replace = FALSE)
  sample_fold <- fold[match(meta$CadaverID, ids)]
  held_out_count <- integer(nrow(meta))
  for (k in seq_len(n_folds)) {
    test <- sample_fold == k
    train_ids <- unique(meta$CadaverID[!test])
    test_ids <- unique(meta$CadaverID[test])
    stopifnot(length(intersect(train_ids, test_ids)) == 0L,
              length(test_ids) == sum(fold_labels == k),
              all(table(factor(meta$SampleType[test], levels = sites)) == length(test_ids)))
    held_out_count <- held_out_count + as.integer(test)
  }
  stopifnot(all(held_out_count == 1L))
  runs[[r]] <- data.frame(Repeat = r, OuterTestFold = fold, CadaverID = ids)
}
assignments <- do.call(rbind, runs)
assignments <- assignments[order(assignments$Repeat, assignments$OuterTestFold,
                                 assignments$CadaverID, method = "radix"), ]
stopifnot(nrow(assignments) == length(ids) * n_repeats,
          !anyDuplicated(assignments[c("Repeat", "CadaverID")]))
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
destination <- file.path(output_dir, "02_outer_folds.csv")
write.csv(assignments, destination, row.names = FALSE)
message("Verified 25 outer splits and one test assignment per cadaver in each repeat.")

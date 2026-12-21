# Nested four-fold allocation by cadaver, conditional on each saved outer split.
args <- commandArgs(trailingOnly = TRUE)
input_dir <- if (length(args) >= 1L) args[1L] else getwd()
output_dir <- if (length(args) >= 2L) args[2L] else input_dir

outer <- read.csv(file.path(input_dir, "02_outer_folds.csv"),
                  colClasses = "character", fileEncoding = "UTF-8-BOM")
fields <- c("Repeat", "OuterTestFold", "CadaverID")
stopifnot(all(fields %in% names(outer)), !anyNA(outer[fields]),
          all(nzchar(trimws(outer$CadaverID))),
          setequal(outer$Repeat, as.character(1:5)),
          all(outer$OuterTestFold %in% as.character(1:5)),
          !anyDuplicated(outer[c("Repeat", "CadaverID")]))
ids <- sort(unique(outer$CadaverID), method = "radix")
stopifnot(length(ids) == 19L)

n_inner <- 4L
set.seed(43L, kind = "Mersenne-Twister", normal.kind = "Inversion",
         sample.kind = "Rejection")
parts <- list()
for (r in 1:5) {
  assignment <- outer[outer$Repeat == r, ]
  outer_sizes <- table(factor(assignment$OuterTestFold, levels = 1:5))
  stopifnot(setequal(assignment$CadaverID, ids),
            identical(sort(as.integer(outer_sizes)), c(3L, 4L, 4L, 4L, 4L)))
  for (k in 1:5) {
    held_out <- assignment$CadaverID[assignment$OuterTestFold == k]
    eligible <- ids[!ids %in% held_out]
    labels <- rep(seq_len(n_inner), length.out = length(eligible))
    inner_fold <- sample(labels, replace = FALSE)
    for (j in seq_len(n_inner)) {
      validation <- eligible[inner_fold == j]
      training <- eligible[inner_fold != j]
      stopifnot(length(intersect(training, validation)) == 0L,
                length(intersect(c(training, validation), held_out)) == 0L,
                setequal(c(training, validation, held_out), ids),
                length(validation) == sum(labels == j))
    }
    parts[[length(parts) + 1L]] <- data.frame(
      Repeat = r, OuterTestFold = k, InnerValidationFold = inner_fold,
      CadaverID = eligible)
  }
}
result <- do.call(rbind, parts)
key <- c("Repeat", "OuterTestFold", "CadaverID")
stopifnot(!anyDuplicated(result[key]), nrow(result) == 380L)
result <- result[order(result$Repeat, result$OuterTestFold, result$InnerValidationFold,
                       result$CadaverID, method = "radix"), ]
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
write.csv(result, file.path(output_dir, "03_inner_folds.csv"), row.names = FALSE)
message("Verified four inner folds in each of the 25 outer training sets.")

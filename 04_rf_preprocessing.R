# Step 04: training-fold ASV filters and the candidate mtry grid (base R).
read_rf_inputs <- function(input_dir) {
  read_csv <- function(name) read.csv(file.path(input_dir, name), check.names = FALSE,
    stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
  meta <- read_csv("metadata.csv")
  meta <- meta[meta$SampleType != "X", c("SampleID", "CadaverID", "SampleType")]
  site <- c(P1="EAC", P2="NC", P3="OC", P4="AN", Q="TR", F1="PH", C2="TC")
  meta$Site <- unname(site[meta$SampleType])
  asv <- read_csv("asv_table_noX.csv")
  stopifnot(names(asv)[1] == "ASV_ID", !anyDuplicated(asv$ASV_ID),
            !anyDuplicated(meta$SampleID), !anyNA(meta), nrow(meta) == 133L,
            all(table(meta$CadaverID, meta$Site) == 1L),
            !anyDuplicated(names(asv)), setequal(names(asv)[-1L], meta$SampleID))
  counts <- as.matrix(asv[, meta$SampleID, drop=FALSE])
  rownames(counts) <- asv$ASV_ID
  stopifnot(is.numeric(counts), all(is.finite(counts)), all(counts >= 0),
            all(counts == floor(counts)), all(colSums(counts) > 0))
  schemes <- read_csv("Strategies.csv")
  aliases <- list(organ=c("TC","PH","TR"), surfaces=c("EAC","NC","OC","AN"))
  aliases$surfaces_group <- aliases$surfaces
  maps <- lapply(schemes$Group_Names, function(description) {
    groups <- strsplit(description, ";", fixed=TRUE)[[1]]
    mapping <- setNames(rep(NA_character_, length(site)), unname(site))
    for (group in groups) {
      sites <- aliases[[group]]
      if (is.null(sites)) sites <- strsplit(group, "_", fixed=TRUE)[[1]]
      stopifnot(all(sites %in% names(mapping)), !anyDuplicated(sites),
                all(is.na(mapping[sites])))
      mapping[sites] <- group
    }
    mapping
  })
  names(maps) <- schemes$Scheme
  stopifnot(length(maps) == 95L, !anyDuplicated(names(maps)))
  for (i in seq_along(maps)) {
    labels <- maps[[i]][meta$Site]
    stopifnot(sum(!is.na(labels)) == schemes$Number_of_Samples[i],
              length(unique(na.omit(labels))) == schemes$Number_of_Groups[i])
  }
  list(counts=counts, meta=meta, maps=maps, outer=read_csv("02_outer_folds.csv"),
       inner=read_csv("03_inner_folds.csv"))
}

# Index nonzero (ASV, count) pairs by sample once. This lossless representation
# only speeds up training-subset frequency tables. It performs no screening.
index_counts <- function(counts) {
  cells <- which(counts > 0, arr.ind=TRUE)
  p <- nrow(counts)
  keys <- (as.double(counts[cells]) - 1) * p + cells[, 1]
  dict <- unique(keys)
  per_sample <- split(match(keys, dict), factor(cells[, 2], levels=seq_len(ncol(counts))))
  names(per_sample) <- colnames(counts)
  list(entries=per_sample, asv=as.integer((dict - 1) %% p + 1), ids=rownames(counts))
}

# Same constant/near-zero-variance rule as caret::nearZeroVar(freqCut=19,
# uniqueCut=10). Equal frequencies count as two modes for the frequency ratio.
fit_asv_filter <- function(index, training_ids) {
  stopifnot(length(training_ids) > 1L, !anyDuplicated(training_ids),
            all(training_ids %in% names(index$entries)))
  n <- length(training_ids)
  p <- length(index$ids)
  entries <- unlist(index$entries[training_ids], use.names=FALSE)
  freq <- tabulate(entries, nbins=length(index$asv))
  observed_values <- which(freq > 0L)
  zero_freq <- n - tabulate(index$asv[entries], nbins=p)
  with_zeros <- which(zero_freq > 0L)
  feature <- c(index$asv[observed_values], with_zeros)
  frequency <- c(freq[observed_values], zero_freq[with_zeros])
  ord <- order(feature, -frequency, method="radix")
  n_values <- tabulate(feature, nbins=p)
  first <- cumsum(n_values) - n_values + 1L
  variable <- which(n_values > 1L)
  modes <- frequency[ord]
  nzv <- modes[first[variable]] > 19 * modes[first[variable]+1L] &
         100 * n_values[variable] <= 10 * n
  list(ids=index$ids[variable[!nzv]], all_zero=sum(zero_freq == n),
       other_constant=sum(n_values == 1L & zero_freq != n), near_zero=sum(nzv))
}

# Convert to sample-wise relative abundance using the entire input ASV table
# as the denominator, then take exactly the training-selected ASV columns.
rf_predictors <- function(counts, sample_ids, retained_ids) {
  stopifnot(all(sample_ids %in% colnames(counts)), all(retained_ids %in% rownames(counts)))
  depth <- colSums(counts[, sample_ids, drop=FALSE])
  stopifnot(all(depth > 0))
  t(sweep(counts[retained_ids, sample_ids, drop=FALSE], 2, depth, "/"))
}

# The six tuning choices are rules; p is recomputed in every training set.
rf_grid <- function(p) {
  stopifnot(p > 0L)
  v <- round(c(sqrt(p), .10*p, .25*p, .50*p, .75*p, p))
  setNames(as.integer(pmax(1, v)), c("sqrt_p","pct10","pct25","pct50","pct75","all_p"))
}

audit_rf_preprocessing <- function(input_dir, output_dir) {
  d <- read_rf_inputs(input_dir)
  meta <- d$meta
  index <- index_counts(d$counts)
  schemes <- names(d$maps)
  # Merging labels leaves the feature filter identical for a given training set
  # and list of retained sites. Compute it once per distinct retained-site set.
  site_keys <- vapply(d$maps, function(m) paste(sort(names(m)[!is.na(m)]),
                                               collapse=","), character(1))
  by_sites <- split(schemes, site_keys)
  ids <- unique(meta$CadaverID)
  stopifnot(nrow(d$outer) == 95L, nrow(d$inner) == 380L)
  out <- list()
  for (r in 1:5) {
    outer <- d$outer[d$outer$Repeat == r, ]
    stopifnot(!anyDuplicated(outer$CadaverID), setequal(outer$CadaverID, ids),
              setequal(outer$OuterTestFold, 1:5))
    for (k in 1:5) {
      test_ids <- outer$CadaverID[outer$OuterTestFold == k]
      pool <- setdiff(ids, test_ids)
      inner <- d$inner[d$inner$Repeat == r & d$inner$OuterTestFold == k, ]
      stopifnot(!anyDuplicated(inner$CadaverID), setequal(inner$CadaverID, pool),
                setequal(inner$InnerValidationFold, 1:4))
      for (j in 0:4) {
        # 0 marks the whole outer-training pool for refit after inner selection.
        train <- pool
        held_out <- test_ids
        if (j > 0L) {
          held_out <- inner$CadaverID[inner$InnerValidationFold == j]
          train <- setdiff(pool, held_out)
        }
        stopifnot(!length(intersect(train, test_ids)), !length(intersect(train, held_out)))
        for (key in names(by_sites)) {
          eligible <- meta$Site %in% strsplit(key, ",", fixed=TRUE)[[1]]
          samples <- meta$SampleID[eligible & meta$CadaverID %in% train]
          filter <- fit_asv_filter(index, samples)
          p <- length(filter$ids)
          stopifnot(p > 0L, sum(p, filter$all_zero, filter$other_constant,
                                 filter$near_zero) == nrow(d$counts))
          grid <- rf_grid(p)
          part <- data.frame(Repeat=r, OuterTestFold=k, InnerValidationFold=j,
            Stage=if (j == 0L) "outer_refit" else "inner_training",
            Scheme=by_sites[[key]], RetainedSites=key, TrainCadavers=length(train),
            TrainSamples=length(samples), HeldOutSamples=sum(eligible & meta$CadaverID %in% held_out),
            AllZeroASVs=filter$all_zero, OtherConstantASVs=filter$other_constant,
            NearZeroVarianceASVs=filter$near_zero, RetainedASVs=p,
            stringsAsFactors=FALSE)
          for (rule in names(grid)) part[[paste0("mtry_", rule)]] <- grid[[rule]]
          out[[length(out)+1L]] <- part
        }
      }
    }
    message("Finished repeat ", r)
  }
  result <- do.call(rbind, out)
  stopifnot(nrow(result) == 11875L,
            !anyDuplicated(result[c("Repeat","OuterTestFold","InnerValidationFold","Scheme")]))
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive=TRUE)
  write.csv(result, file.path(output_dir, "04_rf_preprocessing.csv"), row.names=FALSE)
  invisible(result)
}
if (!isTRUE(getOption("ijlm.rf.functions_only"))) {
  args <- commandArgs(trailingOnly=TRUE)
  input_dir <- if (length(args)) args[1] else getwd()
  output_dir <- if (length(args) >= 2L) args[2] else input_dir
  audit_rf_preprocessing(input_dir, output_dir)
}

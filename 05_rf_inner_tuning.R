# Step 05. Inner four-fold random forest tuning with cadaver-level folds.
default_directory <- getwd()
default_workers <- 2L

# A change to the fitting or scoring functions changes the checkpoint signature.
fit_scheme <- function(job) {
  n_rules <- length(job$folds[[1]]$grid)
  rule_names <- names(job$folds[[1]]$grid)
  correct <- matrix(0L, n_rules, 4L)
  mtry <- matrix(0L, n_rules, 4L)
  nval <- integer(4L)
  for (j in 1:4) {
    f <- job$folds[[j]]
    nval[j] <- length(f$truth)
    mtry[, j] <- f$grid
    # In case two rules round to the same integer, reuse the same fitted model.
    for (h in match(unique(f$grid), f$grid)) {
      seed <- 420000L + (((job$r-1L)*5L + job$k-1L)*95L + job$s-1L)*24L +
              (j-1L)*6L + h
      set.seed(seed, kind="Mersenne-Twister", normal.kind="Inversion", sample.kind="Rejection")
      model <- randomForest::randomForest(x=f$x, y=f$y, ntree=1000L,
                                         mtry=f$grid[h], importance=TRUE)
      predicted <- stats::predict(model, newdata=f$v, type="response")
      stopifnot(length(predicted) == nval[j], !anyNA(predicted))
      correct[f$grid == f$grid[h], j] <- sum(as.character(predicted) == f$truth)
    }
  }
  summarize_tuning(job, rule_names, correct, mtry, nval,
                   as.character(utils::packageVersion("randomForest")))
}

summarize_tuning <- function(job, rule_names, correct, mtry, nval, package_version) {
  n_rules <- length(rule_names)
  scores <- sweep(correct, 2, nval, "/")
  means <- rowMeans(scores)
  # Equal weighting of folds. Resolve mathematical ties by the smallest mean
  # actual mtry across the four folds, then by the listed rule order.
  tied <- which(abs(means - max(means)) < 1e-12)
  best <- tied[which.min(rowMeans(mtry)[tied])]
  result <- data.frame(Repeat=job$r, OuterTestFold=job$k, Scheme=job$name,
                       MtryRule=rule_names, MeanInnerAccuracy=means,
                       Selected=seq_len(n_rules) == best, stringsAsFactors=FALSE)
  for (j in 1:4) {
    result[[paste0("Mtry_F", j)]] <- mtry[,j]
    result[[paste0("Nvalid_F", j)]] <- nval[j]
    result[[paste0("Ncorrect_F", j)]] <- correct[,j]
    result[[paste0("Accuracy_F", j)]] <- scores[,j]
  }
  result$NTrees <- 1000L
  result$RandomForestVersion <- package_version
  result$RVersion <- as.character(getRversion())
  result
}

# Prepare once per retained-site set, per outer fold. Only inner-training IDs
# go to the filter. predict() receives only the corresponding inner-validation rows.
prepare_folds <- function(d, idx, r, k, scheme, helper) {
  meta <- d$meta
  outer <- d$outer[d$outer$Repeat == r, ]
  test <- outer$CadaverID[outer$OuterTestFold == k]
  inner <- d$inner[d$inner$Repeat == r & d$inner$OuterTestFold == k, ]
  stopifnot(setequal(outer$CadaverID, unique(meta$CadaverID)), !anyDuplicated(outer$CadaverID),
            length(test) %in% c(3,4), !anyDuplicated(inner$CadaverID),
            setequal(inner$CadaverID, setdiff(outer$CadaverID, test)),
            setequal(inner$InnerValidationFold, 1:4))
  eligible <- !is.na(d$maps[[scheme]][meta$Site])
  lapply(1:4, function(j) {
    train <- inner$CadaverID[inner$InnerValidationFold != j]
    valid <- inner$CadaverID[inner$InnerValidationFold == j]
    stopifnot(!length(intersect(train,valid)), !length(intersect(c(train,valid),test)))
    a <- meta[eligible & meta$CadaverID %in% train, ]
    b <- meta[eligible & meta$CadaverID %in% valid, ]
    ids <- helper$fit_asv_filter(idx, a$SampleID)$ids
    grid <- helper$rf_grid(length(ids))
    list(x=helper$rf_predictors(d$counts,a$SampleID,ids),
         v=helper$rf_predictors(d$counts,b$SampleID,ids), grid=grid,
         train_site=a$Site, valid_site=b$Site)
  })
}

make_job <- function(d, cached, prep, r, k, s) {
  name <- names(d$maps)[s]
  map <- d$maps[[name]]
  expected <- prep[prep$Scheme == name, ]
  folds <- lapply(1:4, function(j) {
    f <- cached[[j]]
    row <- expected[expected$InnerValidationFold == j, ]
    cols <- paste0("mtry_", names(f$grid))
    stopifnot(nrow(row) == 1L, ncol(f$x) == row$RetainedASVs,
              nrow(f$x) == row$TrainSamples, nrow(f$v) == row$HeldOutSamples,
              all(f$grid == unlist(row[cols], use.names=FALSE)),
              identical(colnames(f$x), colnames(f$v)))
    y <- unname(map[f$train_site])
    truth <- unname(map[f$valid_site])
    stopifnot(!anyNA(y), !anyNA(truth), setequal(y, truth))
    list(x=f$x, v=f$v, grid=f$grid, y=factor(y, levels=sort(unique(y), method="radix")),
         truth=truth)
  })
  list(r=r, k=k, s=s, name=name, folds=folds)
}

main <- function(input_dir, output_dir, workers) {
  if (!requireNamespace("randomForest", quietly=TRUE))
    stop("Install the R package first: install.packages('randomForest')", call.=FALSE)
  stopifnot(length(workers) == 1L, is.finite(workers), workers >= 1L)
  files <- c("metadata.csv", "asv_table_noX.csv", "Strategies.csv", "02_outer_folds.csv",
             "03_inner_folds.csv", "04_rf_preprocessing.csv", "04_rf_preprocessing.R")
  paths <- file.path(input_dir, files)
  if (any(!file.exists(paths))) stop("Missing files: ", paste(files[!file.exists(paths)], collapse=", "))
  helper <- new.env(parent=environment())
  previous <- options(ijlm.rf.functions_only=TRUE)
  tryCatch(sys.source(paths[7], envir=helper), finally=options(previous))
  d <- helper$read_rf_inputs(input_dir)
  idx <- helper$index_counts(d$counts)
  prep <- read.csv(paths[6], stringsAsFactors=FALSE)
  prep <- prep[prep$Stage == "inner_training", ]
  stopifnot(nrow(prep) == 9500L, !anyDuplicated(prep[c("Repeat","OuterTestFold","InnerValidationFold","Scheme")]))
  keys <- vapply(d$maps, function(m) paste(sort(names(m)[!is.na(m)],method="radix"),
                                           collapse=","), character(1))

  # Fingerprinting inputs, software and analysis code prevents stale checkpoints.
  sig_file <- tempfile()
  on.exit(unlink(sig_file), add=TRUE)
  saveRDS(list(inputs=unname(tools::md5sum(paths)), R=R.version.string,
               RF=as.character(utils::packageVersion("randomForest")),
               analysis=lapply(list(main,prepare_folds,make_job,fit_scheme,summarize_tuning), function(f) deparse(body(f)))),
          sig_file, compress=FALSE, version=2)
  fingerprint <- unname(tools::md5sum(sig_file))
  cache_dir <- file.path(output_dir, "05_rf_checkpoints", fingerprint)
  dir.create(cache_dir, recursive=TRUE, showWarnings=FALSE)
  if (!dir.exists(cache_dir)) stop("Cannot create checkpoint directory.")
  cl <- NULL
  if (workers > 1L) {
    cl <- parallel::makeCluster(workers)
    on.exit(parallel::stopCluster(cl), add=TRUE)
    parallel::clusterExport(cl,"summarize_tuning",envir=environment(fit_scheme))
    parallel::clusterCall(cl, function(paths) {
      .libPaths(paths)
      as.character(utils::packageVersion("randomForest"))
    }, .libPaths())
  }

  results <- list()
  for (r in 1:5) for (k in 1:5) {
    prefix <- sprintf("r%d_f%d_", r, k)
    history <- sort(list.files(cache_dir, pattern=paste0("^",prefix,"[0-9]{3}[.]rds$"),
                               full.names=TRUE),method="radix")
    done <- if (length(history)) readRDS(tail(history,1)) else list()
    n <- length(done)
    stopifnot(n <= length(keys))
    if (n) stopifnot(identical(names(done), names(keys)[seq_len(n)]))
    cache <- new.env(parent=emptyenv())
    expected <- prep[prep$Repeat == r & prep$OuterTestFold == k, ]
    while (n < length(keys)) {
      batch <- seq.int(n+1L, min(n + workers, length(keys)))
      jobs <- lapply(batch, function(s) {
        key <- unname(keys[s])
        if (!exists(key, envir=cache, inherits=FALSE))
          cache[[key]] <- prepare_folds(d,idx,r,k,names(keys)[s],helper)
        make_job(d,cache[[key]],expected,r,k,s)
      })
      parts <- if (is.null(cl)) lapply(jobs,fit_scheme) else parallel::parLapply(cl,jobs,fit_scheme)
      names(parts) <- names(keys)[batch]
      done <- c(done,parts)
      n <- length(done)
      # Publish the new checkpoint before retiring the previous one.
      temp <- tempfile(tmpdir=cache_dir)
      saveRDS(done,temp)
      path <- file.path(cache_dir,sprintf("%s%03d.rds",prefix,n))
      if (!file.rename(temp,path)) stop("Checkpoint write failed: ",path)
      unlink(history)
      history <- path
      message(sprintf("Repeat %d/5, outer fold %d/5: %d/95 strategies saved",r,k,n))
    }
    results[[length(results)+1L]] <- do.call(rbind,done)
  }
  result <- do.call(rbind,results)
  stopifnot(nrow(result)==14250L,!anyNA(result),
            !anyDuplicated(result[c("Repeat","OuterTestFold","Scheme","MtryRule")]),
            all(result$MeanInnerAccuracy >= 0 & result$MeanInnerAccuracy <= 1),
            all(tapply(result$Selected, list(result$Repeat,result$OuterTestFold,result$Scheme),sum)==1L))
  out <- file.path(output_dir,"05_rf_inner_tuning.csv")
  tmp <- tempfile(tmpdir=output_dir)
  write.csv(result,tmp,row.names=FALSE)
  if (!file.rename(tmp,out)) stop("Cannot publish result table (close the existing CSV if open): ",out)
  message("Completed. Result table: ",out)
  invisible(out)
}

args <- commandArgs(trailingOnly=TRUE)
input_dir <- if (length(args)) args[1] else default_directory
output_dir <- if (length(args) >= 2L) args[2] else input_dir
workers <- if (length(args) >= 3L) as.integer(args[3]) else default_workers
main(input_dir, output_dir, workers)

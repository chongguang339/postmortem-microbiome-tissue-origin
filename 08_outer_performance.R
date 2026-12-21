# Step 08: performance of the step-07 held-out predictions (base R only).
ratio <- function(x, y) {
  z <- x / y
  z[y == 0] <- NA_real_
  z
}

# The first row of weights includes each cadaver once (observed point estimate).
# Remaining rows contain bootstrap multiplicities; repeated selections are retained.
make_weights <- function(ids, B, seed) {
  set.seed(seed, kind="Mersenne-Twister", normal.kind="Inversion", sample.kind="Rejection")
  n <- length(ids)
  draws <- replicate(B, tabulate(sample.int(n, n, replace=TRUE), nbins=n))
  weights <- rbind(rep(1L,n), t(draws))
  colnames(weights) <- ids
  weights
}

# Concordant positive-negative pairs by cadaver pair, with half credit for tied votes.
# Multiplying by the two cadaver multiplicities reproduces an AUC on the resampled rows.
weighted_auc <- function(truth, score, id, weights) {
  n <- ncol(weights)
  pos <- which(truth)
  neg <- which(!truth)
  stopifnot(length(pos)>0L, length(neg)>0L, all(is.finite(score)))
  differences <- outer(score[pos],score[neg],"-")
  cadaver_pairs <- outer(id[pos],id[neg],function(a,b) a + (b-1L)*n)
  concordant <- tabulate(cadaver_pairs[differences > 0],nbins=n*n) +
                0.5 * tabulate(cadaver_pairs[differences == 0],nbins=n*n)
  pair_mass <- rowSums((weights %*% matrix(concordant,n,n)) * weights)
  npos <- drop(weights %*% tabulate(id[pos],n))
  nneg <- drop(weights %*% tabulate(id[neg],n))
  ratio(pair_mass, npos*nneg)
}

measure_repeat <- function(x, role, ids, weights) {
  id <- match(as.character(x$CadaverID), ids)
  stopifnot(!anyNA(id), !anyNA(x$Eligible))
  count <- function(mask) drop(weights %*% tabulate(id[which(mask)], length(ids)))
  total <- count(rep(TRUE,nrow(x)))
  eligible <- x$Eligible
  correct <- count(eligible & x$Correct)
  N <- count(eligible)
  accuracy <- ratio(correct,N)
  metrics <- list("Overall|Accuracy"=accuracy)
  if (role == "selected_strategy") {
    metrics[["Overall|Coverage"]] <- ratio(N,total)
    return(do.call(cbind,metrics))
  }

  classes <- if (role=="fixed_binary") c("organ","surfaces") else
    c("TC","PH","EAC","NC","OC","AN","TR")
  stopifnot(all(eligible), setequal(x$ActualClass, classes),
            all(x$PredictedClass %in% classes))
  expected_matches <- numeric(nrow(weights))
  for (cl in classes) {
    actual <- x$ActualClass == cl
    predicted <- x$PredictedClass == cl
    tp <- count(actual & predicted)
    positives <- count(actual)
    called <- count(predicted)
    sensitivity <- ratio(tp, positives)
    specificity <- ratio(N - positives - called + tp, N - positives)
    precision <- ratio(tp,called)
    f1 <- ratio(2*tp, positives + called)
    values <- list(Sensitivity=sensitivity, Specificity=specificity,
                   Precision=precision, F1=f1, BalancedAccuracy=(sensitivity+specificity)/2)
    expected_matches <- expected_matches + positives*called
    if (role == "fixed_seven" || cl=="organ") {
      score <- x[[paste0("Vote_",cl)]]
      stopifnot(length(score)==nrow(x), all(score>=0 & score<=1))
      auc <- weighted_auc(actual, score, id, weights)
      if (role == "fixed_binary") metrics[["Overall|AUC_organ_positive"]] <- auc
      else values$AUC_OneVsRest <- auc
    }
    names(values) <- paste(cl,names(values),sep="|")
    metrics <- c(metrics,values)
  }
  chance <- ratio(expected_matches,N*N)
  metrics[["Overall|Kappa"]] <- ratio(accuracy-chance,1-chance)
  do.call(cbind,metrics)
}

summarize_role <- function(data,role,ids,weights) {
  reps <- lapply(1:5,function(r) {
    x <- data[data$ModelRole==role & data$Repeat==r,]
    measure_repeat(x,role,ids,weights)
  })
  stopifnot(all(vapply(reps,function(z) identical(colnames(z),colnames(reps[[1]])),logical(1))))
  # Undefined statistics stay undefined in that draw if any repeat is undefined.
  averaged <- Reduce("+",reps)/length(reps)
  output <- lapply(seq_len(ncol(averaged)),function(j) {
    parts <- strsplit(colnames(averaged)[j],"|",fixed=TRUE)[[1]]
    values <- averaged[-1,j]
    valid <- is.finite(values)
    ci <- if (any(valid)) quantile(values[valid],c(.025,.975),type=7,names=FALSE) else c(NA,NA)
    row <- data.frame(ModelRole=role,Class=parts[1],Metric=parts[2],
                      Estimate=averaged[1,j],CI95_Lower=ci[1],CI95_Upper=ci[2],
                      BootstrapValid=sum(valid),BootstrapTotal=length(values))
    for (r in 1:5) row[[paste0("Repeat_",r)]] <- reps[[r]][1,j]
    row
  })
  do.call(rbind,output)
}

main <- function(input_dir,output_dir) {
  data <- read.csv(file.path(input_dir,"07_outer_predictions.csv"),stringsAsFactors=FALSE,
                   check.names=FALSE, na.strings=c("","NA"), fileEncoding="UTF-8-BOM")
  roles <- c("fixed_binary","fixed_seven","selected_strategy")
  stopifnot(setequal(data$ModelRole,roles),setequal(data$Repeat,1:5),
            nrow(data)==1995L,!anyDuplicated(data[c("Repeat","ModelRole","SampleID")]),
            is.logical(data$Correct),is.logical(data$Eligible),!anyNA(data$Eligible),
            !anyNA(data[c("SampleID","CadaverID","OriginalSite","Repeat","OuterTestFold")]))
  id_info <- unique(data[c("SampleID","CadaverID","OriginalSite")])
  ids <- sort(unique(as.character(id_info$CadaverID)),method="radix")
  stopifnot(nrow(id_info)==133L,!anyDuplicated(id_info$SampleID),length(ids)==19L,
            all(table(id_info$CadaverID,id_info$OriginalSite)==1L),
            all(table(data$ModelRole,data$Repeat)==133L))
  fold <- unique(data[c("Repeat","CadaverID","OuterTestFold")])
  stopifnot(nrow(fold)==95L, !anyDuplicated(fold[c("Repeat","CadaverID")]),
            all(fold$OuterTestFold %in% 1:5),all(table(fold$Repeat,fold$OuterTestFold) %in% 3:4))
  tested <- data[data$Eligible,]
  stopifnot(!anyNA(tested[c("Correct","ActualClass","PredictedClass")]),
            all(tested$Correct==(tested$ActualClass==tested$PredictedClass)),
            all(is.na(data$Correct[!data$Eligible])))
  weights <- make_weights(ids, B=5000L, seed=20261209L)
  result <- do.call(rbind,lapply(roles,function(role) summarize_role(data,role,ids,weights)))
  if (!dir.exists(output_dir)) dir.create(output_dir,recursive=TRUE)
  path <- file.path(output_dir,"08_outer_performance.csv")
  write.csv(result,path,row.names=FALSE,na="")
  message("Saved ",nrow(result)," metric rows to ",path)
  invisible(result)
}

args <- commandArgs(trailingOnly=TRUE)
input_dir <- if (length(args)) args[1] else getwd()
output_dir <- if (length(args)>=2L) args[2] else input_dir
main(input_dir,output_dir)

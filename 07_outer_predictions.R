# Step 07: held-out cadaver predictions using the locked step-06 selections.
read_csv <- function(path) {
  read.csv(path, check.names=FALSE, stringsAsFactors=FALSE, fileEncoding="UTF-8-BOM")
}

site_mapping <- function(group_names, sites) {
  labels <- strsplit(group_names, ";", fixed=TRUE)[[1]]
  stopifnot(!anyDuplicated(labels))
  aliases <- list(organ=c("TC","PH","TR"), surfaces=c("EAC","NC","OC","AN"))
  aliases$surfaces_group <- aliases$surfaces
  map <- setNames(rep(NA_character_, length(sites)), sites)
  for (label in labels) {
    members <- aliases[[label]]
    if (is.null(members)) members <- strsplit(label, "_", fixed=TRUE)[[1]]
    stopifnot(all(members %in% sites), !anyDuplicated(members), all(is.na(map[members])))
    map[members] <- label
  }
  map
}

fit_and_predict <- function(x, y, new_x, mtry, seed) {
  set.seed(seed, kind="Mersenne-Twister", normal.kind="Inversion", sample.kind="Rejection")
  model <- randomForest::randomForest(x=x, y=y, ntree=1000L, mtry=mtry, importance=TRUE)
  predicted <- as.character(stats::predict(model, newdata=new_x, type="response"))
  votes <- as.matrix(stats::predict(model, newdata=new_x, type="prob"))
  stopifnot(identical(rownames(votes), rownames(new_x)), setequal(colnames(votes), levels(y)),
            all(predicted %in% levels(y)), all(is.finite(votes)), all(votes >= 0),
            all(abs(rowSums(votes)-1) < 1e-10))
  list(predicted=predicted, votes=votes)
}

outer_predictions <- function(input_dir, output_dir) {
  files <- c("metadata.csv","asv_table_noX.csv","02_outer_folds.csv",
             "04_rf_preprocessing.R","06_strategy_selection.csv")
  paths <- file.path(input_dir, files)
  if (any(!file.exists(paths))) stop("Missing inputs: ", paste(files[!file.exists(paths)], collapse=", "))
  helper <- new.env(parent=environment())
  previous <- options(ijlm.rf.functions_only=TRUE)
  tryCatch(sys.source(paths[4], envir=helper), finally=options(previous))
  meta <- read_csv(paths[1])
  meta <- meta[meta$SampleType != "X", c("SampleID","CadaverID","SampleType")]
  code <- c(P1="EAC", P2="NC", P3="OC", P4="AN", Q="TR", F1="PH", C2="TC")
  sites <- unname(code)
  meta$Site <- unname(code[meta$SampleType])
  ids <- unique(meta$CadaverID)
  stopifnot(!anyNA(meta), !anyDuplicated(meta$SampleID), length(ids)==19L,
            all(table(meta$CadaverID, factor(meta$Site, levels=sites))==1L))
  asv <- read_csv(paths[2])
  stopifnot(names(asv)[1]=="ASV_ID", !anyNA(asv[[1]]), !anyDuplicated(asv[[1]]),
            !anyDuplicated(names(asv)), setequal(names(asv)[-1L], meta$SampleID))
  counts <- as.matrix(asv[,meta$SampleID,drop=FALSE])
  rownames(counts) <- asv[[1]]
  stopifnot(is.numeric(counts), all(is.finite(counts)), all(counts >= 0),
            all(counts == floor(counts)), all(colSums(counts)>0))
  index <- helper$index_counts(counts)
  outer <- read_csv(paths[3])
  ranked <- read_csv(paths[5])
  schemes <- sort(unique(ranked$Scheme), method="radix")
  fixed <- c(fixed_binary="organ_vs_surfaces", fixed_seven="original_7_classes")
  stopifnot(length(schemes)==95L, all(fixed %in% schemes),
            !anyNA(ranked), is.logical(ranked$SelectedStrategy),
            nrow(ranked)==2375L, !anyDuplicated(ranked[c("Repeat","OuterTestFold","Scheme")]),
            sum(ranked$SelectedStrategy)==25L, nrow(outer)==95L, !anyNA(outer),
            !anyDuplicated(outer[c("Repeat","CadaverID")]))
  chosen <- ranked[ranked$SelectedStrategy | ranked$Scheme %in% fixed, ]
  vote_labels <- sort(unique(unlist(strsplit(chosen$Group_Names, ";", fixed=TRUE))),method="radix")
  blocks <- list()
  for (r in 1:5) {
    assignment <- outer[outer$Repeat==r, ]
    stopifnot(setequal(assignment$CadaverID, ids), setequal(assignment$OuterTestFold,1:5))
    for (k in 1:5) {
      test_ids <- assignment$CadaverID[assignment$OuterTestFold==k]
      train_ids <- assignment$CadaverID[assignment$OuterTestFold!=k]
      stopifnot(length(test_ids) %in% c(3,4), !length(intersect(test_ids,train_ids)))
      train <- meta[meta$CadaverID %in% train_ids, ]
      test <- meta[meta$CadaverID %in% test_ids, ]
      rows <- chosen[chosen$Repeat==r & chosen$OuterTestFold==k, ]
      winner <- rows[rows$SelectedStrategy, ]
      stopifnot(nrow(winner)==1L, winner$ScoreRank==1L)
      tasks <- c(selected_strategy=winner$Scheme, fixed)
      for (scheme in unique(unname(tasks))) {
        row <- rows[rows$Scheme==scheme, ]
        stopifnot(nrow(row)==1L)
        map <- site_mapping(row$Group_Names, sites)
        if (scheme=="original_7_classes") stopifnot(identical(unname(map),sites))
        if (scheme=="organ_vs_surfaces") {
          stopifnot(all(map[c("TC","PH","TR")]=="organ"),
                    all(map[c("EAC","NC","OC","AN")]=="surfaces"))
        }
        train_label <- unname(map[train$Site])
        included <- !is.na(train_label)
        y <- factor(train_label[included],levels=sort(unique(train_label[included]),method="radix"))
        a <- train$SampleID[included]
        truth <- unname(map[test$Site])
        eligible <- !is.na(truth)
        features <- helper$fit_asv_filter(index,a)$ids
        grid <- helper$rf_grid(length(features))
        stopifnot(nrow(train)==row$EligibleTrainSamples, length(a)==row$TrainSamples,
                  length(train_ids)==row$TrainCadavers, length(features)==row$RetainedASVs,
                  nlevels(y)==row$Number_of_Groups, row$MtryRule %in% names(grid),
                  grid[[row$MtryRule]]==row$RefitMtry, setequal(truth[eligible],levels(y)))
        x <- helper$rf_predictors(counts,a,features)
        new_x <- helper$rf_predictors(counts,test$SampleID[eligible],features)
        seed <- 710000L + ((r-1L)*5L+k-1L)*100L + match(scheme,schemes)
        pred <- fit_and_predict(x,y,new_x,row$RefitMtry,seed)
        b <- data.frame(Repeat=r,OuterTestFold=k,Scheme=scheme,Group_Names=row$Group_Names,
                        Number_of_Groups=row$Number_of_Groups,SampleID=test$SampleID,
                        CadaverID=test$CadaverID,OriginalSite=test$Site,Eligible=eligible,
                        ActualClass=truth,PredictedClass=NA_character_,MtryRule=row$MtryRule,
                        RefitMtry=row$RefitMtry,RetainedASVs=length(features),Seed=seed,
                        stringsAsFactors=FALSE)
        b$PredictedClass[eligible] <- pred$predicted
        b$Correct <- b$PredictedClass==b$ActualClass
        for (label in vote_labels) {
          column <- paste0("Vote_",label)
          b[[column]] <- NA_real_
          if (label %in% levels(y)) b[[column]][eligible] <- pred$votes[,label]
        }
        # One fit serves both roles if a baseline wins the strategy search.
        for (role in names(tasks)[tasks==scheme]) {
          blocks[[length(blocks)+1L]] <- data.frame(ModelRole=role,b,stringsAsFactors=FALSE)
        }
      }
      message(sprintf("Completed repeat %d/5, outer fold %d/5",r,k))
    }
  }
  result <- do.call(rbind,blocks)
  stopifnot(nrow(result)==1995L, !anyDuplicated(result[c("Repeat","ModelRole","SampleID")]),
            all(table(result$Repeat,result$ModelRole)==133L),
            all(!is.na(result$Correct)==result$Eligible))
  if (!dir.exists(output_dir)) dir.create(output_dir,recursive=TRUE)
  destination <- file.path(output_dir,"07_outer_predictions.csv")
  write.csv(result,destination,row.names=FALSE,na="")
  message("Saved 1,995 sample-level records to ", destination)
  invisible(result)
}
if (!requireNamespace("randomForest",quietly=TRUE))
  stop("Please install randomForest in R before running step 07.", call.=FALSE)
args <- commandArgs(trailingOnly=TRUE)
input_dir <- if (length(args)) args[1] else getwd()
output_dir <- if (length(args)>=2L) args[2] else input_dir
outer_predictions(input_dir, output_dir)

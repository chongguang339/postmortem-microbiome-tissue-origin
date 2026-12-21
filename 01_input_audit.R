# Step 01. Audit the three inputs to the human non-blood classification analysis.
args <- commandArgs(trailingOnly = TRUE)
input_dir <- if (length(args) >= 1L) args[1L] else getwd()
output_dir <- if (length(args) >= 2L) args[2L] else input_dir
read_input <- function(name) {
  read.csv(file.path(input_dir, name), check.names = FALSE,
           stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
}
check <- function(condition, message) {
  if (!isTRUE(condition)) stop(message, call. = FALSE)
}
site <- c(P1 = "EAC", P2 = "NC", P3 = "OC", P4 = "AN",
          Q = "TR", F1 = "PH", C2 = "TC")
site_names <- unname(site)
metadata <- read_input("metadata.csv")
asv <- read_input("asv_table_noX.csv")
strategies <- read_input("Strategies.csv")
check(all(c("SampleID", "SampleType", "CadaverID") %in% names(metadata)),
      "Missing metadata fields.")
check(all(complete.cases(metadata[c("SampleID", "SampleType", "CadaverID")])) &&
      all(nzchar(as.character(metadata$CadaverID))) && !anyDuplicated(metadata$SampleID),
      "Missing identifiers or duplicate sample IDs in metadata.")
check(all(metadata$SampleType %in% c(names(site), "X")), "Unknown specimen code.")
blood <- metadata$SampleType == "X"
keep <- metadata[!blood, , drop = FALSE]
by_site <- table(keep$CadaverID, factor(keep$SampleType, levels = names(site)))
check(nrow(by_site) == 19L && all(by_site == 1L),
      "Expected one sample of each non-blood type per cadaver in this cohort.")
check(names(asv)[1L] == "ASV_ID" && !anyNA(asv[[1L]]) &&
      all(nzchar(asv[[1L]])) && !anyDuplicated(asv[[1L]]), "Invalid ASV IDs.")
sample_ids <- names(asv)[-1L]
check(!anyDuplicated(sample_ids) && setequal(keep$SampleID, sample_ids),
      "ASV sample IDs differ from the non-blood metadata.")
counts <- as.matrix(asv[, keep$SampleID, drop = FALSE])
check(is.numeric(counts) && all(is.finite(counts)) && all(counts >= 0) &&
      all(counts == floor(counts)), "ASV counts must be nonnegative integers.")
depth <- colSums(counts)
check(all(depth > 0), "At least one sample has zero total counts.")
zero <- rowSums(counts) == 0

# Compact single-table layout: an overall summary, then individual and strategy rows.
audit_row <- function(section, item, value, detail = "") {
  data.frame(Section = section, Item = as.character(item),
             Value = as.character(value), Detail = detail, stringsAsFactors = FALSE)
}
stats <- c(metadata_samples = nrow(metadata), blood_samples_excluded = sum(blood),
           eligible_samples = nrow(keep), cadavers = nrow(by_site),
           asvs_in_input = nrow(counts), asvs_all_zero = sum(zero),
           asvs_observed = sum(!zero), minimum_sample_depth = min(depth),
           maximum_sample_depth = max(depth))
summary_rows <- audit_row("Summary", names(stats), unname(stats))
site_rows <- audit_row("Specimen_code", names(site), site_names,
                       paste("Samples =", as.integer(colSums(by_site))))
cadaver_rows <- do.call(rbind, lapply(rownames(by_site), function(id) {
  samples <- keep$SampleID[keep$CadaverID == id]
  audit_row("Cadaver", id, length(samples), paste(samples, collapse = ";"))
}))

# Expand the actual class memberships. Omitted sites are excluded by that strategy.
fields <- c("Scheme", "Number_of_Groups", "Number_of_Samples", "Group_Names")
check(all(fields %in% names(strategies)), "Missing strategy fields.")
strategies <- strategies[fields]
check(!anyNA(strategies) && all(nzchar(strategies$Scheme)) &&
      !anyDuplicated(strategies$Scheme), "Missing or duplicate strategy identifiers.")
aliases <- list(organ = c("TC", "PH", "TR"), surfaces = c("EAC", "NC", "OC", "AN"))
aliases$surfaces_group <- aliases$surfaces
sample_sites <- unname(site[keep$SampleType])
keys <- character(nrow(strategies))
strategy_rows <- vector("list", nrow(strategies))
for (i in seq_len(nrow(strategies))) {
  s <- strategies[i, ]
  labels <- strsplit(s$Group_Names, ";", fixed = TRUE)[[1L]]
  groups <- lapply(labels, function(label) {
    if (label %in% names(aliases)) return(aliases[[label]])
    strsplit(label, "_", fixed = TRUE)[[1L]]
  })
  members <- unlist(groups, use.names = FALSE)
  check(all(members %in% site_names) && !anyDuplicated(members),
        paste("Invalid or overlapping site groups in", s$Scheme))
  n <- sum(sample_sites %in% members)
  check(length(groups) >= 2L && length(groups) == s$Number_of_Groups &&
        n == s$Number_of_Samples, paste("Group or sample count mismatch in", s$Scheme))
  canonical <- vapply(groups, function(g) paste(sort(g), collapse = "+"), character(1))
  keys[i] <- paste(sort(canonical), collapse = ";")
  excluded <- setdiff(site_names, members)
  strategy_rows[[i]] <- audit_row("Strategy", s$Scheme, n,
    sprintf("Groups = %d | %s | Excluded = %s", length(groups),
            paste(canonical, collapse = ";"),
            if (length(excluded)) paste(excluded, collapse = ",") else "none"))
}
check(!anyDuplicated(keys), "Two strategies have identical anatomical partitions.")
check(length(keys) == 95L, "Expected 95 distinct candidate strategies.")
result <- rbind(summary_rows, audit_row("Summary", "unique_strategies", length(keys)),
                site_rows, cadaver_rows, do.call(rbind, strategy_rows))
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
out <- file.path(output_dir, "01_input_audit.csv")
write.csv(result, out, row.names = FALSE, fileEncoding = "UTF-8")
message("Input audit passed. Saved ", out)

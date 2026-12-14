normalize_fold <- function(counts, library_sizes, training, genes, prior_count = 2) {
  train_counts <- counts[, training, drop = FALSE]
  quartile_factors <- edgeR::calcNormFactors(train_counts, lib.size = library_sizes[training],
                                            method = "upperquartile")
  reference_position <- which.min(abs(quartile_factors - mean(quartile_factors)))
  reference <- training[[reference_position]]
  factors <- numeric(ncol(counts))
  factors[training] <- edgeR::calcNormFactors(train_counts, lib.size = library_sizes[training],
                                            method = "TMM", refColumn = reference_position)
  for (test in setdiff(seq_len(ncol(counts)), training)) {
    pair <- c(reference, test)
    pair_factors <- edgeR::calcNormFactors(counts[, pair], lib.size = library_sizes[pair],
                                          method = "TMM", refColumn = 1)
    factors[test] <- factors[reference] * pair_factors[[2]] / pair_factors[[1]]
  }
  effective <- library_sizes * factors
  prior <- prior_count * effective / mean(effective[training])
  log2((t(counts[genes, , drop = FALSE]) + prior) / (effective + 2 * prior) * 1e6)
}

script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))
root <- dirname(dirname(script))
data_root <- file.path(root, "data", "strober")
output <- file.path(root, "results", "tables", "strober_rbf")
options(digits = 17)

counts <- as.matrix(read.table(file.path(data_root, "raw/gene_counts.txt.gz"),
                               header = TRUE, row.names = 1, check.names = FALSE))
metadata <- readxl::read_excel(file.path(data_root, "raw/sample_metadata.xlsx"), "A-Sample meta-data")
samples <- read.csv(file.path(data_root, "samples_and_outcomes.csv"),
                    check.names = FALSE, colClasses = c(cell_line = "character"))
mapping <- read.csv(file.path(data_root, "gene_mapping.csv"))
samples$library_size <- metadata$library_size[match(samples$sample_names, metadata$sample_names)]

cache <- list()
for (stage in c("+IWP2", "-IWP2", "+INS")) {
  stage_samples <- samples[samples$feeney_stage == stage, ]
  stage_counts <- counts[, stage_samples$sample_names, drop = FALSE]
  indices <- seq_len(nrow(stage_samples))
  exclusions <- c(as.list(indices), combn(indices, 2, simplify = FALSE))
  for (excluded in exclusions) {
    training <- setdiff(indices, excluded)
    split <- paste(sort(stage_samples$cell_line[excluded]), collapse = ";")
    expression <- normalize_fold(stage_counts, stage_samples$library_size, training, mapping$Ensembl_Gene_ID)
    colnames(expression) <- mapping$HGNC_symbol
    cache[[paste(stage, split)]] <- data.frame(
      stage = stage, split_id = split, sample_names = stage_samples$sample_names,
      cell_line = stage_samples$cell_line, is_training = indices %in% training,
      expression, check.names = FALSE)
  }
  message(stage, ": normalized ", length(exclusions), " training splits")
}

dir.create(output, recursive = TRUE, showWarnings = FALSE)
write.csv(do.call(rbind, cache), file.path(output, "strober_fold_logcpm.csv"), row.names = FALSE)
message("Saved normalized expression to ", output)

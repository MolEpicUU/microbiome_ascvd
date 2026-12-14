# CORRELATION ANALYSIS: MICROBIOME VS PLASMA METABOLOMICS

library(rio)
library(ppcor)
library(BiocParallel)

# get data
covar_df <- import("data/covar_df.tsv")
metabolite_df <- import("data/metabolite_df.tsv")
species_df <- import("data/species_df.tsv")

covar_df$batch <- paste(covar_df$birthloc, covar_df$delivery_batch_LS47, covar_df$extraction_plate, sep = "_")
covar_df$birthloc <- NULL
covar_df$delivery_batch_LS47 <- NULL
covar_df$extraction_plate <- NULL

# partial spearman model
spearman.fun <- function(y) {
  res <- BiocParallel::bplapply(colnames(metabolite_df), function(x) {
    tryCatch(
      {
        data <- data.frame(y, x = metabolite_df[, x], covar_df)
        data <- data[complete.cases(data), ]
        data <- data[, apply(data, 2, function(x) length(unique(x)) > 1)]
        data <- as.data.frame(model.matrix(~., data)[, -1])
        warnings <- c()
        withCallingHandlers(res <- ppcor::pcor.test(data$y, data$x, data[, which(!colnames(data) %in% c("y", "x"))], method = "spearman"), warning = function(x) warnings <<- c(warnings, x$message))
        data.frame(metabolite = x, rho = res$estimate, p_value = res$p.value, n = res$n, message = paste(warnings, collapse = "; "))
      },
      error = function(e) {
        data.frame(metabolite = x, rho = NA, p_value = NA, n = nrow(data), message = paste(e$message, collapse = "; "))
      }
    )
  }, BPPARAM = BiocParallel::MulticoreParam(16))
  do.call(rbind, res)
}

# run partial spearman models
results <- lapply(colnames(species_df), function(x) {
  res <- spearman.fun(species_df[, x])
  data.frame(species = x, res)
})
results <- do.call(rbind, results)

results_sorted <- results[order(results$p_value), ]

export(results_sorted, "result/results_corr_metab_parallel.tsv")

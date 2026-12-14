# META-ANALYSIS OF RESULTS # 

library(rio)
library(metafor)
library(dplyr)


# --------------------------------exposure: species with >=30% prevalence  ------------------------------- #

# ascvd
# model 1
x <- import("result/simpler_result_ascvd_30p_species_m1_20251027.tsv") # simpler
y <- import("result/scapis_result_ascvd_30p_species_m1_20251026.tsv") # scapis
z <- import("result/mos_result_ascvd_30p_species_m1_20251106.tsv") # mos 


# model 2
x <- import("result/simpler_result_ascvd_30p_species_m2_20251027.tsv") # simpler
y <- import("result/scapis_result_ascvd_30p_species_m2_20251026.tsv") # scapis
z <- import("result/mos_result_ascvd_30p_species_m2_20251029.tsv") # mos 

# remove statistic, df, annotation, and prevalence information
x <- x[-c(4:5, 11:20)]
y <- y[-c(4:5, 11:20)]
z <- z[-c(4:5, 11:20)]

cols <- c("estimate", "std.error", "p.value", "q_value", "hr",
          "ci_lower", "ci_upper")
namecol <- names(x)
names(x) <- ifelse(namecol %in% cols, paste0(namecol, ".simpler"), namecol)
names(y) <- ifelse(namecol %in% cols, paste0(namecol, ".scapis"), namecol)
names(z) <- ifelse(namecol %in% cols, paste0(namecol, ".mos"), namecol)

# merge results from 3 cohorts 
merged <- Reduce(function(x, y) merge(x, y, by = "mgs_id", all = TRUE),
                 list(x, y, z))
# head(merged)

# initialize an empty list to store the meta-analysis results
meta_results_list <- list()

# loop through each species 
for (i in 1:nrow(merged)) {
  
  # extract the species name and the relevant data for the current row
  mgs_id <- merged$mgs_id[i]
  estimate <- merged[i, c("estimate.simpler", "estimate.scapis", "estimate.mos")]
  se <- merged[i, c("std.error.simpler", "std.error.scapis", "std.error.mos")]
  
  # remove any NA values 
  valid_data <- !is.na(estimate) & !is.na(se)
  estimate <- estimate[valid_data]
  se <- se[valid_data]
  
  # if there is valid data, proceed with meta-analysis
  if (length(estimate) > 1) {
    # meta-analyse
    res <- rma(yi = estimate, sei = se, method = "FE")
    
    # extract the results: estimate, CI, p-value
    est <- res$b[1]
    se <- res$se[1]
    pval <- res$pval[1]
    l_ci <- res$ci.lb[1]
    u_ci <- res$ci.ub[1]
    I2 <- res$I2[1]
    QE <- res$QE[1]
    QEp <- res$QEp[1]
    k <- res$k[1]
    
    # store the results in a list
    meta_results_list[[mgs_id]] <- data.frame(
      mgs_id = mgs_id,
      estimate.meta = est,
      se.meta = se,
      p.value.meta = pval,
      lci = l_ci,
      uci = u_ci,
      I2 = I2, 
      QE = QE, 
      QE_p.value = QEp,
      k = k, 
      stringsAsFactors = FALSE
    )
  }
}


# Combine the results into one data frame
meta_res <- do.call(rbind, meta_results_list)
head(meta_res)
rownames(meta_res) <- NULL

# calculate q value
meta_res$q.value.meta <- p.adjust(meta_res$p.value.meta, method = "BH")
# Calculate hazard ratio (HR) and 95% CI
meta_res$hr.meta <- exp(meta_res$estimate.meta)
meta_res$ci_lower.meta <- exp(meta_res$lci)  # Lower bound
meta_res$ci_upper.meta <- exp(meta_res$uci)  # Upper bound

head(meta_res)

# merge with annotation table and prevalence information 
info <- import("data/species_all_cohorts_prev30_annotated_prev_values.tsv")

res_ascvd <- merge(meta_res, info, by = "mgs_id", all.x = TRUE)

# sort by p-value meta 
res_ascvd <- res_ascvd[order(res_ascvd$p.value.meta, decreasing = FALSE), ]
head(res_ascvd)

export(res_ascvd, "result/meta_ascvd_species_30prev_m1_20251118.tsv")
# export(res_ascvd, "result/meta_ascvd_species_30prev.tsv")

# when results from individual cohorts are included 

res_ascvd1 <- merge(merged, res_ascvd, by = "mgs_id", all = TRUE)
# sort by p-value meta 
res_ascvd1 <- res_ascvd1[order(res_ascvd1$p.value.meta, decreasing = FALSE), ]
head(res_ascvd1)

export(res_ascvd1, "result/meta_ascvd_species_30prev_m1_with_cohort_results_20251118.tsv")
# export(res_ascvd1, "result/meta_ascvd_species_30prev_m2_with_cohort_results_20251106.tsv")


### for outcome IHD and IS only SCAPIS and SIMPLER results are available 

# IHD
# model 1
x <- import("result/simpler_ihd_30p_species_m1_20251028.tsv") # simpler
y <- import("result/scapis_result_ihd_30p_species_m1_20251026.tsv") # scapis

# model 2
x <- import("result/simpler_ihd_30p_species_m2_20251028.tsv") # simpler
y <- import("result/scapis_result_ihd_30p_species_m2_20251026.tsv") # scapis

# remove statistic, df, annotation, and prevalence information
x <- x[-c(4:5, 11:20)]
y <- y[-c(4:5, 11:20)]

cols <- c("estimate", "std.error", "p.value", "q_value", "hr",
          "ci_lower", "ci_upper")
namecol <- names(x)
names(x) <- ifelse(namecol %in% cols, paste0(namecol, ".simpler"), namecol)
names(y) <- ifelse(namecol %in% cols, paste0(namecol, ".scapis"), namecol)


# merge results from 2 cohorts 
merged <- Reduce(function(x, y) merge(x, y, by = "mgs_id", all = TRUE),
                 list(x, y))

# initialize an empty list to store the meta-analysis results
meta_results_list <- list()

# loop through each species 
for (i in 1:nrow(merged)) {
  
  # extract the species name and the relevant data for the current row
  mgs_id <- merged$mgs_id[i]
  estimate <- merged[i, c("estimate.simpler", "estimate.scapis")]
  se <- merged[i, c("std.error.simpler", "std.error.scapis")]
  
  # remove any NA values 
  valid_data <- !is.na(estimate) & !is.na(se)
  estimate <- estimate[valid_data]
  se <- se[valid_data]
  
  # if there is valid data, proceed with meta-analysis
  if (length(estimate) > 1) {
    # meta-analyse
    res <- rma(yi = estimate, sei = se, method = "FE")
    
    # extract the results: estimate, CI, p-value
    est <- res$b[1]
    se <- res$se[1]
    pval <- res$pval[1]
    l_ci <- res$ci.lb[1]
    u_ci <- res$ci.ub[1]
    I2 <- res$I2[1]
    QE <- res$QE[1]
    QEp <- res$QEp[1]
    k <- res$k[1]
    
    # store the results in a list
    meta_results_list[[mgs_id]] <- data.frame(
      mgs_id = mgs_id,
      estimate.meta = est,
      se.meta = se,
      p.value.meta = pval,
      lci = l_ci,
      uci = u_ci,
      I2 = I2, 
      QE = QE, 
      QE_p.value = QEp,
      k = k, 
      stringsAsFactors = FALSE
    )
  }
}


# Combine the results into one data frame
meta_res <- do.call(rbind, meta_results_list)
head(meta_res)
rownames(meta_res) <- NULL

# calculate q value
meta_res$q.value.meta <- p.adjust(meta_res$p.value.meta, method = "BH")
# Calculate hazard ratio (HR) and 95% CI
meta_res$hr.meta <- exp(meta_res$estimate.meta)
meta_res$ci_lower.meta <- exp(meta_res$lci)  # Lower bound
meta_res$ci_upper.meta <- exp(meta_res$uci)  # Upper bound

head(meta_res)

# merge with annotation table and prevalence information 
info <- import("data/species_all_cohorts_prev30_annotated_prev_values.tsv")

res_ihd <- merge(meta_res, info, by = "mgs_id", all.x = TRUE)

# sort by p-value meta 
res_ihd <- res_ihd[order(res_ihd$p.value.meta, decreasing = FALSE), ]
head(res_ihd)

export(res_ihd, "result/meta_ihd_species_30prev_m1_20251118.tsv")
# export(res_ihd, "result/meta_ihd_species_30prev_m2_20251108.tsv")

# when results from individual cohorts are included 
res_ihd1 <- merge(merged, res_ihd, by = "mgs_id", all = TRUE)
# sort by p-value meta 
res_ihd1 <- res_ihd1[order(res_ihd1$p.value.meta, decreasing = FALSE), ]
head(res_ihd1)

export(res_ihd1, "result/meta_ihd_species_30prev_m1_with_cohort_results_20251118.tsv")
# export(res_ihd1, "result/meta_ihd_species_30prev_m2_with_cohort_results_20251108.tsv")



# IS 
# model 1
x <- import("result/simpler_is_30p_species_m1_20251028.tsv") # simpler
y <- import("result/scapis_result_is_30p_species_m1_20251026.tsv") # scapis

# model 2
x <- import("result/simpler_is_30p_species_m2_20251028.tsv") # simpler
y <- import("result/scapis_result_is_30p_species_m2_20251026.tsv") # scapis

# remove statistic, df, annotation, and prevalence information
x <- x[-c(4:5, 11:20)]
y <- y[-c(4:5, 11:20)]

cols <- c("estimate", "std.error", "p.value", "q_value", "hr",
          "ci_lower", "ci_upper")
namecol <- names(x)
names(x) <- ifelse(namecol %in% cols, paste0(namecol, ".simpler"), namecol)
names(y) <- ifelse(namecol %in% cols, paste0(namecol, ".scapis"), namecol)

# merge results from 2 cohorts 
merged <- Reduce(function(x, y) merge(x, y, by = "mgs_id", all = TRUE),
                 list(x, y))

# initialize an empty list to store the meta-analysis results
meta_results_list <- list()

# loop through each species 
for (i in 1:nrow(merged)) {
  
  # extract the species name and the relevant data for the current row
  mgs_id <- merged$mgs_id[i]
  estimate <- merged[i, c("estimate.simpler", "estimate.scapis")]
  se <- merged[i, c("std.error.simpler", "std.error.scapis")]
  
  # remove any NA values 
  valid_data <- !is.na(estimate) & !is.na(se)
  estimate <- estimate[valid_data]
  se <- se[valid_data]
  
  # if there is valid data, proceed with meta-analysis
  if (length(estimate) > 1) {
    # meta-analyse
    res <- rma(yi = estimate, sei = se, method = "FE")
    
    # extract the results: estimate, CI, p-value
    est <- res$b[1]
    se <- res$se[1]
    pval <- res$pval[1]
    l_ci <- res$ci.lb[1]
    u_ci <- res$ci.ub[1]
    I2 <- res$I2[1]
    QE <- res$QE[1]
    QEp <- res$QEp[1]
    k <- res$k[1]
    
    # store the results in a list
    meta_results_list[[mgs_id]] <- data.frame(
      mgs_id = mgs_id,
      estimate.meta = est,
      se.meta = se,
      p.value.meta = pval,
      lci = l_ci,
      uci = u_ci,
      I2 = I2, 
      QE = QE, 
      QE_p.value = QEp,
      k = k, 
      stringsAsFactors = FALSE
    )
  }
}


# Combine the results into one data frame
meta_res <- do.call(rbind, meta_results_list)
head(meta_res)
rownames(meta_res) <- NULL

# calculate q value
meta_res$q.value.meta <- p.adjust(meta_res$p.value.meta, method = "BH")
# Calculate hazard ratio (HR) and 95% CI
meta_res$hr.meta <- exp(meta_res$estimate.meta)
meta_res$ci_lower.meta <- exp(meta_res$lci)  # Lower bound
meta_res$ci_upper.meta <- exp(meta_res$uci)  # Upper bound

head(meta_res)

# merge with annotation table and prevalence information 
info <- import("data/species_all_cohorts_prev30_annotated_prev_values.tsv")

res_is <- merge(meta_res, info, by = "mgs_id", all.x = TRUE)

# sort by p-value meta 
res_is <- res_is[order(res_is$p.value.meta, decreasing = FALSE), ]
head(res_is)

export(res_is, "result/meta_is_species_30prev_m1_20251118.tsv")
# export(res_is, "result/meta_is_species_30prev_m2_20251108.tsv")

# when results from individual cohorts are included 
res_is1 <- merge(merged, res_is, by = "mgs_id", all = TRUE)
# sort by p-value meta 
res_is1 <- res_is1[order(res_is1$p.value.meta, decreasing = FALSE), ]
head(res_is1)

export(res_is1, "result/meta_is_species_30prev_m1_with_cohort_results_20251118.tsv")
# export(res_is1, "result/meta_is_species_30prev_m2_with_cohort_results_20251108.tsv")

# META-ANALYSIS OF RESULTS # 

library(rio)
library(metafor)



# --------------------------------exposure: alpha diversity ------------------------------- #

# 1) load results dataset
# ascvd
# model 1
# per SD 
x <- import("result/simpler_result_ascvd_alphadiv_m1_20251027.tsv") # simpler
y <- import("result/scapis_result_ascvd_alphadiv_m1_20251026.tsv") # scapis
z <- import("result/mos_result_ascvd_alphadiv_m1_20251029.tsv") # mos 

# per 100 species
# x <- import("result/simpler_result_ascvd_alphadiv_m1_20260714_richness_per100.tsv") # simpler
# y <- import("result/scapis_result_ascvd_alphadiv_m1_20260703_richness_per100.tsv") # scapis
# z <- import("result/mos_result_ascvd_alphadiv_m1_20260715_richness_per100.tsv") # mos 


# model 2
x <- import("result/simpler_result_ascvd_alphadiv_m2_20251027.tsv") # simpler
y <- import("result/scapis_result_ascvd_alphadiv_m2_20251026.tsv") # scapis
z <- import("result/mos_result_ascvd_alphadiv_m2_20251029.tsv") # mos 

# x <- import("result/simpler_result_ascvd_alphadiv_m2_20260714_richness_per100.tsv") # simpler
# y <- import("result/scapis_result_ascvd_alphadiv_m2_20260703_richness_per100.tsv") # scapis
# z <- import("result/mos_result_ascvd_alphadiv_m2_20260715_richness_per100.tsv") # mos 


# ihd
# model 1
x <- import("result/simpler_result_ihd_alphadiv_m1_20251028.tsv") # simpler
y <- import("result/scapis_result_ihd_alphadiv_m1_20251026.tsv") # scapis

# x <- import("result/simpler_result_ihd_alphadiv_m1_20260707_richness_per100.tsv") # simpler
# y <- import("result/scapis_ihd_alphadiv_m1_20260710_richness_per100.tsv") # scapis
# z <- import("result/mos_result_ihd_alphadiv_m1_20260715_richness_per100.tsv") # mos z <- import("result/mos_result_ihd_alphadiv_m1_20251029.tsv") # mos 


# model 2
x <- import("result/simpler_result_ihd_alphadiv_m2_20251028.tsv") # simpler
y <- import("result/scapis_result_ihd_alphadiv_m2_20251026.tsv") # scapis
z <- import("result/mos_result_ihd_alphadiv_m2_20251029.tsv") # mos 

# x <- import("result/simpler_result_ihd_alphadiv_m2_20260707_richness_per100.tsv") # simpler
# y <- import("result/scapis_ihd_alphadiv_m2_20260710_richness_per100.tsv") # scapis
# z <- import("result/mos_result_ihd_alphadiv_m2_20260715_richness_per100.tsv") # mos 


# is
# model 1
x <- import("result/simpler_result_is_alphadiv_m1_20251028.tsv") # simpler
y <- import("result/scapis_result_is_alphadiv_m1_20251026.tsv") # scapis
# no mos results

# x <- import("result/simpler_result_is_alphadiv_m1_20260714_richness100.tsv") # simpler
# y <- import("result/scapis_is_alphadiv_m1_20260716_richness_per100.tsv") # scapis
# no mos results


# model 2
x <- import("result/simpler_result_is_alphadiv_m2_20251028.tsv") # simpler
y <- import("result/scapis_result_is_alphadiv_m2_20251026.tsv") # scapis
# no mos results

# x <- import("result/simpler_result_is_alphadiv_m2_20260714_richness100.tsv") # simpler
# y <- import("result/scapis_is_alphadiv_m2_20260716_richness_per100.tsv") # scapis
# no mos results

# 2) merge results file 
# select the columns (exclude statistic and df)
x <- x[-c(4:5)]
y <- y[-c(4:5)]
z <- z[-c(4:5)] # not done for outcome IS

cols <- c("estimate", "std.error", "p.value", "q_value", "hr",
          "ci_lower", "ci_upper")
namecol <- names(x)
names(x) <- ifelse(namecol %in% cols, paste0(namecol, ".simpler"), namecol)
names(y) <- ifelse(namecol %in% cols, paste0(namecol, ".scapis"), namecol)
names(z) <- ifelse(namecol %in% cols, paste0(namecol, ".mos"), namecol) # not done for outcome IS


## for ascvd and ihd where results from 3 cohorts are available
merged <- Reduce(function(x, y) merge(x, y, by = "adiv1", all = TRUE),
                 list(x, y, z))

## for is 
merged <- merge(x, y, by = "adiv1", all = TRUE)



# 3) meta-analyse 
## for outcome ASCVD and IHD 

# initialize an empty list to store the meta-analysis results
meta_results_list <- list()

# loop through each alpha diversity, when cohorts are simpler, scapis and mos
for (i in 1:nrow(merged)) {
  
  # extract the species name and the relevant data for the current row
  adiv <- merged$adiv1[i]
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
    meta_results_list[[adiv]] <- data.frame(
      adiv = adiv,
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

# export(meta_res, "result/meta_ascvd_alphadiv_m1_20251118.tsv")
# export(meta_res, "result/meta_ascvd_alphadiv_m2_20251118.tsv")
export(meta_res, "result/meta_ihd_alphadiv_m1_20251118.tsv")
export(meta_res, "result/meta_ihd_alphadiv_m2_20251118.tsv")

# include results from individual cohorts
colnames(merged)[1] <- "adiv"
# ascvd_meta <- merge(merged, meta_res, by = "adiv", all = TRUE)
ihd_meta <- merge(merged, meta_res, by = "adiv", all = TRUE)

# sort by p-value meta 
# ascvd_meta <- ascvd_meta[order(ascvd_meta$p.value.meta, decreasing = FALSE), ]
# head(ascvd_meta)

ihd_meta <- ihd_meta[order(ihd_meta$p.value.meta, decreasing = FALSE), ]
head(ihd_meta)


# export(ascvd_meta, "result/meta_ascvd_alphadiv_m1_with_cohort_results_20251118.tsv")
# export(ascvd_meta, "result/meta_ascvd_alphadiv_m2_with_cohort_results_20251118.tsv")
# export(ihd_meta, "result/meta_ihd_alphadiv_m1_with_cohort_results_20251118.tsv")
export(ihd_meta, "result/meta_ihd_alphadiv_m2_with_cohort_results_20251118.tsv")



# for outcome IS 
# initialize an empty list to store the meta-analysis results
meta_results_list <- list()

# loop through each alpha diversity, when cohorts are simpler and scapis
for (i in 1:nrow(merged)) {
  
  # extract the species name and the relevant data for the current row
  adiv <- merged$adiv1[i]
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
    meta_results_list[[adiv]] <- data.frame(
      adiv = adiv,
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

# export(meta_res, "result/meta_is_alphadiv_m1_20251118.tsv")
export(meta_res, "result/meta_is_alphadiv_m2_20251118.tsv")

# include results from individual cohorts
colnames(merged)[1] <- "adiv"
is_meta <- merge(merged, meta_res, by = "adiv", all = TRUE)

# sort by p-value meta 
is_meta <- is_meta[order(is_meta$p.value.meta, decreasing = FALSE), ]
head(is_meta)

# export(is_meta, "result/meta_is_alphadiv_m1_with_cohort_results_20251118.tsv")
export(is_meta, "result/meta_is_alphadiv_m2_with_cohort_results_20251118.tsv")
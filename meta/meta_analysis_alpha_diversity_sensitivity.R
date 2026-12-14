# META-ANALYSIS OF RESULTS: SENSITIVITY ANALYSES # 

# script is structured based on the cohorts used in meta-analysis
# outcome ascvd and ihd from 3 cohorts, outcome is only from 2 cohorts


library(rio)
library(metafor)


# --------------------------------exposure: alpha diversity ------------------------------- #

# 1) load results dataset
# ascvd
# sensitivity 1: adjusted for bmi
x <- import("result/simpler_result_ascvd_alphadiv_sens1_bmi_20251209.tsv") # simpler
y <- import("result/scapis_result_ascvd_alphadiv_sens1_bmi_20251121.tsv") # scapis
z <- import("result/mos_result_ascvd_alphadiv_sens1_bmi_20251128.tsv") # mos 

# sensitivity 2: excluding recent antibiotic use 
x <- import("result/simpler_result_ascvd_alphadiv_sens2_noabx_20251209.tsv") # simpler
y <- import("result/scapis_result_ascvd_alphadiv_sens2_noabx_20251121.tsv") # scapis
z <- import("result/mos_result_ascvd_alphadiv_sens2_noabx_20251128.tsv") # mos 

# sensitivity 3: excluding ibd 
x <- import("result/simpler_result_ascvd_alphadiv_sens3_noibd_20251209.tsv") # simpler
y <- import("result/scapis_result_ascvd_alphadiv_sens3_noibd_20251121.tsv") # scapis
z <- import("result/mos_result_ascvd_alphadiv_sens3_noibd_20251128.tsv") # mos 

# sensitivity 4: excluding first 2 years of follow-up 
x <- import("result/simpler_result_ascvd_alphadiv_sens4_baseline2y_20251210.tsv") # simpler
y <- import("result/scapis_result_ascvd_alphadiv_sens4_baseline2y_20251209.tsv") # scapis
z <- import("result/mos_result_ascvd_alphadiv_sens4_baseline2y_20251210.tsv") # mos 



# ihd
# sensitivity 1: adjusted for bmi
x <- import("result/simpler_result_ihd_alphadiv_sens_bmi_20251209.tsv") # simpler
y <- import("result/scapis_result_ihd_alphadiv_sens_bmi_20251121.tsv") # scapis
z <- import("result/mos_result_ihd_alphadiv_sens_bmi_20251128.tsv") # mos 

# sensitivity 2: excluding recent antibiotic use 
x <- import("result/simpler_result_ihd_alphadiv_sens2_noabx_20251209.tsv") # simpler
y <- import("result/scapis_result_ihd_alphadiv_sens2_noabx_20251128.tsv") # scapis
# no mos 

# sensitivity 3: excluding ibd 
x <- import("result/simpler_result_ihd_alphadiv_sens3_noibd_20251209.tsv") # simpler
y <- import("result/scapis_result_ihd_alphadiv_sens3_noibd_20251124.tsv") # scapis
# no mos 

# sensitivity 4: excluding first 2 years of follow-up 
x <- import("result/simpler_result_ihd_alphadiv_sens4_baseline2y_20251210.tsv") # simpler
y <- import("result/scapis_result_ihd_alphadiv_sens4_baseline2y_20251209.tsv") # scapis
# no mos 



# 2) merge results file 

# select the columns (exclude statistic and df)
x <- x[-c(4:5)]
y <- y[-c(4:5)]
z <- z[-c(4:5)] # not run if no mos results

cols <- c("estimate", "std.error", "p.value", "q_value", "hr",
          "ci_lower", "ci_upper")
namecol <- names(x)
names(x) <- ifelse(namecol %in% cols, paste0(namecol, ".simpler"), namecol)
names(y) <- ifelse(namecol %in% cols, paste0(namecol, ".scapis"), namecol)
names(z) <- ifelse(namecol %in% cols, paste0(namecol, ".mos"), namecol) # not run if no mos results


## for where results from 3 cohorts are available
merged <- Reduce(function(x, y) merge(x, y, by = "adiv1", all = TRUE),
                 list(x, y, z))
head(merged)

## if only results from 2 cohorts available 
merged <- merge(x, y, by = "adiv1", all = TRUE)
head(merged)


# 3) meta-analyse 
## for outcome ASCVD and IHD from 3 cohorts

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


## for outcome IHD from 2 cohorts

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


## for any outcome: calculate HR, 95% CI and q value

# calculate q value
meta_res$q.value.meta <- p.adjust(meta_res$p.value.meta, method = "BH")
# Calculate hazard ratio (HR) and 95% CI
meta_res$hr.meta <- exp(meta_res$estimate.meta)
meta_res$ci_lower.meta <- exp(meta_res$lci)  # Lower bound
meta_res$ci_upper.meta <- exp(meta_res$uci)  # Upper bound

head(meta_res)

## export results
# ascvd
export(meta_res, "result/meta_ascvd_alphadiv_sens1_bmi.tsv")
export(meta_res, "result/meta_ascvd_alphadiv_sens2_exclude_antibiotics.tsv")
export(meta_res, "result/meta_ascvd_alphadiv_sens3_exclude_ibd.tsv")
export(meta_res, "result/meta_ascvd_alphadiv_sens4_exclude_2y.tsv")

# ihd
export(meta_res, "result/meta_ihd_alphadiv_sens1_bmi.tsv")
export(meta_res, "result/meta_ihd_alphadiv_sens2_exclude_antibiotics.tsv")
export(meta_res, "result/meta_ihd_alphadiv_sens3_exclude_ibd.tsv")
export(meta_res, "result/meta_ihd_alphadiv_sens4_exclude_2y.tsv")


# include results from individual cohorts and export 
colnames(merged)[1] <- "adiv"

# ascvd
ascvd_meta <- merge(meta_res, merged, by = "adiv", all = TRUE)
# sort by p-value meta 
ascvd_meta <- ascvd_meta[order(ascvd_meta$p.value.meta, decreasing = FALSE), ]
head(ascvd_meta)

export(ascvd_meta, "result/meta_ascvd_alphadiv_sens4_exclude_2y_with_cohort_results.tsv")
export(ascvd_meta, "result/meta_ascvd_alphadiv_sens3_exclude_ibd_with_cohort_results.tsv")
export(ascvd_meta, "result/meta_ascvd_alphadiv_sens2_exclude_antibiotics_with_cohort_results.tsv")
export(ascvd_meta, "result/meta_ascvd_alphadiv_sens1_bmi_with_cohort_results.tsv")


# ihd 
ihd_meta <- merge(meta_res, merged, by = "adiv", all = TRUE)
ihd_meta <- ihd_meta[order(ihd_meta$p.value.meta, decreasing = FALSE), ]
head(ihd_meta)

export(ihd_meta, "result/meta_ihd_alphadiv_sens1_bmi_with_cohort_results.tsv")
export(ihd_meta, "result/meta_ihd_alphadiv_sens2_exclude_antibiotics_with_cohort_results.tsv")
export(ihd_meta, "result/meta_ihd_alphadiv_sens3_exclude_ibd_with_cohort_results.tsv")
export(ihd_meta, "result/meta_ihd_alphadiv_sens4_exclude_2y_with_cohort_results.tsv")




# META-ANALYSIS OF RESULTS: SENSITIVITY ANALYSES # 
# EXPOSURE: 30% PREVALENT SPECIES 

rm(list=ls())

library(rio)
library(metafor)
library(dplyr)

# load extra information for annotation and prevalence
info <- import("data/species_all_cohorts_prev30_annotated_prev_values.tsv")
dput(names(info))

# rearrange information
prev <- info[c("mgs_id", "prevalence_simp", "prevalence_scapis", "prevalence_mos")]
anno <- info[c("mgs_id", "maintax", "level", "species", "genus", "family", "order", "class", 
               "phylum", "superkingdom")]


# --------------------------------exposure: species with >=30% prevalence  ------------------------------- #

### for outcome IHD only SCAPIS and SIMPLER results are available 

# 1) load results dataset
# sensitivity 1: adjusted for bmi
x <- import("result/simpler_result_ihd_30p_species_sens1_bmi_20251209.tsv") # simpler
y <- import("result/scapis_result_ihd_30p_species_sens1_bmi_20251121.tsv") # scapis

# sensitivity 2: exclude recent antibiotic use
x <- import("result/simpler_result_ihd_30p_species_sens2_noabx_20251209.tsv") # simpler
y <- import("result/scapis_result_ihd_30p_species_sens2_noabx_20251128.tsv") # scapis

# sensitivity 3: exclude prevalent ibd
x <- import("result/simpler_result_ihd_30p_species_sens3_noibd_20251209.tsv") # simpler
y <- import("result/scapis_result_ihd_30p_species_sens3_noibd_20251124.tsv") # scapis

# sensitivity 4: exclude first 2 y of follow-up
x <- import("result/simpler_result_ihd_30p_species_sens4_baseline2y_20251210.tsv") # simpler
y <- import("result/scapis_result_ihd_30p_species_sens4_baseline2y_20251209.tsv") # scapis

# sensitivity 5: adjusting for richness
x <- import("result/simpler_result_ihd_30p_species_sens_adj_richness_20260427.tsv") # simpler
y <- import("result/scapis_result_ihd_30p_species_adj_richness_20250325.tsv") # scapis

# sensitivity 6: including only first 3 y follow-up
x <- import("result/simpler_result_ihd_30p_species_sens_first3yfup_20260518.tsv") # simpler
y <- import("result/scapis_result_ihd_30p_species_sens_first3yfup_202560513.tsv") # scapis

# sensitivity 7: use clr baldanzi 
x <- import("result/simpler_ihd_30p_species_m2_clr_baldanzi_20260924.tsv") # simpler
y <- import("result/scapis_result_ihd_30p_species_m2_clr_baldanzi_20260922.tsv") # scapis

# sensitivity 8: use log2 with global minimum 
x <- import("result/simpler_ihd_30p_species_m2_log2globalmin_20260925.tsv") # simpler
y <- import("result/scapis_result_ihd_30p_species_m2_log2globalmin_20260924.tsv") # scapis

# sensitivity 9: rin transform
x <- import("result/simpler_ihd_30p_rin_species_m2_20260624.tsv") # simpler
y <- import("result/scapis_result_ihd_30p_rin_species_m2_20260624.tsv") # scapis


# 2) merge results file 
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

# 3 ) meta analysis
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
res_ihd <- merge(anno, meta_res, by = "mgs_id", all.y = TRUE)

# sort by p-value meta 
res_ihd <- res_ihd[order(res_ihd$p.value.meta, decreasing = FALSE), ]
head(res_ihd)

export(res_ihd, "result/meta_ihd_species_30prev_sens1_bmi.tsv")
export(res_ihd, "result/meta_ihd_species_30prev_sens2_exclude_antibiotics.tsv")
export(res_ihd, "result/meta_ihd_species_30prev_sens3_exclude_ibd.tsv")
export(res_ihd, "result/meta_ihd_species_30prev_sens4_exclude_2y.tsv")
export(res_ihd, "result/meta_30p_sens_adj_richness_20260427.tsv")
export(res_ihd, "result/meta_30p_sens_first3yfup_20260520.tsv")
export(res_ihd, "result/meta_ihd_species_30prev_sens_log2_globalmin_m2.tsv")
export(res_ihd, "result/meta_ihd_species_30prev_sens_clr_baldanzi_m2.tsv")
export(res_ihd, "result/meta_30p_sens_rin_20260624.tsv")


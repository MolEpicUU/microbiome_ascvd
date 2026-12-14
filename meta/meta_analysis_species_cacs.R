# META-ANALYSIS OF RESULTS # 
# date last updated: 18 Nov 2025

library(rio)
library(metafor)
library(dplyr)


# --------------------------------exposure: cacs species not in the 30% prevalence  ------------------------------- #
# 1) load results datasets

# ascvd
# model 1
x <- import("result/simpler_ascvd_cacs_species_m1_20251106.tsv") # simpler, 111 sp
y <- import("result/scapis_result_ascvd_cacs_species_m1_20251106.tsv") # scapis, 114 sp
colnames(y)[20] <- "prevalence"
z <- import("result/mos_result_ascvd_cacs_species_m1_20251106.tsv") # mos, 104 sp  
colnames(z)[20] <- "prevalence"


# model 2
x <- import("result/simpler_ascvd_cacs_species_m2_20251106.tsv") # simpler, 111 sp
y <- import("result/scapis_result_ascvd_cacs_species_m2_20251106.tsv") # scapis, 114 sp
colnames(y)[20] <- "prevalence"
z <- import("result/mos_result_ascvd_cacs_species_m2_20251106.tsv") # mos, 104 sp  
colnames(z)[20] <- "prevalence"


# 2) merge 
# remove statistic, df, annotation, and prevalence information
x <- x[-c(4:5, 11:19)]
y <- y[-c(4:5, 11:19)]
z <- z[-c(4:5, 11:19)]

cols <- c("estimate", "std.error", "p.value", "q_value", "hr",
          "ci_lower", "ci_upper", "prevalence")
namecol <- names(x)
names(x) <- ifelse(namecol %in% cols, paste0(namecol, ".simpler"), namecol)
names(y) <- ifelse(namecol %in% cols, paste0(namecol, ".scapis"), namecol)
names(z) <- ifelse(namecol %in% cols, paste0(namecol, ".mos"), namecol)

# merge results from 3 cohorts 
merged <- Reduce(function(x, y) merge(x, y, by = "mgs_id", all = TRUE),
                 list(x, y, z))
# 114 species 


# clean script for an indicator 
# species from 3 cohorts meta-analysed 
# applying prevalence filter in SCAPIS (1%), SIMPLER (1%) and MOS (10%)
merged$to_meta3 <- with(merged, ifelse((prevalence.simpler >1.0 & prevalence.scapis >1.0 & prevalence.mos > 10.0) & ci_lower.mos != 0, "yes", "no"))
table(merged$to_meta3, useNA = "always")
#   no  yes <NA> 
#   83   31    0 
# species from 2 larger cohorts meta-analysed 
merged$to_meta2 <- with(merged, ifelse(to_meta3 == "no" & (prevalence.simpler >1.0 & prevalence.scapis >1.0), "yes", "no"))
table(merged$to_meta2, useNA = "always")
#   no  yes <NA> 
#   65   49    0 

merged$meta_cond <- "no_meta"
merged$meta_cond[which(merged$to_meta3 == "yes")] <- "meta_all"
merged$meta_cond[which(merged$to_meta2 == "yes")] <- "meta_scapis_simpler"

table(merged$meta_cond, useNA = "always")
# meta_all meta_scapis_simpler             no_meta                <NA> 
#       31                  49                  34                   0 

# drop some var 
merged$to_meta <- NULL
merged$to_meta3 <- NULL
merged$to_meta2 <- NULL



# 3) meta-analyse

# initialize an empty list to store the meta-analysis results for the species that are in all 3 cohorts
meta_results_list <- list()

# loop through each species 
for (i in 1:nrow(merged)) {
  
  # extract the species name and the relevant data for the current row
  mgs_id <- merged$mgs_id[i]
  estimate <- merged[i, c("estimate.simpler", "estimate.scapis", "estimate.mos")]
  se <- merged[i, c("std.error.simpler", "std.error.scapis", "std.error.mos")]
  ci_lower <- merged[i, c("ci_lower.simpler", "ci_lower.scapis", "ci_lower.mos")]
  indicator <- merged[i, c("meta_cond")]
  
  # select the species available for meta-analysis
  valid_data <- !is.na(estimate) & !is.na(se) & indicator =="meta_all" 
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

# Calculate hazard ratio (HR) and 95% CI
meta_res$hr.meta <- exp(meta_res$estimate.meta)
meta_res$ci_lower.meta <- exp(meta_res$lci)  # Lower bound
meta_res$ci_upper.meta <- exp(meta_res$uci)  # Upper bound
head(meta_res)


# meta-analyse the species when only 2 larger cohorts are used 
# initialize an empty list to store the meta-analysis results for the species that are in all 2 cohorts
meta_results_list2 <- list()

# loop through each species 
for (i in 1:nrow(merged)) {
  
  # extract the species name and the relevant data for the current row
  mgs_id <- merged$mgs_id[i]
  estimate <- merged[i, c("estimate.simpler", "estimate.scapis")]
  se <- merged[i, c("std.error.simpler", "std.error.scapis")]
  ci_lower <- merged[i, c("ci_lower.simpler", "ci_lower.scapis")]
  indicator <- merged[i, c("meta_cond")]
  
  # select the species available for meta-analysis
  valid_data <- !is.na(estimate) & !is.na(se) & indicator == "meta_scapis_simpler" 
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
    meta_results_list2[[mgs_id]] <- data.frame(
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
meta_res2 <- do.call(rbind, meta_results_list2)
head(meta_res2)
rownames(meta_res2) <- NULL

# Calculate hazard ratio (HR) and 95% CI
meta_res2$hr.meta <- exp(meta_res2$estimate.meta)
meta_res2$ci_lower.meta <- exp(meta_res2$lci)  # Lower bound
meta_res2$ci_upper.meta <- exp(meta_res2$uci)  # Upper bound
head(meta_res2)

# join the list of species meta-analysed using 3 and using 2 cohorts 
meta_multi <- rbind(meta_res, meta_res2)

# calculate q value 
meta_multi$q.value.meta <- p.adjust(meta_multi$p.value.meta, method = "BH")


# merge with annotation table and prevalence information 
info <- import("~/01_Projects/01_Incident CVD/results/species_selection/scapis_metagenomics_mgs_annotations_v1.0.tsv")

res_ascvd_cacs <- merge(meta_multi, info, by = "mgs_id", all.x = TRUE)

# sort by p-value meta 
res_ascvd_cacs <- res_ascvd_cacs[order(res_ascvd_cacs$p.value.meta, decreasing = FALSE), ]
head(res_ascvd_cacs)

export(res_ascvd_cacs, "result/meta_ascvd_species_cacs_m1_20251118.tsv")
# export(res_ascvd_cacs, "result/meta_ascvd_species_cacs_m2_20251114.tsv")

# when results from individual cohorts are included 
# first remove the annotation information 
dput(names(info))
res_ascvd_cacs0 <- res_ascvd_cacs[c(1:14)]
res_ascvd_cacs1 <- merge(merged, res_ascvd_cacs0, by = "mgs_id", all = TRUE)
# merge
res_ascvd_cacs2 <- merge(res_ascvd_cacs1, info, by = "mgs_id", all.x = TRUE)

# sort by p-value meta 
res_ascvd_cacs2 <- res_ascvd_cacs2[order(res_ascvd_cacs2$p.value.meta, decreasing = FALSE), ]
head(res_ascvd_cacs2)

export(res_ascvd_cacs2, "result/meta_ascvd_species_cacs_m1_with_cohort_results_20251118.tsv")
# export(res_ascvd_cacs2, "result/meta_ascvd_species_cacs_m2_with_cohort_results_20251114.tsv")



### ---------------- for outcome IHD and IS only SCAPIS and SIMPLER results are available ---------------- ###

# ---- Outcome: IHD ---- # 
# 1) load results dataset
# model 1
x <- import("result/simpler_ihd_cacs_species_m1_20251106.tsv") # simpler
y <- import("result/scapis_result_ihd_cacs_species_m1_20251106.tsv") # scapis
colnames(y)[20] <- "prevalence"

# model 2
# x <- import("result/simpler_ihd_cacs_species_m2_20251106.tsv") # simpler
# y <- import("result/scapis_result_ihd_cacs_species_m2_20251106.tsv") # scapis
# colnames(y)[20] <- "prevalence"

# 2) merge 
# remove statistic, df, annotation, and prevalence information
x <- x[-c(4:5, 11:19)]
y <- y[-c(4:5, 11:19)]

cols <- c("estimate", "std.error", "p.value", "q_value", "hr",
          "ci_lower", "ci_upper", "prevalence")
namecol <- names(x)
names(x) <- ifelse(namecol %in% cols, paste0(namecol, ".simpler"), namecol)
names(y) <- ifelse(namecol %in% cols, paste0(namecol, ".scapis"), namecol)

# merge results from 2 cohorts 
merged <- merge(x, y, by = "mgs_id", all = TRUE)

# export this list for checking 
# export(merged, "C:/Users/kampe711/Downloads/ihd_metal_cacs_list.tsv")

# create indicator for which species will be meta-analysed
merged$to_meta2 <- with(merged, ifelse(prevalence.simpler >1.0 & prevalence.scapis >1.0, "yes", "no"))
table(merged$to_meta2, useNA = "always")

#   no  yes <NA> 
#   34   80    0


# 3) meta-analyse 

# initialize an empty list to store the meta-analysis results
meta_results_list <- list()

# loop through each species 
for (i in 1:nrow(merged)) {
  
  # extract the species name and the relevant data for the current row
  mgs_id <- merged$mgs_id[i]
  estimate <- merged[i, c("estimate.simpler", "estimate.scapis")]
  se <- merged[i, c("std.error.simpler", "std.error.scapis")]
  indicator <- merged[i, c("to_meta2")]
  
  # select the ones 
  valid_data <- !is.na(estimate) & !is.na(se) & indicator == "yes"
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
info <- import("data/scapis_metagenomics_mgs_annotations_v1.0.tsv")

res_ihd_cacs <- merge(meta_res, info, by = "mgs_id", all.x = TRUE)

# sort by p-value meta 
res_ihd_cacs <- res_ihd_cacs[order(res_ihd_cacs$p.value.meta, decreasing = FALSE), ]
head(res_ihd_cacs)

export(res_ihd_cacs, "result/meta_ihd_species_cacs_m1_20251118.tsv")
# export(res_ihd_cacs, "result/meta_ihd_species_cacs_m2_20251114.tsv")


# when results from individual cohorts are included 
res_ihd_cacs1 <- merge(merged, res_ihd_cacs, by = "mgs_id", all = TRUE)

# sort by p-value meta 
res_ihd_cacs1 <- res_ihd_cacs1[order(res_ihd_cacs1$p.value.meta, decreasing = FALSE), ]
head(res_ihd_cacs1)

export(res_ihd_cacs1, "result/meta_ihd_species_cacs_m1_with_cohort_results_20251118.tsv")
# export(res_ihd_cacs1, "result/meta_ihd_species_cacs_with_cohort_results_20251114.tsv")




# ---- Outcome: IS ---- #

# 1) load the result datasets 
# model 1
x <- import("result/simpler_is_cacs_species_m1_20251106.tsv") # simpler 
y <- import("result/scapis_result_is_cacs_species_m1_20251106.tsv") # scapis
colnames(y)[20] <- "prevalence"

# model 2
x <- import("result/simpler_is_cacs_species_m2_20251106.tsv") # simpler
y <- import("result/scapis_result_is_cacs_species_m2_20251106.tsv") # scapis
colnames(y)[20] <- "prevalence"


# 2) merge 
# remove statistic, df, annotation 
x <- x[-c(4:5, 11:19)]
y <- y[-c(4:5, 11:19)]

cols <- c("estimate", "std.error", "p.value", "q_value", "hr",
          "ci_lower", "ci_upper", "prevalence")
namecol <- names(x)
names(x) <- ifelse(namecol %in% cols, paste0(namecol, ".simpler"), namecol)
names(y) <- ifelse(namecol %in% cols, paste0(namecol, ".scapis"), namecol)

# merge results from 2 cohorts 
merged <- merge(x, y, by = "mgs_id", all = TRUE)



# create indicator for which species will be meta-analysed
merged$to_meta2 <- with(merged, ifelse(prevalence.simpler >1.5 & prevalence.scapis >1.5, "yes", "no"))
table(merged$to_meta2, useNA = "always")

#   no  yes <NA> 
#   39   75    0 


# 3) meta-analyse 
# initialize an empty list to store the meta-analysis results
meta_results_list <- list()

# loop through each species 
for (i in 1:nrow(merged)) {
  
  # extract the species name and the relevant data for the current row
  mgs_id <- merged$mgs_id[i]
  estimate <- merged[i, c("estimate.simpler", "estimate.scapis")]
  se <- merged[i, c("std.error.simpler", "std.error.scapis")]
  indicator <- merged[i, c("to_meta2")]
  
  # select the ones 
  valid_data <- !is.na(estimate) & !is.na(se) & indicator == "yes"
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
info <- import("data/scapis_metagenomics_mgs_annotations_v1.0.tsv")

res_is_cacs <- merge(meta_res, info, by = "mgs_id", all.x = TRUE)

# sort by p-value meta 
res_is_cacs <- res_is_cacs[order(res_is_cacs$p.value.meta, decreasing = FALSE), ]
head(res_is_cacs)

# export(res_is_cacs, "result/meta_is_species_cacs_m2_20251118.tsv")
export(res_is_cacs, "result/meta_is_species_cacs_m1_20251118.tsv")

# when results from individual cohorts are included 
res_is_cacs1 <- merge(merged, res_is_cacs, by = "mgs_id", all = TRUE)

# sort by p-value meta 
res_is_cacs1 <- res_is_cacs1[order(res_is_cacs1$p.value.meta, decreasing = FALSE), ]
head(res_is_cacs1)

export(res_is_cacs1, "result/meta_is_species_cacs_m2_with_cohort_results_20251118.tsv")
export(res_is_cacs1, "result/meta_is_species_cacs_m1_with_cohort_results_20251118.tsv")

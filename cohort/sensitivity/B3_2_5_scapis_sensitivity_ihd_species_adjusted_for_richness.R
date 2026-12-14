## ------------------------- SENSITIVITY ANALYSIS: ADDITIONALLY ADJUSTING FOR RICHNESS  ------------------------- ##
# OUTCOME: IHD
# COHORT: SCAPIS
# ONLY THE IHD SPECIES

library(rio)
library(mice)
library(survival)
library(dplyr)
library(BiocParallel)


# load multiply-imputed dataset for the outcome 
# IHD
data <- import("data/scapis_ihd_mi.rds")
# load annotation table 
anno <- import("data/scapis_metagenomics_mgs_annotations_v1.0.tsv") 
# load prevalence table
prev <- import("data/scapis_prevalence_species.tsv")



# load data
b <- import("data/scapis_mi_ihd_age_set.tsv")

# check
# table(b$status, useNA = "ifany")
#    0    1 
# 9317  229 


################################ Exposure: 30% prevalence species ################################

# load all species dataset (>= 30% prevalence)
sp <- import("data/scapis_species_30p_allcohorts_log2.tsv")

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)

# run 
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ species + birthloc + strata(sex, plate) + smoke + edu + pa + energi_kcal + alcohol_g + adj_carb + adj_pufa + adj_safa + adj_fiber + cvdmed + prev_dm_comb + ppi_use_combined + richness))
  coef <- summary(pool(fit))[1, -1]
  data.frame(species = x, coef)
}, BPPARAM = MulticoreParam(16))
res <- do.call(rbind, res)

# obtain q value
res$q_value <- p.adjust(res$p.value, method = "BH")
# Calculate hazard ratio (HR) and 95% CI
res$hr <- exp(res$estimate)
res$ci_lower <- exp(res$estimate - (1.96 * res$std.error))  # Lower bound
res$ci_upper <- exp(res$estimate + (1.96 * res$std.error))  # Upper bound


## merging with annotation and prevalence table
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by q-value
asv1 <- asv1[order(asv1$q_value, decreasing = FALSE), ]
head(asv1)

export(asv1, "result/scapis_result_ihd_30p_species_adj_richness_20260427.tsv")



################################ Exposure: CACS species ################################
# CACS species not included in the 30% prevalent list

# load species datasets 
sp <- import("data/scapis_species_cacs_log2.tsv")

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)

# run 
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ species + birthloc + strata(sex, plate) + smoke + edu + pa + energi_kcal + alcohol_g + adj_carb + adj_pufa + adj_safa + adj_fiber + cvdmed + prev_dm_comb + ppi_use_combined + richness))
  coef <- summary(pool(fit))[1, -1]
  data.frame(species = x, coef)
}, BPPARAM = MulticoreParam(16))
res <- do.call(rbind, res)

# obtain q value
res$q_value <- p.adjust(res$p.value, method = "BH")
# Calculate hazard ratio (HR) and 95% CI
res$hr <- exp(res$estimate)
res$ci_lower <- exp(res$estimate - (1.96 * res$std.error))  # Lower bound
res$ci_upper <- exp(res$estimate + (1.96 * res$std.error))  # Upper bound


## merging with annotation and prevalence table
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by q-value
asv1 <- asv1[order(asv1$q_value, decreasing = FALSE), ]
head(asv1)


export(asv1, "result/scapis_result_ihd_cacs_species_adj_richness_20250325.tsv.tsv")





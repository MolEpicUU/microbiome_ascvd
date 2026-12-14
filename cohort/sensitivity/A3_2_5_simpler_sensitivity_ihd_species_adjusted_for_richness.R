## ------------------------- SENSITIVITY ANALYSES 5: ADDITIONALLY ADJUSTING FOR RICHNESS  ------------------------- ##
# OUTCOME: IHD
# SIMPLER


library(rio)
library(mice)
library(survival)
library(dplyr)
library(BiocParallel)


# load multiply-imputed dataset for the outcome 
# IHD
data <- import("data/simpler_ihd_mi.rds")
# load annotation table 
anno <- import("data/simpler_metagenomics_mgs_annotations_v2.0.tsv") 
# load prevalence table
prev <- import("data/simpler_prevalence_table_4677_species.tsv")

################################ Exposure: 30% prevalence species ################################

# load all species dataset (>= 30% prevalence)
sp <- import("data/simpler_species_30p_allcohorts_log2.tsv")

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)

# run 
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ species + birthloc + strata(sex, plate) + smoke + edu + walk + energytot + alc_gr + carb_en + pufa_en + safa_en + fiber_en + cvdmed + prev_dm_comb + ppi_use18 + richness))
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

# prepare results for output table 

colnames(res)[1] <- "mgs_id"
## merge with annotation table 
asv <- merge(res, anno, by = "mgs_id")
## merge with prevalence table
prev1 <- prev[c("mgs_id", "prevalence")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by q-value
asv1 <- asv1[order(asv1$q_value, decreasing = FALSE), ]
head(asv1)


# export as output table in tsv
export(asv1, "result/simpler_result_ihd_30p_species_sens_adj_richness_20260427.tsv")




################################ Exposure: CACS species ################################
# CACS species not included in the 30% prevalent list

# load species datasets 
sp <- import("data/simpler_species_cacs_log2.tsv")

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)

# run 
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ species + birthloc + strata(sex, plate) + smoke + edu + walk + energytot + alc_gr + carb_en + pufa_en + safa_en + fiber_en + cvdmed + prev_dm_comb + ppi_use18 + richness))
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

colnames(res)[1] <- "mgs_id"
## merge with annotation table 
asv <- merge(res, anno, by = "mgs_id")
## merge with prevalence table
prev1 <- prev[c("mgs_id", "prevalence")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by q-value
asv1 <- asv1[order(asv1$q_value, decreasing = FALSE), ]
head(asv1)

export(asv1, "result/simpler_result_ihd_cacs_species_sens_adj_richness_20260427.tsv")


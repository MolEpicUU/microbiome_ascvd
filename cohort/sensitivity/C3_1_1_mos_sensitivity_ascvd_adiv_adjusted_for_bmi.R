## ------------------------- SENSITIVITY ANALYSES 1: ADDITIONALLY ADJUSTING FOR BMI  ------------------------- ##
# OUTCOME: ASCVD
# EXPOSURE: ALPHA DIVERSITY, 30% PREVALENCE SPECIES, CACS SPECIES 
# COHORT: MOS 

library(rio)
library(mice)
library(survival)
library(dplyr)
library(BiocParallel)


# load multiply-imputed dataset for the outcome 
data <- readRDS("/home/kamalita/ds/mos_ascvd_mi.rds")

## load annotation table 
anno <- import("/proj/sens2019512/MOS/Metagenomics/mos_metagenomics_mgs_annotations_v1.0.tsv") 
# load prevalence table
prev <- import("/proj/nobackup/sens2019512/wharf/kamalita/kamalita-sens2019512/prevalence_species_in_cohorts/mos_prevalence_species.tsv")



################################ for exposure alpha diversity ################################# 
# load dataset 
a <- import("/home/kamalita/ds/mos_mi_ascvd_age_set.tsv")

table(a$status, useNA = "ifany")
#    0    1 
# 2154   31 

# prepare alpha diversity data to analyse per 1 SD 
adiv <- a[c("shannon", "invsimpson", "richness")]
sd(adiv$shannon) # 0.43
sd(adiv$invsimpson) # 12.97976
sd(adiv$richness) # 87.63

adiv$shannonsd <- (adiv$shannon - mean(adiv$shannon))/sd(adiv$shannon)
adiv$invsimpsonsd <- (adiv$invsimpson - mean(adiv$invsimpson))/sd(adiv$invsimpson)
adiv$richsd <- (adiv$richness - mean(adiv$richness))/sd(adiv$richness)
adiv1 <- adiv[c("shannonsd", "invsimpsonsd", "richsd")]
adiv1 <- as.matrix(adiv1)


# run analysis 
res <- bplapply(colnames(adiv1), function(x) {
  adiv1 <- adiv1[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ adiv1 + birthloc + strata(sex, plate) + frailty(family) + smoke + edu + pa + energi_kcal + alcohol_g + adj_carb + adj_pufa + adj_safa + adj_fiber + cvdmed + prev_dm_comb + ppi + bmi))
  coef <- summary(pool(fit))[1, -1]
  data.frame(adiv1 = x, coef)
}, BPPARAM = MulticoreParam(16))
res <- do.call(rbind, res)
# obtain q value
res$q_value <- p.adjust(res$p.value, method = "BH")
# Calculate hazard ratio (HR) and 95% CI
res$hr <- exp(res$estimate)
res$ci_lower <- exp(res$estimate - (1.96 * res$std.error))  # Lower bound
res$ci_upper <- exp(res$estimate + (1.96 * res$std.error))  # Upper bound

head(res)

export(res, "/proj/nobackup/sens2019512/wharf/kamalita/kamalita-sens2019512/mos_result_ascvd_alphadiv_sens_bmi_20251128.tsv")



################################ Exposure: 30% prevalence species ################################

# load species datasets 
# all species dataset (>= 30% prevalence)
sp <- import("/home/kamalita/ds/mos_species_30p_allcohorts_log2.tsv")

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)

# run analysis 
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ species + birthloc + strata(sex, plate) + frailty(family) + smoke + edu + pa + energi_kcal + alcohol_g + adj_carb + adj_pufa + adj_safa + adj_fiber + cvdmed + prev_dm_comb + ppi + bmi))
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

## merging
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_mos")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by q-value
asv1 <- asv1[order(asv1$q_value, decreasing = FALSE), ]
head(asv1)

# export as output table in tsv
export(asv1, "/proj/nobackup/sens2019512/wharf/kamalita/kamalita-sens2019512/mos_result_ascvd_30p_species_sens_bmi_20251128.tsv")


################################ Exposure: CACS species not in the 30% prevalence set ################################

# load species datasets 
# cacs species dataset ( only those with <30% prevalence)
sp <- import("/home/kamalita/ds/mos_species_cacs_log2.tsv")

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)

# run
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ species + birthloc + strata(sex, plate) + frailty(family) + smoke + edu + pa + energi_kcal + alcohol_g + adj_carb + adj_pufa + adj_safa + adj_fiber + cvdmed + prev_dm_comb + ppi + bmi))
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

## merging with annotation table and prevalence information
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_mos")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by q-value
asv1 <- asv1[order(asv1$q_value, decreasing = FALSE), ]
head(asv1)

# export as output table in tsv
export(asv1, "/proj/nobackup/sens2019512/wharf/kamalita/kamalita-sens2019512/mos_result_ascvd_cacs_species_sens_bmi_20251128.tsv")

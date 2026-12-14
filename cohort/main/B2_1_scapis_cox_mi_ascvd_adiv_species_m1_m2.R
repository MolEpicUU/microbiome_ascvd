## COX REGRESSIONS ON MULTIPLE IMPUTED DATASETS ## 
## OUTCOME: TOTAL ASCVD ## 
## EXPOSURE: ALPHA DIVERSITY, CACS SPECIES, >= 30% PREVALENCE SPECIES ## 
## SCAPIS 

library(rio)
library(mice)
library(survival)
library(dplyr)
library(BiocParallel)


# ----------------- setting up ----------------- #

# load dataset with missing data 
a <- import("/home/kamalita/ds/scapis_mi_ascvd_age_set.tsv")
# dput(names(a))

# setup before running MI step 
# create indicator variable for non-missing values in ibd
a$ibd_nomiss <- ifelse(is.na(a$ibd), 0, 1)
table(a$ibd_nomiss, a$ibd, useNA = "ifany")
# str(a)
a$richness <- as.numeric(a$richness)
a$status <- as.numeric(a$status)

# set the cat var as factors 
cols <- c("sex", "site", "birthloc", "pa", "smoke", "edu", "abx_use6",  "ppi_use_combined", 
          "ibd", "prev_dm_comb", "cvdmed", "plate", "diab_med")
a[cols] <- lapply(a[cols], as.factor)
str(a)
a <- a[, -1]



# ----------------- multiple imputation: set up ----------------- #

# set up predictor matrix for MI
zm <- mice(a, maxit = 0)
predzm <- zm$predictorMatrix
predzm
# set some variables not to be used as predictors
predzm[, c("plate", "haz_ascvd", "ageend", "ibd_nomiss")] <- 0

# MI step
data <- mice(a, m = 10, predictorMatrix = predzm, method = "pmm", maxit = 5, seed = 37965)


# save the multiply imputed dataset 
saveRDS(data, "scapis_ascvd_mi.rds")



################################ for exposure alpha diversity ################################# 

# prepare alpha diversity data to analyse per 1 SD 
adiv <- a[c("shannon", "invsimpson", "richness")]
sd(adiv$shannon) # 0.42
sd(adiv$invsimpson) # 14.11
sd(adiv$richness) # 91.23

adiv$shannonsd <- (adiv$shannon - mean(adiv$shannon))/sd(adiv$shannon)
adiv$invsimpsonsd <- (adiv$invsimpson - mean(adiv$invsimpson))/sd(adiv$invsimpson)
adiv$richsd <- (adiv$richness - mean(adiv$richness))/sd(adiv$richness)
# for HR per 100 species
adiv$rich100 <- adiv$richness/100

adiv1 <- adiv[c("shannonsd", "invsimpsonsd", "richsd")]
# adiv1 <- adiv[c("shannonsd", "invsimpsonsd", "rich100")]
adiv1 <- as.matrix(adiv1)


#--------------------------- multiple imputation: analyze and pooling step ---------------------------#
data <- readRDS("scapis_ascvd_mi.rds")

# Model 1

res <- bplapply(colnames(adiv1), function(x) {
  adiv1 <- adiv1[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ adiv1 + birthloc + strata(sex, plate)))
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
export(res, "scapis_result_ascvd_alphadiv_m1_20251026.tsv")
export(res, "scapis_result_ascvd_alphadiv_m1_20260703_richness_per100.tsv")


# Model 2 (fully adjusted model)
res <- bplapply(colnames(adiv1), function(x) {
  adiv1 <- adiv1[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ adiv1 + birthloc + strata(sex, plate) + smoke + edu + pa + energi_kcal + alcohol_g + adj_carb + adj_pufa + adj_safa + adj_fiber + cvdmed + prev_dm_comb + ppi_use_combined))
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

export(res, "scapis_result_ascvd_alphadiv_m2_20251026.tsv")
export(res, "scapis_result_ascvd_alphadiv_m2_20260703_richness_per100.tsv")



################################ Exposure: 30% prevalence species ################################

# load the multiply-imputed dataset
data <- readRDS("scapis_ascvd_mi.rds")

# load species datasets 
# all species dataset (>= 30% prevalence)
sp <- import("scapis_species_30p_allcohorts_log2.tsv")

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)


#--------------------------- multiple imputation: analyze and pooling step ---------------------------#

# Model 1
time1 <- Sys.time()
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ species + birthloc + strata(sex, plate)))
  coef <- summary(pool(fit))[1, -1]
  data.frame(species = x, coef)
}, BPPARAM = MulticoreParam(16))
res <- do.call(rbind, res)
time2 <- Sys.time()
as.numeric(time2 - time1)


# obtain q value
res$q_value <- p.adjust(res$p.value, method = "BH")
# Calculate hazard ratio (HR) and 95% CI
res$hr <- exp(res$estimate)
res$ci_lower <- exp(res$estimate - (1.96 * res$std.error))  # Lower bound
res$ci_upper <- exp(res$estimate + (1.96 * res$std.error))  # Upper bound

# prepare results for output
## load annotation table 
anno <- import("/proj/sens2019512/SCAPIS/Gutsy/Metagenomics/Processed/scapis_metagenomics_mgs_annotations_v1.0.tsv") 
# load prevalence table
prev <- import("/proj/nobackup/sens2019512/wharf/kamalita/kamalita-sens2019512/prevalence_species_in_cohorts/scapis_prevalence_species.tsv")

## merging
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by q-value
asv1 <- asv1[order(asv1$q_value, decreasing = FALSE), ]
head(asv1)

# export as output table in tsv
export(asv1, "scapis_result_ascvd_30p_species_m1_20251026.tsv")


#---

# Model 2: fully adjusted model
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ species + birthloc + strata(sex, plate) + smoke + edu + pa + energi_kcal + alcohol_g + adj_carb + adj_pufa + adj_safa + adj_fiber + cvdmed + prev_dm_comb + ppi_use_combined))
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

export(asv1, "scapis_result_ascvd_30p_species_m2_20251026.tsv")


################################ Exposure: CACS species ################################

# load the multiply-imputed dataset
data <- readRDS("scapis_ascvd_mi.rds")

# load species datasets 
# cacs species 
sp <- import("scapis_species_cacs_log2.tsv")


# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)


#--------------------------- multiple imputation: analyze and pooling step ---------------------------#

# Model 1

res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ species + birthloc + strata(sex, plate)))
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

# prepare results for output
## load annotation table 
anno <- import("/proj/sens2019512/SCAPIS/Gutsy/Metagenomics/Processed/scapis_metagenomics_mgs_annotations_v1.0.tsv") 
# load prevalence table
prev <- import("/proj/nobackup/sens2019512/wharf/kamalita/kamalita-sens2019512/prevalence_species_in_cohorts/scapis_prevalence_species.tsv")

## merging
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by q-value
asv1 <- asv1[order(asv1$q_value, decreasing = FALSE), ]
head(asv1)

# export as output table in tsv
export(asv1, "scapis_result_ascvd_cacs_species_m1_20251106.tsv")


#---

# Model 2: fully adjusted model
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ species + birthloc + strata(sex, plate) + smoke + edu + pa + energi_kcal + alcohol_g + adj_carb + adj_pufa + adj_safa + adj_fiber + cvdmed + prev_dm_comb + ppi_use_combined))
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

export(asv1, "scapis_result_ascvd_cacs_species_m2_20251106.tsv")



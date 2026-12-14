## COX REGRESSIONS ON MULTIPLE IMPUTED DATASETS ## 
## MOS

library(rio)
library(mice)
library(survival)
library(dplyr)
library(BiocParallel)

# ----------------- setting up ----------------- #

# load dataset with missing data 
a <- import("data/mos_mi_ascvd_age_set.tsv")

# create indicator variable for non-missing values in ibd and set vars to num
a$ibd_nomiss <- ifelse(is.na(a$ibd), 0, 1)
table(a$ibd_nomiss, a$ibd, useNA = "ifany")
a$richness <- as.numeric(a$richness)
a$status <- as.numeric(a$status)


cols <- c("sex", "birthloc", "pa", "smoke", "edu", "abx6",  "ppi", 
          "ibd", "prev_dm_comb", "cvdmed", "plate", "diab_med", "family", "B")
a[cols] <- lapply(a[cols], as.factor)
a <- a[, -1]


# ----------------- multiple imputation: set up ----------------- #

# set up predictor matrix for MI
zm <- mice(a, maxit = 0)
predzm <- zm$predictorMatrix
predzm
# based on test some variables were not used as predictors

# set some variables not to be used as predictors
predzm[, c("plate", "ageend", "haz_ascvd", "family", "ibd_nomiss")] <- 0

# MI step
data <- mice(a, m = 10, predictorMatrix = predzm, method = "pmm", maxit = 5, seed = 141089)

# save the multiply imputed dataset 
saveRDS(data, "data/mos_ascvd_mi.rds")


################################ for exposure alpha diversity ################################# 

# prepare alpha diversity data to analyse per 1 SD 

adiv <- a[c("shannon", "invsimpson", "richness")]

adiv$shannonsd <- (adiv$shannon - mean(adiv$shannon))/sd(adiv$shannon)
adiv$invsimpsonsd <- (adiv$invsimpson - mean(adiv$invsimpson))/sd(adiv$invsimpson)
adiv$richsd <- (adiv$richness - mean(adiv$richness))/sd(adiv$richness)
adiv1 <- adiv[c("shannonsd", "invsimpsonsd", "richsd")]
adiv1 <- as.matrix(adiv1)

# richness analysed per 100 increase
adiv$shannonsd <- (adiv$shannon - mean(adiv$shannon))/sd(adiv$shannon)
adiv$invsimpsonsd <- (adiv$invsimpson - mean(adiv$invsimpson))/sd(adiv$invsimpson)
adiv$rich100 <- (adiv$richness/100)
adiv1 <- adiv[c("shannonsd", "invsimpsonsd", "rich100")]
adiv1 <- as.matrix(adiv1)



#--------------------------- multiple imputation: analyze and pooling step ---------------------------#

# model 1 

res <- bplapply(colnames(adiv1), function(x) {
  adiv1 <- adiv1[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ adiv1 + birthloc + strata(sex, plate) + frailty(family)))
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

export(res, "result/mos_result_ascvd_alphadiv_m1_20260715_richness_per100.tsv")
# export(res, "result/mos_result_ascvd_alphadiv_m1_20251029.tsv")


# model 2 (fully adjusted model)

res <- bplapply(colnames(adiv1), function(x) {
  adiv1 <- adiv1[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ adiv1 + birthloc + strata(sex, plate) + frailty(family) + smoke + edu + pa + energi_kcal + alcohol_g + adj_carb + adj_pufa + adj_safa + adj_fiber + cvdmed + prev_dm_comb + ppi))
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

export(res, "result/mos_result_ascvd_alphadiv_m2_20260715_richness_per100.tsv")
# export(res, "result/mos_result_ascvd_alphadiv_m2_20251029.tsv")



################################ Exposure: 30% prevalence species ################################

# load the multiply-imputed dataset
data <- readRDS("data/mos_ascvd_mi.rds")

# load species datasets 
# all species dataset (>= 30% prevalence)
sp <- import("data/mos_species_30p_allcohorts_log2.tsv")

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)


#--------------------------- multiple imputation: analyze and pooling step ---------------------------#

# model 1
# time1 <- Sys.time()
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ species + birthloc + strata(sex, plate) + frailty(family)))
  coef <- summary(pool(fit))[1, -1]
  data.frame(species = x, coef)
}, BPPARAM = MulticoreParam(16))
res <- do.call(rbind, res)
# time2 <- Sys.time()
# as.numeric(time2 - time1)
# 23.4 sec

# obtain q value
res$q_value <- p.adjust(res$p.value, method = "BH")
# Calculate hazard ratio (HR) and 95% CI
res$hr <- exp(res$estimate)
res$ci_lower <- exp(res$estimate - (1.96 * res$std.error))  # Lower bound
res$ci_upper <- exp(res$estimate + (1.96 * res$std.error))  # Upper bound

# prepare results for output
## load annotation table 
anno <- import("data/mos_metagenomics_mgs_annotations_v1.0.tsv") 
# load prevalence table
prev <- import("data/mos_prevalence_species.tsv")

## merging
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_mos")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by q-value
asv1 <- asv1[order(asv1$q_value, decreasing = FALSE), ]
head(asv1)

# export as output table in tsv
export(asv1, "result/mos_result_ascvd_30p_species_m1_20251106.tsv")


# model 2 (fully adjusted model)

res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ species + birthloc + strata(sex, plate) + frailty(family) + smoke + edu + pa + energi_kcal + alcohol_g + adj_carb + adj_pufa + adj_safa + adj_fiber + cvdmed + prev_dm_comb + ppi))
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
export(asv1, "result/mos_result_ascvd_30p_species_m2_20251029.tsv")


################################ Exposure: CACS species not in the 30% prevalence set ################################

# load the multiply-imputed dataset
data <- readRDS("data/mos_ascvd_mi.rds")

# load species datasets 
# cacs species dataset ( only those with <30% prevalence)
sp <- import("data/mos_species_cacs_log2.tsv")

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)


#--------------------------- multiple imputation: analyze and pooling step ---------------------------#

# model 1

res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ species + birthloc + strata(sex, plate) + frailty(family)))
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
export(asv1, "result/mos_result_ascvd_cacs_species_m1_20251106.tsv")


# model 2 (fully adjusted model)

res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ species + birthloc + strata(sex, plate) + frailty(family) + smoke + edu + pa + energi_kcal + alcohol_g + adj_carb + adj_pufa + adj_safa + adj_fiber + cvdmed + prev_dm_comb + ppi))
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
export(asv1, "result/mos_result_ascvd_cacs_species_m2_20251106.tsv")

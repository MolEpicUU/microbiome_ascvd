## COX REGRESSIONS ON MULTIPLE IMPUTED DATASETS ## 
## OUTCOME: TOTAL ASCVD ## 
## EXPOSURE: ALPHA DIVERSITY, CACS SPECIES, >= 30% PREVALENCE SPECIES ## 
## SIMPLER


library(rio)
library(mice)
library(survival)
library(dplyr)
library(BiocParallel)

# ----------------- setting up ----------------- #


# load dataset with missing data 
a <- import("data/simpler_mi_ascvd_age_set.tsv")

# some setup before running MI step 
# create indicator variable for non-missing values in ibd
a$bmi_nomiss <- ifelse(is.na(a$bmi), 0, 1)
table(a$bmi_nomiss, useNA = "ifany")
# str(a)
a$richness <- as.numeric(a$richness)
a$status <- as.numeric(a$status)


dput(names(a))
cols <- c("sex", "cycle", "birthloc", "walk", "smoke", "edu", "abx6",  "ppi_use18", 
          "diag_ibd", "prev_dm_comb", "cvdmed", "plate")
a[cols] <- lapply(a[cols], as.factor)
a <- a[, -1]


# ----------------- multiple imputation: set up ----------------- #

# set up predictor matrix for MI
zm <- mice(a, maxit = 0)
predzm <- zm$predictorMatrix
predzm
predzm[, c("plate", "time", "ageend", "bmi_nomiss")] <- 0


# MI step
data <- mice(a, m = 10, predictorMatrix = predzm, method = "pmm", maxit = 5, seed = 98761)

# save the multiply imputed dataset 
saveRDS(data, "data/simpler_ascvd_mi.rds")



################################ for exposure alpha diversity ################################# 

# prepare alpha diversity data 
adiv <- a[c("shannon", "invsimpson", "richness")]

adiv$shannonsd <- (adiv$shannon - mean(adiv$shannon))/sd(adiv$shannon)
adiv$invsimpsonsd <- (adiv$invsimpson - mean(adiv$invsimpson))/sd(adiv$invsimpson)
adiv$richsd <- (adiv$richness - mean(adiv$richness))/sd(adiv$richness)
adiv1 <- adiv[c("shannonsd", "invsimpsonsd", "richsd")]
adiv1 <- as.matrix(adiv1)

# richness per 100 unit increase
adiv$shannonsd <- (adiv$shannon - mean(adiv$shannon))/sd(adiv$shannon)
adiv$invsimpsonsd <- (adiv$invsimpson - mean(adiv$invsimpson))/sd(adiv$invsimpson)
adiv$rich100 <- (adiv$richness/100)
adiv1 <- adiv[c("shannonsd", "invsimpsonsd", "rich100")]
adiv1 <- as.matrix(adiv1)


#--------------------------- multiple imputation: analyze and pooling step ---------------------------#

# model 1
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
# model 1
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
export(res, "result/simpler_result_ascvd_alphadiv_m1_20260714_richness_per100.tsv")
# export(res, "result/simpler_result_ascvd_alphadiv_m1_20251027.tsv")



# model 2 (fully adjusted model)
res <- bplapply(colnames(adiv1), function(x) {
  adiv1 <- adiv1[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ adiv1 + birthloc + strata(sex, plate) + smoke + edu + walk + energytot + alc_gr + carb_en + pufa_en + safa_en + fiber_en + cvdmed + prev_dm_comb + ppi_use18))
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

export(res, "result/simpler_result_ascvd_alphadiv_m2_20260714_richness_per100.tsv")
# export(res, "result/simpler_result_ascvd_alphadiv_m2_20251027.tsv")



################################ Exposure: 30% prevalence species ################################


# load species datasets 
# all species dataset (>= 30% prevalence)
sp <- import("data/simpler_species_30p_allcohorts_log2.tsv")

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)

#--------------------------- multiple imputation: analyze and pooling step ---------------------------#

# load the multiply-imputed dataset if not done yet
data <- readRDS("data/simpler_ascvd_mi.rds")

# model 1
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

colnames(res)[1] <- "mgs_id"

# prepare for output table 
# load annotation table 
anno <- import("data/simpler_metagenomics_mgs_annotations_v2.0.tsv") 
# load prevalence table
prev <- import("data/simpler_prevalence_table_4677_species.tsv")

## merge with annotation table 
asv <- merge(res, anno, by = "mgs_id")
## merge with prevalence table
prev1 <- prev[c("mgs_id", "prevalence")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by q-value
asv1 <- asv1[order(asv1$q_value, decreasing = FALSE), ]
head(asv1)


# export as output table in tsv
export(asv1, "result/simpler_ascvd_30p_species_m1_20251027.tsv")


# model 2 (fully adjusted model)

res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ species + birthloc + strata(sex, plate) + smoke + edu + walk + energytot + alc_gr + carb_en + pufa_en + safa_en + fiber_en + cvdmed + prev_dm_comb + ppi_use18))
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
export(asv1, "result/simpler_ascvd_30p_species_m2_20251027.tsv")



################################ Exposure: cacs species not in the 30% prevalence set ################################

# load species datasets 
# cacs species dataset (not in >30% prevalence)
sp <- import("data/simpler_species_cacs_log2.tsv")

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)

#--------------------------- multiple imputation: analyze and pooling step ---------------------------#

# load the multiply-imputed dataset if not done yet
data <- readRDS("data/simpler_ascvd_mi.rds")

# model 1
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ species + birthloc + strata(sex, plate)))
  coef <- summary(pool(fit))[1, -1]
  data.frame(species = x, coef)
}, BPPARAM = MulticoreParam(16))
res <- do.call(rbind, res)

# obtain q value
res$q_value <- p.adjust(res$p.value, method = "BH")

# calculate hazard ratio (HR) and 95% CI
res$hr <- exp(res$estimate)
res$ci_lower <- exp(res$estimate - (1.96 * res$std.error))  # Lower bound
res$ci_upper <- exp(res$estimate + (1.96 * res$std.error))  # Upper bound

# prepare for output table 
# load annotation table 
anno <- import("data/simpler_metagenomics_mgs_annotations_v2.0.tsv") 
# load prevalence table
prev <- import("data/simpler_prevalence_table_4677_species.tsv")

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
export(asv1, "result/simpler_ascvd_cacs_species_m1_20251106.tsv")


# model 2 (fully adjusted model)

res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ species + birthloc + strata(sex, plate) + smoke + edu + walk + energytot + alc_gr + carb_en + pufa_en + safa_en + fiber_en + cvdmed + prev_dm_comb + ppi_use18))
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
export(asv1, "result/simpler_ascvd_cacs_species_m2_20251106.tsv")


#---- main analysis ends here --- #  









## ALPHA DIVERSITY AND OUTCOMES: ISCHEMIC STROKE ## 
## COX REGRESSIONS ON MULTIPLE IMPUTED DATASETS ## 
## SCAPIS 

library(rio)
library(mice)
library(survival)
library(dplyr)
library(BiocParallel)

# ----------------- setting up ----------------- #

# load dataset with missing data 
c <- import("data/scapis_mi_is_age_set.tsv")

# setup before running MI step 
# create indicator variable for non-missing values in ibd
c$ibd_nomiss <- ifelse(is.na(c$ibd), 0, 1)
table(c$ibd_nomiss, c$ibd, useNA = "ifany")
c$richness <- as.numeric(c$richness)
c$status <- as.numeric(c$status)


# set the cat var as factors 
cols <- c("sex", "site", "birthloc", "pa", "smoke", "edu", "abx_use6",  "ppi_use_combined", 
          "ibd", "prev_dm_comb", "cvdmed", "plate", "diab_med")
c[cols] <- lapply(c[cols], as.factor)
c$scapis_id <- NULL


# ----------------- multiple imputation: set up ----------------- #

# set up predictor matrix for MI
ym <- mice(c, maxit = 0)
predym <- ym$predictorMatrix
predym
# some variables are not used as predictors
predym[, c("plate", "haz_is", "ageend", "ibd_nomiss")] <- 0
# predym


# MI step
data <- mice(c, m = 10, predictorMatrix = predym, method = "pmm", maxit = 5, seed = 37965)

# save the multiply imputed dataset as mids object 
saveRDS(data, "data/scapis_is_mi.rds")


################################ for exposure alpha diversity ################################# 

# prepare alpha diversity data 
adiv <- c[c("shannon", "invsimpson", "richness")]

# how much is 1 SD for each alpha diversity measure? 
sd(adiv$shannon) # 0.42
sd(adiv$invsimpson) # 14.11
sd(adiv$richness) # 91.23

# for when richness is estimated per 1 SD species increase
adiv$shannonsd <- (adiv$shannon - mean(adiv$shannon))/sd(adiv$shannon)
adiv$invsimpsonsd <- (adiv$invsimpson - mean(adiv$invsimpson))/sd(adiv$invsimpson)
adiv$richsd <- (adiv$richness - mean(adiv$richness))/sd(adiv$richness)
adiv1 <- adiv[c("shannonsd", "invsimpsonsd", "richsd")]
adiv1 <- as.matrix(adiv1)

## for when richness is estimated per 100 species increase
# adiv$shannonsd <- (adiv$shannon - mean(adiv$shannon))/sd(adiv$shannon)
# adiv$invsimpsonsd <- (adiv$invsimpson - mean(adiv$invsimpson))/sd(adiv$invsimpson)
# adiv$rich100 <- (adiv$richness/100)
# adiv1 <- adiv[c("shannonsd", "invsimpsonsd", "rich100")]
# adiv1 <- as.matrix(adiv1)




#--------------------------- multiple imputation: analyze and pooling step ---------------------------#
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

# result file export
# export(res, "result/scapis_is_alphadiv_m1_20260716_richness_per100.tsv")
export(res, "result/scapis_is_alphadiv_m1_20251026.tsv")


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

# result file export
export(res, "result/scapis_is_alphadiv_m2_20260716_richness_per100.tsv")
# export(res, "result/scapis_is_alphadiv_m2_20251026.tsv")



################################ exposure species 30% prevalence ################################


# load the multiply-imputed dataset
data <- readRDS("data/scapis_is_mi.rds")

# load species datasets 

# all species dataset (>= 30% prevalence)
sp <- import("data/scapis_species_30p_allcohorts_log2.tsv")

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)

#--------------------------- multiple imputation: analyze and pooling step ---------------------------#

# Model 1

# time1 <- Sys.time()
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ species + birthloc + strata(sex, plate)))
  coef <- summary(pool(fit))[1, -1]
  data.frame(species = x, coef)
}, BPPARAM = MulticoreParam(16))
res <- do.call(rbind, res)
# time2 <- Sys.time()
# as.numeric(time2 - time1)

# obtain q value
res$q_value <- p.adjust(res$p.value, method = "BH")
# Calculate hazard ratio (HR) and 95% CI
res$hr <- exp(res$estimate)
res$ci_lower <- exp(res$estimate - (1.96 * res$std.error))  # Lower bound
res$ci_upper <- exp(res$estimate + (1.96 * res$std.error))  # Upper bound
head(res)

# prepare results for output
## load annotation table 
anno <- import("/proj/sens2019512/SCAPIS/Gutsy/Metagenomics/Processed/scapis_metagenomics_mgs_annotations_v1.0.tsv") 
# load prevalence table
prev <- import("data/scapis_prevalence_species.tsv")

## merging
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by q-value
asv1 <- asv1[order(asv1$q_value, decreasing = FALSE), ]
head(asv1)

# export as output table in tsv
export(asv1, "result/scapis_result_is_30p_species_m1_20251026.tsv")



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
head(res)


## merging with annotation and prevalence table
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by q-value
asv1 <- asv1[order(asv1$q_value, decreasing = FALSE), ]
head(asv1)

export(asv1, "result/scapis_result_is_30p_species_m2_20251026.tsv")


################################ exposure CACS species (only those below 30% prevalence) ################################


# load the multiply-imputed dataset
data <- readRDS("data/scapis_is_mi.rds")

# load species datasets 
# cacs species 
sp <- rio::import("data/scapis_species_cacs_log2.tsv")

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)

#--------------------------- multiple imputation: analyze and pooling step ---------------------------#

# Model 1

# time1 <- Sys.time()
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ species + birthloc + strata(sex, plate)))
  coef <- summary(pool(fit))[1, -1]
  data.frame(species = x, coef)
}, BPPARAM = MulticoreParam(16))
res <- do.call(rbind, res)
# time2 <- Sys.time()
# as.numeric(time2 - time1)

# obtain q value
res$q_value <- p.adjust(res$p.value, method = "BH")
# Calculate hazard ratio (HR) and 95% CI
res$hr <- exp(res$estimate)
res$ci_lower <- exp(res$estimate - (1.96 * res$std.error))  # Lower bound
res$ci_upper <- exp(res$estimate + (1.96 * res$std.error))  # Upper bound
head(res)

# prepare results for output
## load annotation table 
anno <- import("/proj/sens2019512/SCAPIS/Gutsy/Metagenomics/Processed/scapis_metagenomics_mgs_annotations_v1.0.tsv") 
# load prevalence table
prev <- import("data/scapis_prevalence_species.tsv")

## merging
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by q-value
asv1 <- asv1[order(asv1$q_value, decreasing = FALSE), ]
head(asv1)

# export as output table in tsv
export(asv1, "result/scapis_result_is_cacs_species_m1_20251106.tsv")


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
# calculate hazard ratio (HR) and 95% CI
res$hr <- exp(res$estimate)
res$ci_lower <- exp(res$estimate - (1.96 * res$std.error))  # Lower bound
res$ci_upper <- exp(res$estimate + (1.96 * res$std.error))  # Upper bound
head(res)


## merging with annotation and prevalence table
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by q-value
asv1 <- asv1[order(asv1$q_value, decreasing = FALSE), ]
head(asv1)

export(asv1, "result/scapis_result_is_cacs_species_m2_20251106.tsv")

# ------------------------- end ------------------------- # 


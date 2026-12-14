## ------------------------- SENSITIVITY ANALYSES 4: START FOLLOW-UP 2 Y AFTER BASELINE  ------------------------- ##
# OUTCOME: IHD
# EXPOSURE: ALPHA DIVERSITY, 30% PREVALENCE SPECIES, CACS SPECIES 


library(rio)
library(mice)
library(survival)
library(dplyr)
library(BiocParallel)


# load annotation table 
anno <- import("data/scapis_metagenomics_mgs_annotations_v1.0.tsv") 
# load prevalence table
prev <- import("data/scapis_prevalence_species.tsv")



################################ for exposure alpha diversity ################################# 

# load data where alpha diversity variables are
b <- import("data/scapis_mi_ihd_age_set.tsv")

# prepare the variables necessary for the sensitivity analysis 
# subtract 24 months (2 y) from time variable 
# hist(a$time)
b$time2 <- as.numeric(b$time - 24)
# hist(a$time2)

# those with negative time value will be excluded 
summary(b$time2)
# indicate these participants 
b$exclude2y <- ifelse(b$time2 < 0, 1, 0)
table(b$exclude2y)
#    0    1 
# 9431  115 

# how many cases are excluded in this period? 
table(b$exclude2y, b$status, useNA = "ifany")
#      0    1
# 0 9302  129
# 1   15  100

# of 115 participants we will exclude 
# there will be 15 indiv non-events, 100 are events  
# we will have 9431 indiv, in which 129 are events 
# calculate their age at baseline using the new baseline which is 2 y later
b$agebase2y <- as.numeric(b$agebase + 2)

b1 = filter(b, exclude2y == 0)

# check if all participants in this set have age at end of follow-up/event > new age at start 
# b1$age2_ok <- ifelse(b1$ageend > b1$agebase2, 1, 0)
# table(b1$age2_ok, useNA = "ifany") # only 1s; all age at end is > age at baseline2
# summary(b1$time2)
#   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.2295 58.8525 67.5410 67.8160 77.3770 93.6393 
# b1$age2_ok <- NULL

# keep id 
id <- b1$scapis_id

# some setup before running MI step as previously done
# create indicator variable for non-missing values in ibd
b$ibd_nomiss <- ifelse(is.na(b$ibd), 0, 1)
table(b$ibd_nomiss, b$ibd, useNA = "ifany")
# str(b1)
b$richness <- as.numeric(b$richness)
b$status <- as.numeric(b$status)

# set the cat var as factors 
cols <- c("sex", "site", "birthloc", "pa", "smoke", "edu", "abx_use6",  "ppi_use_combined", 
          "ibd", "prev_dm_comb", "cvdmed", "plate", "diab_med")
b[cols] <- lapply(b[cols], as.factor)
b <- b[, -1]


# ----------------- multiple imputation: set up ----------------- #

# set up predictor matrix for MI
ym <- mice(b, maxit = 0)
predym <- ym$predictorMatrix
predym

# set some variables not to be used as predictors
# including the time2 and the indicator for those who will be excluded in the first 2 y of follow-up
predym[, c("plate", "haz_ihd", "ageend", "ibd_nomiss", "time2", "exclude2y", "agebase2y")] <- 0

# MI step
data <- mice(b, m = 10, predictorMatrix = predym, method = "pmm", maxit = 5, seed = 37965)

# save the multiply imputed dataset 
saveRDS(data, "data/scapis_ihd_mi_excl2y.rds")

# exclude the participants who died within the first 2 y or had events
# from the multiply imputed dataset
data = filter(data, exclude2y == 0)

# prepare exposure dataset
adiv <- b1[c("shannon", "invsimpson", "richness")]

adiv$shannonsd <- (adiv$shannon - mean(adiv$shannon))/sd(adiv$shannon)
adiv$invsimpsonsd <- (adiv$invsimpson - mean(adiv$invsimpson))/sd(adiv$invsimpson)
adiv$richsd <- (adiv$richness - mean(adiv$richness))/sd(adiv$richness)
adiv1 <- adiv[c("shannonsd", "invsimpsonsd", "richsd")]
adiv1 <- as.matrix(adiv1)

# run analysis
res <- bplapply(colnames(adiv1), function(x) {
  adiv1 <- adiv1[, x]
  fit <- with(data, coxph(Surv(agebase2y, ageend, status) ~ adiv1 + birthloc + strata(sex, plate) + smoke + edu + pa + energi_kcal + alcohol_g + adj_carb + adj_pufa + adj_safa + adj_fiber + cvdmed + prev_dm_comb + ppi_use_combined))
  coef <- summary(pool(fit))[1, -1]
  data.frame(adiv1 = x, coef)
}, BPPARAM = MulticoreParam(16))
res <- do.call(rbind, res)
head(res)

# obtain q value
res$q_value <- p.adjust(res$p.value, method = "BH")
# Calculate hazard ratio (HR) and 95% CI
res$hr <- exp(res$estimate)
res$ci_lower <- exp(res$estimate - (1.96 * res$std.error))  # Lower bound
res$ci_upper <- exp(res$estimate + (1.96 * res$std.error))  # Upper bound

head(res)

export(res, "result/scapis_result_ihd_alphadiv_sens_baseline2y_20251209.tsv")





################################ Exposure: 30% prevalence species ################################

# load all species dataset (>= 30% prevalence)
sp <- import("data/scapis_species_30p_allcohorts_log2.tsv")

# match id to keep only data of those remained after excluding first 2 y follow-up
sp <- sp[match(id, sp$scapis_id), ]

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)

# run 
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase2y, ageend, status) ~ species + birthloc + strata(sex, plate) + smoke + edu + pa + energi_kcal + alcohol_g + adj_carb + adj_pufa + adj_safa + adj_fiber + cvdmed + prev_dm_comb + ppi_use_combined))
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

export(asv1, "result/scapis_result_ihd_30p_species_sens_baseline2y_20251209.tsv")



################################ Exposure: CACS species ################################
# CACS species not included in the 30% prevalent list

# load species datasets 
sp <- import("data/scapis_species_cacs_log2.tsv")

# match id to keep only data of the 9431 individuals
sp <- sp[match(id, sp$scapis_id), ]

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)

# run 
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase2y, ageend, status) ~ species + birthloc + strata(sex, plate) + smoke + edu + pa + energi_kcal + alcohol_g + adj_carb + adj_pufa + adj_safa + adj_fiber + cvdmed + prev_dm_comb + ppi_use_combined))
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


export(asv1, "result/scapis_result_ihd_cacs_species_sens_baseline2y_20251209.tsv")


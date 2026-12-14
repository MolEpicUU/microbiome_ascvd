## ------------------------- SENSITIVITY ANALYSES 4: START FOLLOW-UP 2 Y AFTER BASELINE  ------------------------- ##
# OUTCOME: IHD
# COHORT: SIMPLER

library(rio)
library(mice)
library(survival)
library(dplyr)
library(BiocParallel)


# load annotation table 
anno <- import("data/simpler_metagenomics_mgs_annotations_v2.0.tsv") 
# load prevalence table
prev <- import("data/simpler_prevalence_table_4677_species.tsv")



################################ for exposure alpha diversity ################################# 

# load data where alpha diversity variables are
b <- import("data/simpler_mi_ihd_age_set.tsv")

# prepare the variables necessary for the sensitivity analysis 
# subtract 24 months (2 y) from time variable 
b$time2 <- as.numeric(b$time - 24)

# those with negative time value will be excluded, also if zero 
summary(b$time2)
# indicate these participants 
b$exclude2y <- ifelse(b$time2 < 0 | b$time2 == 0, 1, 0)
table(b$exclude2y)
#    0    1 
# 5331  154 

# how many cases are excluded in this period? 
table(b$exclude2y, b$status, useNA = "ifany")
#        0    1
# 0   5139  192
# 1     83   71

# of 154 participants we will exclude 
# there will be 83 indiv non-events, 71 are events  
# we will have 5331 indiv, of which 192 are events 
# calculate their age at baseline using the new baseline which is 2 y later
b$agebase2y <- as.numeric(b$agebase + 2)

b1 = filter(b, exclude2y == 0)

# keep id 
id <- b1$SIMPKEY

# some setup before running MI step as previously done
b$bmi_nomiss <- ifelse(is.na(b$bmi), 0, 1)
# table(b$bmi_nomiss, useNA = "ifany")
b$richness <- as.numeric(b$richness)
b$status <- as.numeric(b$status)

# dput(names(b))
cols <- c("sex", "cycle", "birthloc", "walk", "smoke", "edu", "abx6",  "ppi_use18", 
          "diag_ibd", "prev_dm_comb", "cvdmed", "plate")
b[cols] <- lapply(b[cols], as.factor)
b <- b[, -1]


# ----------------- multiple imputation: set up ----------------- #

# set up predictor matrix for MI
ym <- mice(b, maxit = 0)
predym <- ym$predictorMatrix
predym

# set some variables not to be used as predictors
# including the time2 and the indicator for those who will be excluded in the first 2 y of follow-up
predym[, c("plate", "time", "ageend", "bmi_nomiss", "time2", "exclude2y", "agebase2y")] <- 0

# MI step
data <- mice(b, m = 10, predictorMatrix = predym, method = "pmm", maxit = 5, seed = 98761)

# save the multiply imputed dataset 
saveRDS(data, "data/simpler_ihd_mi_excl2y.rds")


# exclude the participants who died within the first 2 y or had events
# from the multiply imputed dataset
data = filter(data, exclude2y == 0)

# prepare exposure dataset
adiv <- b1[c("shannon", "invsimpson", "richness")] # from the set where indiv already excluded

adiv$shannonsd <- (adiv$shannon - mean(adiv$shannon))/sd(adiv$shannon)
adiv$invsimpsonsd <- (adiv$invsimpson - mean(adiv$invsimpson))/sd(adiv$invsimpson)
adiv$richsd <- (adiv$richness - mean(adiv$richness))/sd(adiv$richness)
adiv1 <- adiv[c("shannonsd", "invsimpsonsd", "richsd")]
adiv1 <- as.matrix(adiv1)

# run 
res <- bplapply(colnames(adiv1), function(x) {
  adiv1 <- adiv1[, x]
  fit <- with(data, coxph(Surv(agebase2y, ageend, status) ~ adiv1 + birthloc + strata(sex, plate) + smoke + edu + walk + energytot + alc_gr + carb_en + pufa_en + safa_en + fiber_en + cvdmed + prev_dm_comb + ppi_use18))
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

export(res, "result/simpler_result_ihd_alphadiv_sens_baseline2y_20251210.tsv")



################################ Exposure: 30% prevalence species ################################

# load all species dataset (>= 30% prevalence)
sp <- import("data/simpler_species_30p_allcohorts_log2.tsv")

# match id to keep only data of those remained after excluding first 2 y follow-up
sp <- sp[match(id, sp$SIMPKEY), ]

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)

# run 
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase2y, ageend, status) ~ species + birthloc + strata(sex, plate) + smoke + edu + walk + energytot + alc_gr + carb_en + pufa_en + safa_en + fiber_en + cvdmed + prev_dm_comb + ppi_use18))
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
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

export(asv1, "result/simpler_result_ihd_30p_species_sens_baseline2y_20251210.tsv")


################################ Exposure: CACS species ################################

# CACS species not included in the 30% prevalent list

# load species datasets 
sp <- import("data/simpler_species_cacs_log2.tsv")

# match id to keep only data of those remained after excluding first 2 y follow-up
sp <- sp[match(id, sp$SIMPKEY), ]

# prepare
sp0 <- sp[, -1]
species <- as.matrix(sp0)

# run 
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase2y, ageend, status) ~ species + birthloc + strata(sex, plate) + smoke + edu + walk + energytot + alc_gr + carb_en + pufa_en + safa_en + fiber_en + cvdmed + prev_dm_comb + ppi_use18))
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
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

export(asv1, "result/simpler_result_ihd_cacs_species_sens_baseline2y_20251210.tsv")


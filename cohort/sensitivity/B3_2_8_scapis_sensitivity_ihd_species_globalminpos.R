## SENSITIVITY ANALYSIS: LOG2 TRANSFORMATION, PSEUDOCOUNT USING GLOBAL MINIMUM INSTEAD OF SPECIES SPECIFIC
## COX REGRESSIONS ON MULTIPLE IMPUTED DATASETS ## 
## OUTCOME: IHD ## 
## EXPOSURE: CACS SPECIES, >= 30% PREVALENCE SPECIES ## 
## SCAPIS 

library(rio)
library(mice)
library(survival)
library(dplyr)
library(BiocParallel)


# ----------------- setting up ----------------- #

# load dataset with missing data 
b <- import("data/scapis_mi_ihd_age_set.tsv")

# dput(names(b))
# table(b$status)
# str(b)
pid <- b$scapis_id

# some setup before running MI step 
# create indicator variable for non-missing values in ibd
b$ibd_nomiss <- ifelse(is.na(b$ibd), 0, 1)
table(b$ibd_nomiss, b$ibd, useNA = "ifany")
b$richness <- as.numeric(b$richness)
b$status <- as.numeric(b$status)

# set the cat var as factors 
cols <- c("sex", "site", "birthloc", "pa", "smoke", "edu", "abx_use6",  "ppi_use_combined", 
          "ibd", "prev_dm_comb", "cvdmed", "plate", "diab_med")
b[cols] <- lapply(b[cols], as.factor)
b$scapis_id <- NULL

# ----------------- microbiome data set up ----------------- #

# load non-ds relative abundance data
mgs <- import("data/scapis_metagenomics_mgs_relative_abundances_v1.0.tsv")
rownames(mgs) <- mgs$scapis_id

# remove prevalent cases
# match to id 
# only analytic sample is included
spec <- mgs[match(pid, mgs$scapis_id), ]
spec$scapis_id <- NULL

# global minimum non-zero across entire dataset
min_pos_global <- min(spec[spec > 0], na.rm = TRUE) 
# define pseudocount (half minimum)
pseudo <- 0.5 * min_pos_global

# apply transformation
speclog2 <- as.data.frame(
  apply(spec, 2, function(x) {
    x[x == 0] <- pseudo   # replace zeros with global pseudocount
    log2(x)               # log2 transform
  })
)

speclog2$scapis_id <- rownames(speclog2)

# information needed for preparing results for output
## load annotation table 
anno <- import("data/scapis_metagenomics_mgs_annotations_v1.0.tsv") 
# load prevalence table
prev <- import("data/scapis_prevalence_species.tsv")


# ----------------- multiple imputation: set up ----------------- #

# set up predictor matrix for MI
wm <- mice(b, maxit = 0)
predwm <- wm$predictorMatrix
predwm
# set some variables not to be used as predictor
predwm[, c("plate", "haz_ihd", "ageend", "ibd_nomiss")] <- 0

# MI step
data <- mice(b, m = 10, predictorMatrix = predwm, method = "pmm", maxit = 5, seed = 37965)

# save the multiply imputed dataset as mids object 
saveRDS(data, "data/scapis_ihd_mi.rds")


################################ exposure: 30% prevalence species ################################

# load the multiply-imputed dataset
data <- readRDS("data/scapis_ihd_mi.rds")

# prepare
# select the common species only 
# load list of species 
sprev <- import("data/species_in_all_cohorts_prev30.tsv")
slist <- sprev$mgs_id
selected <- subset(speclog2, select = names(speclog2) %in% slist)

species <- as.matrix(selected)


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


## merging
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by p value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

# export as output table in tsv
export(asv1, "result/scapis_result_ihd_30p_species_m1_log2globalmin_20260924.tsv")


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
head(res)

## merging with annotation and prevalence table
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by p value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

export(asv1, "result/scapis_result_ihd_30p_species_m2_log2globalmin_20260924.tsv")


################################ exposure: cacs species ################################

# load the multiply-imputed dataset
# data <- readRDS("data/scapis_ihd_mi.rds")

# keep only selected species based on species from CACS that are not covered by the 30p set
# load the list of species
spec <- import("data/cacs_species_scapis_non30p.tsv")
speclist <- spec$mgs_id
selectspec <- subset(speclog2, select = names(speclog2) %in% speclist)

# prepare
species <- as.matrix(selectspec)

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

## merging
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by p.value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)


# export as output table in tsv
export(asv1, "result/scapis_result_ihd_cacs_species_m1_log2globalmin_20260924.tsv")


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
head(res)

## merging with annotation and prevalence table
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by p.value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

export(asv1, "result/scapis_result_ihd_cacs_species_m2_log2globalmin_20260924.tsv")




# ------------------------- end ------------------------- # 
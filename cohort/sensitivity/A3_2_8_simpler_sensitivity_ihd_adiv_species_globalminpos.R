## SENSITIVITY ANALYSIS: GLOBAL MINIMUM USED INSTEAD OF SPECIES SPECIFIC MINIMUM

## COX REGRESSIONS ON MULTIPLE IMPUTED DATASETS ## 
## OUTCOME: IHD ## 
## EXPOSURE: CACS SPECIES, >= 30% PREVALENCE SPECIES ## 
## SIMPLER

library(rio)
library(mice)
library(survival)
library(dplyr)
library(BiocParallel)

# ----------------- setting up ----------------- #
# load annotation table 
anno <- import("data/simpler_metagenomics_mgs_annotations_v2.0.tsv") 
# load prevalence table
prev <- import("data/simpler_prevalence_table_4677_species.tsv")


# load dataset with missing data 
b <- import("data/simpler_mi_ihd_age_set.tsv")
table(b$status)

pid <- b$SIMPKEY


# ----------------- microbiome data set up ----------------- #

# load non-ds relative abundance data
mgs <- import("data/simpler_metagenomics_mgs_relative_abundances_v2.0.tsv")
rownames(mgs) <- mgs$SIMPKEY

# match to id 
# only analytic sample is included
spec <- mgs[match(pid, mgs$SIMPKEY), ]
spec$SIMPKEY <- NULL

# global minimum non-zero across entire dataset
min_pos_global <- min(spec[spec > 0], na.rm = TRUE) 
min_pos_global # 6.526955e-06
# define pseudocount (half minimum)
pseudo <- 0.5 * min_pos_global
pseudo #3.263477e-06

# apply transformation
speclog2 <- as.data.frame(
  apply(spec, 2, function(x) {
    x[x == 0] <- pseudo   # replace zeros with global pseudocount
    log2(x)               # log2 transform
  })
)

speclog2$SIMPKEY <- rownames(speclog2)

# save this dataset
export(speclog2, "data/mgs_log2_pc_half_globalmin.tsv")



################################ Exposure: 30% prevalence species ################################

# select the species 
sprev <- import("data/species_in_all_cohorts_prev30.tsv")
slist <- sprev$mgs_id
selected <- subset(speclog2, select = names(speclog2) %in% slist)

# str(selected)

# prepare
species <- as.matrix(selected)


#--------------------------- multiple imputation: analyze and pooling step ---------------------------#

# load the multiply-imputed dataset if not done yet
data <- readRDS("data/simpler_ihd_mi.rds")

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

# prepare for output table 
colnames(res)[1] <- "mgs_id"
## merge with annotation table 
asv <- merge(res, anno, by = "mgs_id")
## merge with prevalence table
prev1 <- prev[c("mgs_id", "prevalence")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by p-value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

# export as output table in tsv
export(asv1, "result/simpler_ihd_30p_species_m1_log2globalmin_20260925.tsv")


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

# order by p value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

# export as output table in tsv
export(asv1, "result/simpler_ihd_30p_species_m2_log2globalmin_20260925.tsv")





################################ Exposure: cacs species not in the 30% prevalence set ################################

speclog2 <- import("data/mgs_log2_pc_half_globalmin.tsv")

# prepare
spec <- import("data/cacs_species_simpler_non30p.tsv")
speclist <- spec$mgs_id
selectspec <- subset(speclog2, select = names(speclog2) %in% speclist)
# 111 species 

species <- as.matrix(selectspec)

#--------------------------- multiple imputation: analyze and pooling step ---------------------------#

# load the multiply-imputed dataset if not done yet
data <- readRDS("data/simpler_ihd_mi.rds")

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


# prepare for output table 
colnames(res)[1] <- "mgs_id"
## merge with annotation table 
asv <- merge(res, anno, by = "mgs_id")
## merge with prevalence table
prev1 <- prev[c("mgs_id", "prevalence")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by p-value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

# export as output table in tsv
export(asv1, "data/simpler_ihd_cacs_species_m1_log2globalmin_20260925.tsv")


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

# prepare for output table 
colnames(res)[1] <- "mgs_id"
## merge with annotation table 
asv <- merge(res, anno, by = "mgs_id")
## merge with prevalence table
prev1 <- prev[c("mgs_id", "prevalence")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by q-value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

# export as output table in tsv
export(asv1, "data/simpler_ihd_cacs_species_m2_log2globalmin_20260925.tsv")






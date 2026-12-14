## SENSITIVITY ANALYSES USING SPECIES ANALYSED AS BINARY VARIABLES (PRESENCE/ABSENCE) OR RIN-TRANSFORMED 
## COX REGRESSIONS ON MULTIPLE IMPUTED DATASETS 
## OUTCOME: IHD 
## EXPOSURE: CACS SPECIES, >= 30% PREVALENCE SPECIES 
## SIMPLER
## last updated: 24 June 2026

library(rio)
library(mice)
library(survival)
library(dplyr)
library(BiocParallel)


# ----------------- setting up ----------------- #

# load dataset 
b <- import("data/simpler_mi_ihd_age_set.tsv")

id <- b$SIMPKEY

# use the MI dataset from the analysis using the log2 transformed relative abundance


################################ BINARY TRANSFORMATION: exposure: cacs species ################################

# load the multiply-imputed dataset
data <- readRDS("data/simpler_ihd_mi.rds")

# cacs species 
# load the list of species
spec <- import("data/cacs_species_simpler_non30p.tsv")
speclist <- spec$mgs_id
cacspec <- subset(mgs, select = names(mgs) %in% speclist)

# create a dataset where values are binary instead of continuous
bincacs <- cacspec
num_cols <- sapply(bincacs, is.numeric)
bincacs[num_cols] <- lapply(bincacs[num_cols], function(x) as.integer(x > 0))
head(bincacs)

# prepare
species <- as.matrix(bincacs)

#--------------------------- multiple imputation: analyze and pooling step ---------------------------#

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

# order by q-value
asv1 <- asv1[order(asv1$q_value, decreasing = FALSE), ]
head(asv1)


# export as output table in tsv
export(asv1, "result/simpler_ihd_cacs_binary_species_m1_20260624.tsv")



#---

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
export(asv1, "result/simpler_ihd_cacs_binary_species_m2_20260624.tsv")


# ------------------------- end of binary analysis ------------------------- # 


######################## RIN TRANSFORMATION #################################

# for >30% prevalent species 

# load the multiply-imputed dataset
data <- readRDS("data/simpler_ihd_mi.rds")

# when RIN-transformation is used
# set up the species dataset
mgs <- import("data/simpler_metagenomics_mgs_relative_abundances_v2.0.tsv")
rownames(mgs) <- mgs$SIMPKEY

# prepare species df
mgs <- mgs[match(id, mgs$SIMPKEY), ]

# filter species based on prevalence cut-off in all cohorts
# selected is >30% prevalence species
# cacspec is cacs species 


# function of data transformation to rank inverse normal
rank_inverse_normal <- function(x, c = 0.5) {
  n <- sum(!is.na(x))
  r <- rank(x, na.last = "keep", ties.method = "average")
  qnorm((r - c) / (n - 2 * c + 1))
}

# RIN transform of >30% species
specrin <- as.data.frame(
  lapply(selected, function(col) {
    if (is.numeric(col)) rank_inverse_normal(col) else col
  })
)
head(specrin)

# prepare
species <- as.matrix(specrin)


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
## merge with annotation table 
asv <- merge(res, anno, by = "mgs_id")
## merge with prevalence table
prev1 <- prev[c("mgs_id", "prevalence")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by q-value
asv1 <- asv1[order(asv1$q_value, decreasing = FALSE), ]
head(asv1)

# export as output table in tsv
export(asv1, "result/simpler_ihd_30p_rin_species_m1_20260624.tsv")


#---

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
export(asv1, "result/simpler_ihd_30p_rin_species_m2_20260624.tsv")






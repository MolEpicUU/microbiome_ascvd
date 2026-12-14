## SENSITIVITY ANALYSIS: LOG2 TRANSFORMED MICROBIOME DATA AND COX 
## WITH AGE AT ENTRY INCLUDED AS STRATA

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

# setup for microbiome data transformation 
# load the full species dataset 
mgs <- import("data/simpler_metagenomics_mgs_relative_abundances_v2.0.tsv")
rownames(mgs) <- mgs$SIMPKEY

# match to id 
# only analytic sample is included
spec <- mgs[match(pid, mgs$SIMPKEY), ]
spec$SIMPKEY <- NULL


# first drop the columns with only zeroes
sum(colSums(spec > 0, na.rm = TRUE) == 0) 
spec_nozero <- spec[, colSums(spec > 0, na.rm = TRUE) > 0]

# apply transformation (log2 with pseudocount)
speclog2 <- as.data.frame(
  apply(spec_nozero, 2, function(x) {
    min_pos <- min(x[x > 0], na.rm = TRUE) # find smallest positive value
    x[x == 0] <- min_pos / 2 # replace zeros with half that value
    log2(x) # apply log2 transformation
  })
)

# save 
export(speclog2, "data/mgs_log2_pc_half_specmin.tsv")
# this is the same dataset as the log2 transformed created previously

# MI step not necessary; done previously in main analysis



################################ Exposure: 30% prevalence species ################################

speclog2 <- import("data/mgs_log2_pc_half_specmin.tsv")

# select the species 
sprev <- import("data/species_in_all_cohorts_prev30.tsv")
slist <- sprev$mgs_id
selected <- subset(speclog2, select = names(speclog2) %in% slist)

# prepare
species <- as.matrix(selected)

#--------------------------- multiple imputation: analyze and pooling step ---------------------------#

# load the multiply-imputed dataset if not done yet
data <- readRDS("data/simpler_ihd_mi.rds")


# model 1 with age at baseline used as strata 

res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ species + birthloc + strata(sex, plate, as.factor(round(agebase)))))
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

# order by p-value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

# export as output table in tsv
export(asv1, "result/simpler_ihd_30p_species_m1_log2_age_strata_20261007.tsv")

# rm(res)

# model 2 (fully adjusted model) with age included as strata 

res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ species + birthloc + strata(sex, plate, as.factor(round(agebase))) + smoke + edu + walk + energytot + alc_gr + carb_en + pufa_en + safa_en + fiber_en + cvdmed + prev_dm_comb + ppi_use18))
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

# order by p-value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

# export as output table in tsv
export(asv1, "result/simpler_ihd_30p_species_m2_log2_age_strata_20261007.tsv")







################################ Exposure: cacs species not in the 30% prevalence set ################################

# load mb relative abundance data that has been transformed

# prepare
spec <- import("data/cacs_species_simpler_non30p.tsv")
speclist <- spec$mgs_id
selectspec <- subset(speclog2, select = names(speclog2) %in% speclist)
# 111 species 

species <- as.matrix(selectspec)

#--------------------------- multiple imputation: analyze and pooling step ---------------------------#
# rm(res)
# load the multiply-imputed dataset if not done yet

# model 1 with age as strata 
res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ species + birthloc + strata(sex, plate, as.factor(round(agebase)))))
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

# order by p.value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

export(asv1, "result/simpler_ihd_cacs_species_m1_log2_age_strata_20261007.tsv")
rm(res)

# model 2 (fully adjusted model) with age as strata 

res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ species + birthloc + strata(sex, plate, as.factor(round(agebase))) + smoke + edu + walk + energytot + alc_gr + carb_en + pufa_en + safa_en + fiber_en + cvdmed + prev_dm_comb + ppi_use18))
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

# order by pvalue
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)


export(asv1, "result/simpler_ihd_cacs_species_m2_log2_age_strata_20261007.tsv")




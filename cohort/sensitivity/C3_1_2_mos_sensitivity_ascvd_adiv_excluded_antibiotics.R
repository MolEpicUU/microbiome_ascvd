## ------------------------- SENSITIVITY ANALYSES 2: EXCLUDE RECENT ANTIBIOTIC USE  ------------------------- ##
# OUTCOME: ASCVD
# EXPOSURE: ALPHA DIVERSITY, 30% PREVALENCE SPECIES, CACS SPECIES 
# COHORT: MOS 

library(rio)
library(mice)
library(survival)
library(dplyr)
library(BiocParallel)


# load multiply-imputed dataset for the outcome 
data <- readRDS("data/mos_ascvd_mi.rds")

## load annotation table 
anno <- import("data/mos_metagenomics_mgs_annotations_v1.0.tsv") 
# load prevalence table
prev <- import("data/mos_prevalence_species.tsv")

# exclude recent antibiotics from the multiply imputed dataset
data = filter(data, abx6 == 0)

################################ for exposure alpha diversity ################################# 
# load dataset 
a <- import("data/mos_mi_ascvd_age_set.tsv")

# check how many we will exclude
table(a$abx6, useNA = "ifany")
#    0    1 
# 1950  235

table(a$status, useNA = "ifany")
#    0    1 
# 2154   31 

# exclude those with recent antibiotic use
a = filter(a, abx6 == 0)

id <- a$lopnrMOS

table(a$status, useNA = "ifany")
#    0    1 
# 1924   26 

# prepare alpha diversity data to analyse per 1 SD 
adiv <- a[c("shannon", "invsimpson", "richness")]

adiv$shannonsd <- (adiv$shannon - mean(adiv$shannon))/sd(adiv$shannon)
adiv$invsimpsonsd <- (adiv$invsimpson - mean(adiv$invsimpson))/sd(adiv$invsimpson)
adiv$richsd <- (adiv$richness - mean(adiv$richness))/sd(adiv$richness)
adiv1 <- adiv[c("shannonsd", "invsimpsonsd", "richsd")]
adiv1 <- as.matrix(adiv1)


# run analysis 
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

export(res, "result/mos_result_ascvd_alphadiv_sens_noabx_20251128.tsv")


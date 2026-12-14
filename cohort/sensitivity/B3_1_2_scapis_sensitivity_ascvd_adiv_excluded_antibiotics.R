## ------------------------- SENSITIVITY ANALYSES 2: EXCLUDE RECENT ANTIBIOTIC USE  ------------------------- ##
# OUTCOME: TOTAL ASCVD
# EXPOSURE: ALPHA DIVERSITY, 30% PREVALENCE SPECIES, CACS SPECIES 


library(rio)
library(mice)
library(survival)
library(dplyr)
library(BiocParallel)


# load multiply-imputed dataset for the outcome 
# ASCVD 
data <- import("data/scapis_ascvd_mi.rds")
# load annotation table 
anno <- import("data/scapis_metagenomics_mgs_annotations_v1.0.tsv") 
# load prevalence table
prev <- import("data/prevalence_species_in_cohorts/scapis_prevalence_species.tsv")


# exclude recent antibiotics from the multiply imputed dataset
data = filter(data, abx_use6 == 0)

################################ for exposure alpha diversity ################################# 

# load data
a <- import("data/scapis_mi_ascvd_age_set.tsv")

table(a$abx_use6, useNA = "ifany")
#   0    1 
# 8481 1065 

# exclude recent antibiotics from the pheno dataset
a = filter(a, abx_use6 == 0)
# n = 8481 participants

table(a$status, useNA = "ifany")
#    0    1 
# 8208  273 

# keep id 
id <- a$scapis_id

# prepare exposure dataset
adiv <- a[c("shannon", "invsimpson", "richness")]

adiv$shannonsd <- (adiv$shannon - mean(adiv$shannon))/sd(adiv$shannon)
adiv$invsimpsonsd <- (adiv$invsimpson - mean(adiv$invsimpson))/sd(adiv$invsimpson)
adiv$richsd <- (adiv$richness - mean(adiv$richness))/sd(adiv$richness)
adiv1 <- adiv[c("shannonsd", "invsimpsonsd", "richsd")]
adiv1 <- as.matrix(adiv1)

# run analysis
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


export(res, "result/scapis_result_ascvd_alphadiv_sens_noabx_20251121.tsv")




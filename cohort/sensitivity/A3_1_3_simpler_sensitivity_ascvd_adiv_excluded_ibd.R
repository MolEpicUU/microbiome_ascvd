## ------------------------- SENSITIVITY ANALYSES 3: EXCLUDE PREVALENT IBD   ------------------------- ##
# OUTCOME: TOTAL ASCVD
# SIMPLER 


library(rio)
library(mice)
library(survival)
library(dplyr)
library(BiocParallel)


# load multiply-imputed dataset for the outcome 
# ASCVD
data <- import("data/simpler_ascvd_mi.rds")
# load annotation table 
anno <- import("data/simpler_metagenomics_mgs_annotations_v2.0.tsv") 
# load prevalence table
prev <- import("data/simpler_prevalence_table_4677_species.tsv")

# exclude prevalent ibd from the multiply imputed dataset
data = filter(data, diag_ibd == 0)

################################ for exposure alpha diversity ################################# 

# load data
a <- import("data/simpler_mi_ascvd_age_set.tsv")
dput(names(a))
# check the number that will be excluded
table(a$diag_ibd, useNA = "ifany")
#    0    1 
# 5409   76

# exclude prevalent ibd from the pheno dataset
a = filter(a, diag_ibd == 0)
# n = 5409 participants

table(a$status, useNA = "ifany")
#    0    1 
# 4988  421 

# keep id 
id <- a$SIMPKEY

# prepare exposure dataset
adiv <- a[c("shannon", "invsimpson", "richness")]
sd(adiv$shannon) # 0.5186662
sd(adiv$invsimpson) # 12.39505
sd(adiv$richness) # 107.6905

adiv$shannonsd <- (adiv$shannon - mean(adiv$shannon))/sd(adiv$shannon)
adiv$invsimpsonsd <- (adiv$invsimpson - mean(adiv$invsimpson))/sd(adiv$invsimpson)
adiv$richsd <- (adiv$richness - mean(adiv$richness))/sd(adiv$richness)
adiv1 <- adiv[c("shannonsd", "invsimpsonsd", "richsd")]
adiv1 <- as.matrix(adiv1)

# run analysis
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

export(res, "result/simpler_result_ascvd_alphadiv_sens_noibd_20251209.tsv")



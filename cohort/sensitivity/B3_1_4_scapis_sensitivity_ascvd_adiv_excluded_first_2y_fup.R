## ------------------------- SENSITIVITY ANALYSES 4: START FOLLOW-UP 2 Y AFTER BASELINE  ------------------------- ##
# OUTCOME: TOTAL ASCVD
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
a <- import("data/scapis_mi_ascvd_age_set.tsv")

# prepare the variables necessary for the sensitivity analysis 
# subtract 24 months (2 y) from time variable 
# hist(a$time)
a$time2 <- as.numeric(a$time - 24)
# hist(a$time2)

# those with negative time value will be excluded 
summary(a$time2)
# indicate these participants 
a$exclude2y <- ifelse(a$time2 < 0, 1, 0)
table(a$exclude2y)
#    0    1 
# 9416  130 

# how many cases are excluded in this period? 
table(a$exclude2y, a$status, useNA = "ifany")
#      0    1
# 0 9220  196
# 1   15  115

# of 130 participants we will exclude 
# there will be 15 indiv non-events, 115 are events  
# we will have 9416 indiv, in which 196 are events 

# calculate their age at baseline using the new baseline which is 2 y later
a$agebase2y <- as.numeric(a$agebase + 2)

a1 = filter(a, exclude2y == 0)
# keep id 
id <- a1$scapis_id

# some setup before running MI step as previously done
# create indicator variable for non-missing values in ibd
a$ibd_nomiss <- ifelse(is.na(a$ibd), 0, 1)
table(a$ibd_nomiss, a$ibd, useNA = "ifany")
# str(a)
a$richness <- as.numeric(a$richness)
a$status <- as.numeric(a$status)

# set the cat var as factors 
cols <- c("sex", "site", "birthloc", "pa", "smoke", "edu", "abx_use6",  "ppi_use_combined", 
          "ibd", "prev_dm_comb", "cvdmed", "plate", "diab_med")
a[cols] <- lapply(a[cols], as.factor)
str(a)
a <- a[, -1]


# ----------------- multiple imputation: set up ----------------- #

# set up predictor matrix for MI
zm <- mice(a, maxit = 0)
predzm <- zm$predictorMatrix
predzm

# set some variables not to be used as predictors
# including the time2 and the indicator for those who will be excluded in the first 2 y of follow-up
predzm[, c("plate", "haz_ascvd", "ageend", "ibd_nomiss", "time2", "exclude2y", "agebase2y")] <- 0

# MI step
data <- mice(a, m = 10, predictorMatrix = predzm, method = "pmm", maxit = 5, seed = 37965)

# save the multiply imputed dataset 
saveRDS(data, "data/scapis_ascvd_mi_excl2y.rds")


# exclude the participants who died within the first 2 y or had events
# from the multiply imputed dataset
data = filter(data, exclude2y == 0)

# prepare exposure dataset
adiv <- a1[c("shannon", "invsimpson", "richness")]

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

export(res, "result/scapis_result_ascvd_alphadiv_sens_baseline2y_20251209.tsv")




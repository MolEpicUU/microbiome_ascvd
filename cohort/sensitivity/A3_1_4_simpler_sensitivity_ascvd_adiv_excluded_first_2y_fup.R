## ------------------------- SENSITIVITY ANALYSES 4: START FOLLOW-UP 2 Y AFTER BASELINE  ------------------------- ##
# OUTCOME: ASCVD
# COHORT: SIMPLER

library(rio)
library(mice)
library(survival)
library(dplyr)
library(BiocParallel)



################################ for exposure alpha diversity ################################# 

# load data where alpha diversity variables are
a <- import("data/simpler_mi_ascvd_age_set.tsv")

# prepare the variables necessary for the sensitivity analysis 
# subtract 24 months (2 y) from time variable 
# hist(a$time)
a$time2 <- as.numeric(a$time - 24)
# hist(a$time2)

# those with negative time value will be excluded 
summary(a$time2)
# indicate these participants 
a$exclude2y <- ifelse(a$time2 < 0 | a$time2 == 0, 1, 0)
table(a$exclude2y)
#    0    1 
# 5293  192 

# how many cases are excluded in this period? 
table(a$exclude2y, a$status, useNA = "ifany")
#       0    1
#  0 4981  312
#  1   77  115

# of 192 participants we will exclude 
# there will be 77 indiv non-events, 115 are events  
# we will have 5293 indiv, of which 312 are events 
# calculate their age at baseline using the new baseline which is 2 y later
a$agebase2y <- as.numeric(a$agebase + 2)

a1 = filter(a, exclude2y == 0)

# keep id 
id <- a1$SIMPKEY

# some setup before running MI step as previously done
a$bmi_nomiss <- ifelse(is.na(a$bmi), 0, 1)
table(a$bmi_nomiss, useNA = "ifany")
a$richness <- as.numeric(a$richness)
a$status <- as.numeric(a$status)

cols <- c("sex", "cycle", "birthloc", "walk", "smoke", "edu", "abx6",  "ppi_use18", 
          "diag_ibd", "prev_dm_comb", "cvdmed", "plate")
a[cols] <- lapply(a[cols], as.factor)
a <- a[, -1]


# ----------------- multiple imputation: set up ----------------- #

# set up predictor matrix for MI
zm <- mice(a, maxit = 0)
predzm <- zm$predictorMatrix
predzm

# set some variables not to be used as predictors
# including the time2 and the indicator for those who will be excluded in the first 2 y of follow-up
predzm[, c("plate", "time", "ageend", "bmi_nomiss", "time2", "exclude2y", "agebase2y")] <- 0

# MI step
data <- mice(a, m = 10, predictorMatrix = predzm, method = "pmm", maxit = 5, seed = 98761)

# save the multiply imputed dataset 
saveRDS(data, "data/simpler_ascvd_mi_excl2y.rds")

# exclude the participants who died within the first 2 y or had events
# from the multiply imputed dataset
data = filter(data, exclude2y == 0)

# prepare exposure dataset
adiv <- a1[c("shannon", "invsimpson", "richness")] # from the set where indiv already excluded
sd(adiv$shannon) # 0.51755
sd(adiv$invsimpson) # 12.3961
sd(adiv$richness) # 107.9581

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

export(res, "result/simpler_result_ascvd_alphadiv_sens_baseline2y_20251210.tsv")



## COX REGRESSIONS ON MULTIPLE IMPUTED DATASETS ## 
## OUTCOME: IHD
## EXPOSURE: ALPHA DIVERSITY, SPECIES 
## MOS

# NOTE: RESULTS ARE ONLY FOR ALPHA DIVERSITY, NO RESULTS ARE PRODUCED FOR SPECIES-LEVEL ANALYSIS


library(rio)
library(mice)
library(survival)
library(dplyr)
library(BiocParallel)


# ----------------- setting up ----------------- #

# load dataset with missing data 
b <- import("data/mos_mi_ihd_age_set.tsv")

# create indicator variable for non-missing values in ibd
b$ibd_nomiss <- ifelse(is.na(b$ibd), 0, 1)
table(b$ibd_nomiss, b$ibd, useNA = "ifany")
table(b$ibd_nomiss, useNA = "ifany")
b$richness <- as.numeric(b$richness)
b$status <- as.numeric(b$status)

cols <- c("sex", "birthloc", "pa", "smoke", "edu", "abx6",  "ppi", 
          "ibd", "prev_dm_comb", "cvdmed", "plate", "diab_med", "family", "B")
b[cols] <- lapply(b[cols], as.factor)
b <- b[, -1]

# ----------------- multiple imputation: set up ----------------- #

# set up predictor matrix for MI
wm <- mice(b, maxit = 0)
predwm <- wm$predictorMatrix
predwm
predwm[, c("plate", "haz_ihd", "ageend", "family", "ibd_nomiss")] <- 0


# MI step
time1 <- Sys.time()
data <- mice(b, m = 10, predictorMatrix = predwm, method = "pmm", maxit = 5, seed = 141089)
time2 <- Sys.time()
as.numeric(time2 - time1)

# save the multiply imputed dataset as mids object 
saveRDS(data, "data/mos_ihd_mi.rds")


################################ for exposure alpha diversity ################################# 

# prepare alpha diversity data 
adiv <- b[c("shannon", "invsimpson", "richness")]
sd(adiv$shannon) # 0.4313543
sd(adiv$invsimpson) # 12.97976
sd(adiv$richness) # 87.62911

adiv$shannonsd <- (adiv$shannon - mean(adiv$shannon))/sd(adiv$shannon)
adiv$invsimpsonsd <- (adiv$invsimpson - mean(adiv$invsimpson))/sd(adiv$invsimpson)
adiv$rich100 <- (adiv$richness/100)
adiv1 <- adiv[c("shannonsd", "invsimpsonsd", "rich100")]
adiv1 <- as.matrix(adiv1)

data <- readRDS("data/mos_ihd_mi.rds")

#--------------------------- multiple imputation: analyze and pooling step ---------------------------#

# model 1 

res <- bplapply(colnames(adiv1), function(x) {
  adiv1 <- adiv1[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ adiv1 + birthloc + strata(sex, plate) + frailty(family)))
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

export(res, "result/mos_result_ihd_alphadiv_m1_20260715_richness_per100.tsv")
export(res, "result/mos_result_ihd_alphadiv_m1_20251029.tsv")


# model 2 (fully adjusted model)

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
export(res, "result/mos_result_ihd_alphadiv_m2_20260715_richness_per100.tsv")
# export(res, "result/mos_result_ihd_alphadiv_m2_20251029.tsv")


### no results for species 

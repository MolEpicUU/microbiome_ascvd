## SENSITIVITY ANALYSIS: CLR-TRANSFORMATION WITH INITIAL ZEROES REPLACED AFTER CLR
## FOLLOWING BALDANZI 2026 NAT MED

## COX REGRESSIONS ON MULTIPLE IMPUTED DATASETS ## 
## OUTCOME: IHD ## 
## SIMPLER

library(rio)
library(mice)
library(survival)
library(dplyr)
library(BiocParallel)
library(compositions)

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


# CLR transformation with Baldanzi method of replacing zeroes 
# (use half of the global minimum as pseudocount)

# first drop the columns with only zeroes
sum(colSums(spec > 0, na.rm = TRUE) == 0) # 46
spec_nozero <- spec[, colSums(spec > 0, na.rm = TRUE) > 0]
spec0 <- as.matrix(spec_nozero)


clr_fun <- function(spmat){
  
  zeros <- lapply(1:ncol(spmat), function(i) which(spmat[, i] == 0))
  
  min_non_zero <- 0.5*(min(spmat[spmat>0]))
  
  tempmat <- spmat + min_non_zero
  message("\nCLR Transformation started")
  
  mgsclr <- as.matrix(as.data.frame(compositions::clr(tempmat)))
  
  # replacing the initial zeros with the minimal value for every species
  for(i in 1:ncol(mgsclr)){
    
    min <- min(mgsclr[,i][ -zeros[[i]] ])
    mgsclr[ ,i][ zeros[[i]] ] <- min
  }
  return(mgsclr)
}

# apply
clrgb <- clr_fun(spec0)

# checks 
# check if any column contains only zeros
any_zero_columns <- apply(spec0, 2, function(x) all(x == 0))
table(any_zero_columns) # FALSE 4630

# get the names of columns that contain only zeros
zero_columns <- names(any_zero_columns)[any_zero_columns]

if (length(zero_columns) > 0) {
  print("The following columns contain only zeros:")
  print(zero_columns)
} else {
  print("No columns contain only zeros.")
}
#are there missing
if (any(is.na(spec0))) {
  print("There are missing values in the dataset.")
} else {
  print("There are no missing values in the dataset.")
}
# no inf values in the resulting matrix
if (any(is.infinite(clrgb))) {
  print("The dataframe contains infinite values.")
} else {
  print("The dataframe does not contain infinite values.")
}

clrsp <- as.data.frame(clrgb)

clrsp$SIMPKEY <- rownames(clrsp)

# save this dataset
export(clrsp, "data/mgs_clr_pc_half_globalmin.tsv")




# MI step not necessary; done previously in main analysis



################################ Exposure: 30% prevalence species ################################


clrsp <- import("data/mgs_clr_pc_half_globalmin.tsv")

# select the species 
sprev <- import("data/species_in_all_cohorts_prev30.tsv")
slist <- sprev$mgs_id
selected <- subset(clrsp, select = names(clrsp) %in% slist)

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

# order by p.value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

# export as output table in tsv
export(asv1, "result/simpler_ihd_30p_species_m1_clr_baldanzi_20260924.tsv")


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

# order by p-value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

# export as output table in tsv
export(asv1, "result/simpler_ihd_30p_species_m2_clr_baldanzi_20260924.tsv")





################################ Exposure: cacs species not in the 30% prevalence set ################################

clrsp <- import("data/mgs_clr_pc_half_globalmin.tsv")

# prepare
spec <- import("data/cacs_species_simpler_non30p.tsv")
speclist <- spec$mgs_id
selectspec <- subset(clrsp, select = names(clrsp) %in% speclist)
# 111 species 

species <- as.matrix(selectspec)

#--------------------------- multiple imputation: analyze and pooling step ---------------------------#

# load the multiply-imputed dataset if not done yet
# data <- readRDS("data/simpler_ihd_mi.rds")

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

# order by p value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

# export as output table in tsv
export(asv1, "result/simpler_ihd_cacs_species_m1_clr_baldanzi_20260924.tsv")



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

# order by pvalue
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

# export as output table in tsv
export(asv1, "result/simpler_ihd_cacs_species_m2_clr_baldanzi_20260924.tsv")



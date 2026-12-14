## SENSITIVITY ANALYSIS: CLR-TRANSFORMATION WITH INITIAL ZEROES REPLACED AFTER CLR
## COX REGRESSIONS ON MULTIPLE IMPUTED DATASETS ## 
## OUTCOME: IHD ## 
## EXPOSURE: CACS SPECIES, >= 30% PREVALENCE SPECIES ## 
## SCAPIS 

library(rio)
library(mice)
library(survival)
library(dplyr)
library(BiocParallel)
library(compositions)


# ----------------- setting up ----------------- #

# load dataset with missing data 
b <- import("data/scapis_mi_ihd_age_set.tsv")
table(b$status)

pid <- b$scapis_id


# MI step not necessary; done previously in main analysis

################################ exposure: 30% prevalence species ################################

# load the multiply-imputed dataset
data <- readRDS("data/scapis_ihd_mi.rds")

# load the full species dataset 
mgs <- import("data/scapis_metagenomics_mgs_relative_abundances_v1.0.tsv")
rownames(mgs) <- mgs$scapis_id

# match to id 
# only analytic sample is included
spec <- mgs[match(pid, mgs$scapis_id), ]
spec$scapis_id <- NULL


# CLR transformation with replaced zeroes 
# (use half of the global minimum as pseudocount)

# first drop the columns with only zeroes
sum(colSums(spec > 0, na.rm = TRUE) == 0) 
spec_nozero <- spec[, colSums(spec > 0, na.rm = TRUE) > 0]
spec0 <- as.matrix(spec_nozero)

str(spec0)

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
table(any_zero_columns)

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

clrsp$scapis_id <- rownames(clrsp)

# save this dataset
export(clrsp, "data/mgs_clr_pc_half_globalmin.tsv")

# select the common species only 
# load list of species 
sprev <- import("data/species_in_all_cohorts_prev30.tsv")
slist <- sprev$mgs_id
selected <- subset(clrsp, select = names(clrsp) %in% slist)

species <- as.matrix(selected)


# Model 1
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
head(res)

# prepare results for output
## load annotation table 
anno <- import("data/scapis_metagenomics_mgs_annotations_v1.0.tsv") 
# load prevalence table
prev <- import("data/scapis_prevalence_species.tsv")

## merging
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by p-value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)

# export as output table in tsv
export(asv1, "result/scapis_result_ihd_30p_species_m1_clr_baldanzi_20260922.tsv")


#---

# Model 2: fully adjusted model

res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ species + birthloc + strata(sex, plate) + smoke + edu + pa + energi_kcal + alcohol_g + adj_carb + adj_pufa + adj_safa + adj_fiber + cvdmed + prev_dm_comb + ppi_use_combined))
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
head(res)

## merging with annotation and prevalence table
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by p.value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)


export(asv1, "result/scapis_result_ihd_30p_species_m2_clr_baldanzi_20260922.tsv")




################################ exposure: cacs species ################################

# load the multiply-imputed dataset
data <- readRDS("data/scapis_ihd_mi.rds")

# keep only selected species based on species from CACS that are not covered by the 30p set
# load the list of species
spec <- import("data/cacs_species_scapis_non30p.tsv")
speclist <- spec$mgs_id
selectspec <- subset(clrsp, select = names(clrsp) %in% speclist)

# prepare
species <- as.matrix(selectspec)

#--------------------------- multiple imputation: analyze and pooling step ---------------------------#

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
## load annotation table 
anno <- import("data/scapis_metagenomics_mgs_annotations_v1.0.tsv") 
# load prevalence table
prev <- import("data/scapis_prevalence_species.tsv")

## merging
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by p-value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)


# export as output table in tsv
export(asv1, "result/scapis_result_ihd_cacs_species_m1_clr_baldanzi_20260923.tsv")


#---

# Model 2: fully adjusted model

res <- bplapply(colnames(species), function(x) {
  species <- species[, x]
  fit <- with(data, coxph(Surv(agebase, ageend, status) ~ species + birthloc + strata(sex, plate) + smoke + edu + pa + energi_kcal + alcohol_g + adj_carb + adj_pufa + adj_safa + adj_fiber + cvdmed + prev_dm_comb + ppi_use_combined))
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
head(res)

## merging with annotation and prevalence table
colnames(res)[1] <- "mgs_id"
asv <- merge(res, anno, by = "mgs_id")
prev1 <- prev[c("mgs_id", "prevalence_scapis")]
asv1 <- merge(asv, prev1, by = "mgs_id")

# order by p-value
asv1 <- asv1[order(asv1$p.value, decreasing = FALSE), ]
head(asv1)


export(asv1, "result/scapis_result_ihd_cacs_species_m2_clr_baldanzi_20260923.tsv")




# ------------------------- end ------------------------- # 
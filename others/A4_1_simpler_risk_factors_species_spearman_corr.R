# CORRELATION ANALYSIS: MICROBIOME FEATURES AND RISK FACTORS #  
# SIMPLER 

library(rio)
library(dplyr)
library(ppcor)

set.seed(265462)

# load dataset
dat <- import("data/simpler_mi_ihd_age_set.tsv")
dput(names(dat))
rownames(dat) <- dat$SIMPKEY

mgs <- import("data/simpler_metagenomics_mgs_relative_abundances_v2.0.tsv")
rownames(mgs) <- mgs$SIMPKEY

# keep only data from analytic sample
id <- dat$SIMPKEY

# prepare species df
mgs1 <- mgs[match(id, mgs$SIMPKEY), ]

# extract the 9 IHD species 
mgs2 <- mgs1[c("hMGS.00045", "hMGS.00504", "hMGS.00336", "hMGS.01502", "hMGS.01432", "hMGS.00035", "hMGS.01859", "hMGS.06276", "hMGS.00253")]

# get richness data 
rich <- dat[c("SIMPKEY", "richness")]
rich1 <- rich[match(id, rich$SIMPKEY), ]
rich1 <- rich1[c("richness")]

species_df <- cbind(mgs2, rich1)


# prepare covar df

# for age, sex, and birth country, the only covar is plate 
plate <- dat[c("SIMPKEY", "plate")]
covar_df <- plate[match(id, plate$SIMPKEY), ]
covar_df$SIMPKEY <- NULL

# have to do some dummy coding for covar_df
prepare_covar_matrix <- function(covar_df) {
  
  covar_df[] <- lapply(covar_df, function(x)
    if (is.character(x) || is.factor(x)) factor(x) else x)
  
  mm <- model.matrix(~ ., data = covar_df)
  
  mm[, -1, drop = FALSE]   # remove intercept
}

covar_dummy <- prepare_covar_matrix(covar_df)

# prepare the variables for correlation
dput(names(dat))
dat1 <- dat[c("SIMPKEY", "agebase", "sex", "birthloc")]

# check whether we can use the data as is 
dat1[dat1 == ""] <- NA

# birth country to recode into Sweden yes or no
dat1$birthSweden <- dat1$birthloc
dat1$birthSweden[dat1$birthloc == 1] <- 1
dat1$birthSweden[dat1$birthloc == 2 | dat1$birthloc == 3] <- 0
table(dat1$birthSweden, useNA = "ifany")

table(dat1$sex)

dat1$sexM <- dat1$sex
dput(names(dat1))

# calculate correlation 
# select variables
risk_df <- dat1[c("agebase", "sexM", "birthSweden")]
risk_df$sexM <- as.numeric(risk_df$sexM)


# check if they have all same dim
dim(species_df)
dim(risk_df)
dim(covar_dummy)

all(rownames(species_df) == rownames(risk_df))
all(rownames(species_df) == rownames(covar_dummy))

# function to run partial Spearman corr (only need to run once)
partial_corr_results <- function(species_df, risk_df, covar_dummy) {
  
  results <- list()
  k <- ncol(covar_dummy)
  
  counter <- 1
  
  for (sp in colnames(species_df)) {
    for (factor in colnames(risk_df)) {
      
      x <- species_df[[sp]]
      y <- risk_df[[factor]]
      
      # complete cases for this test
      complete_idx <- complete.cases(x, y, covar_dummy)
      
      x2 <- x[complete_idx]
      y2 <- y[complete_idx]
      z2 <- covar_dummy[complete_idx, , drop = FALSE]
      
      n <- length(x2)
      
      if (n > (k + 2)) {
        
        test <- pcor.test(x2, y2, z2, method = "spearman")
        
        results[[counter]] <- data.frame(
          species = sp,
          risk_factor = factor,
          rho = test$estimate,
          p_value = test$p.value,
          n = test$n
        )
        
      } else {
        
        results[[counter]] <- data.frame(
          species = sp,
          risk_factor = factor,
          rho = NA,
          p_value = NA,
          n = n
        )
      }
      
      counter <- counter + 1
    }
  }
  
  results_df <- do.call(rbind, results)
}

results <- partial_corr_results(
  species_df,
  risk_df,
  covar_dummy
)

export(results, "result/results_corr_riskfactors_age_sex_birthcountry_20260629.tsv")

# this is result for when only plate is adjusted for 
# results will be used for age, sex and birth country



# Age and sex-adjusted correlations for other risk factors than age and sex 

# load dataset for the clinical markers 
df <- import("data/clinical_variables.csv")
df$cycle <- NULL
rownames(df) <- df$SIMPKEY

# clean the clinical variables, from 2 variables into 1
# waist circumference
df$waist <- ifelse(!is.na(df$sc1_am_circ1), df$sc1_am_circ1, df$sc2_am_circ1)

# blood pressure has 2 readings
# first average the two readings, if there is 1 reading missing, then mean is not calculated 
df$sc1_sbpmean <- rowMeans(df[ , c("sc1_pm_sys1", "sc1_pm_sys2")], na.rm = FALSE)
df$sc1_dbpmean <- rowMeans(df[ , c("sc1_pm_dia1", "sc1_pm_dia2")], na.rm = FALSE)

df$sc2_sbpmean <- rowMeans(df[ , c("sc2_pm_sys1", "sc2_pm_sys2")], na.rm = FALSE)
df$sc2_dbpmean <- rowMeans(df[ , c("sc2_pm_dia1", "sc2_pm_dia2")], na.rm = FALSE)

# combine values from different sites
df$sbpmean <- ifelse(!is.na(df$sc1_sbpmean), df$sc1_sbpmean, df$sc2_sbpmean)
df$dbpmean <- ifelse(!is.na(df$sc1_dbpmean), df$sc1_dbpmean, df$sc2_dbpmean)

# ALAT
df$alat <- ifelse(!is.na(df$sc1_alat), df$sc1_alat, df$sc2_alat)

# HDL-C
df$hdlc <- ifelse(!is.na(df$sc1_hdl_chol), df$sc1_hdl_chol, df$sc2_hdl_chol)

# LDL-C 
df$ldlc <- ifelse(!is.na(df$sc1_ldl_chol), df$sc1_ldl_chol, df$sc2_ldl_chol)

# Total cholesterol (calculated)
df$choltot <- ifelse(!is.na(df$sc1_total_chol_calc), df$sc1_total_chol_calc, df$sc2_total_chol_calc)

# Triglycerides 
df$tg <- ifelse(!is.na(df$sc1_triglyc), df$sc1_triglyc, df$sc2_triglyc)

# Glucose 
df$gluc <- ifelse(!is.na(df$sc1_glucose), df$sc1_glucose, df$sc2_glucose)

# CRP
df$crp <- ifelse(!is.na(df$sc1_crp), df$sc1_crp, df$sc2_crp)

# eGFR
df$egfr <- ifelse(!is.na(df$sc1_egfr_comb), df$sc1_egfr_comb, df$sc2_egfr_comb)

# Creatinine 
df$creatinine <- ifelse(!is.na(df$sc1_creatinine), df$sc1_creatinine, df$sc2_creatinine)


# prepare covar df 
# plate, age, and sex
dem <- dat1[c("SIMPKEY", "agebase", "sex")]

covar <- merge(plate, dem, by = "SIMPKEY", all.y = TRUE)
covar_df <- covar[match(id, covar$SIMPKEY), ]
rownames(covar_df) <- covar_df$SIMPKEY

covar_df$SIMPKEY <- NULL

# have to do some dummy coding for covar_df
prepare_covar_matrix <- function(covar_df) {
  
  covar_df[] <- lapply(covar_df, function(x)
    if (is.character(x) || is.factor(x)) factor(x) else x)
  
  mm <- model.matrix(~ ., data = covar_df)
  
  mm[, -1, drop = FALSE]   # remove intercept
}

covar_dummy <- prepare_covar_matrix(covar_df)


# extract variables for factors that will be correlated to the IHD species and richness 
# glycemia, BP, blood lipids, kidney fx
dput(names(df))
df1 <- df[c("SIMPKEY", "waist", "sbpmean", "dbpmean", "alat", "hdlc", "ldlc", "choltot", "tg", 
             "gluc", "crp", "egfr", "creatinine")]

# extract bmi and prevalent diabetes from the other dataset
dput(names(dat))
dat2 <- dat[c("SIMPKEY", "bmi", "prev_dm_comb")]

# merge 
dat3 <- merge(dat2, df1, by = "SIMPKEY", all.x = TRUE)

dput(names(dat3))
rownames(dat3) <- dat3$SIMPKEY

# select variables
risk_df <- dat3[c("bmi", "waist", "sbpmean", "dbpmean", 
                  "choltot", "ldlc", "hdlc", "tg", "gluc", "prev_dm_comb", "alat", 
                  "creatinine", "egfr", "crp")]

risk_df$prev_dm_comb <- as.numeric(risk_df$prev_dm_comb)

# check if they have all same dim
dim(species_df)
dim(risk_df)
dim(covar_dummy)

all(rownames(species_df) == rownames(risk_df))
all(rownames(species_df) == rownames(covar_dummy))

# run corr
results <- partial_corr_results(
  species_df,
  risk_df,
  covar_dummy
)

head(results)
export(results, "result/results_corr_otherriskfactors_agesexadj_20260629.tsv")


# calculate adjusted p (FDR corrected)
# stack the age, sex, and birth country correlations to the other risk factors 
resdem <- import("result/results_corr_riskfactors_age_sex_birthcountry_20260629.tsv")

# keep only correlation results for age, sex and born in Sweden
resdem1 = filter(resdem, risk_factor %in% c("agebase", "sexM", "birthSweden"))

results1 <- rbind(resdem1, results)

results1$pval_adj <- ave(results1$p_value, results1$species, 
                        FUN = function(x) p.adjust(x, method = "BH"))

export(results1, "result/results_corr_riskfactors_pcorrected_20260629.tsv")

# create indicator for q < 0.05 
results1$q_sig <- ifelse(results1$pval_adj < 0.05, "yes", "no")
results1$p_sig <- ifelse(results1$p_value < 0.05, "yes", "no")

# add labels (species taxonomic classification)
anno <- import("data/simpler_metagenomics_mgs_annotations_v2.0.tsv")
results1 <- rename(results1, mgs_id = species)
results2 <- merge(results1, anno, by = "mgs_id", all.x = TRUE)

# relabel 
results2$factor <- results2$risk_factor
results2$factor[which(results2$risk_factor == "agebase")] <- "Age"
results2$factor[which(results2$risk_factor == "birthSweden")] <- "Birth country: Sweden"
results2$factor[which(results2$risk_factor == "choltot")] <- "Total cholesterol"
results2$factor[which(results2$risk_factor == "creatinine")] <- "Creatinine"
results2$factor[which(results2$risk_factor == "crp")] <- "hsCRP"
results2$factor[which(results2$risk_factor == "dbpmean")] <- "Diastolic BP"
results2$factor[which(results2$risk_factor == "sbpmean")] <- "Systolic BP"
results2$factor[which(results2$risk_factor == "sexM")] <- "Sex: Male"
results2$factor[which(results2$risk_factor == "gluc")] <- "Glucose"
results2$factor[which(results2$risk_factor == "hdlc")] <- "HDL cholesterol"
results2$factor[which(results2$risk_factor == "ldlc")] <- "LDL cholesterol"
results2$factor[which(results2$risk_factor == "tg")] <- "Triglycerides"
results2$factor[which(results2$risk_factor == "waist")] <- "Waist circumference"
results2$factor[which(results2$risk_factor == "bmi")] <- "Body mass index"
results2$factor[which(results2$risk_factor == "egfr")] <- "eGFR"
results2$factor[which(results2$risk_factor == "alat")] <- "ALAT"
results2$factor[which(results2$risk_factor == "prev_dm_comb")] <- "Prevalent diabetes"

# rearrange 
results2$feature <- ifelse((is.na(results2$maintax)), "Richness", results2$maintax) 
results3 <- results2[c("feature", "factor", "rho", "n", "p_value", "pval_adj", 
                       "q_sig", "p_sig", "genus", "family", "order", "class", 
                       "phylum", "risk_factor", "mgs_id")]

export(results3, "result/results_corr_riskfactors_annotated_factorlabelled_20260629.tsv")



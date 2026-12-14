### CORRELATION ANALYSIS FOR RICHNESS AND SPECIES WITH CARDIOVASCULAR RISK FACTORS ### 

library(rio)
library(dplyr)
library(ppcor)

set.seed(265462)


# load dataset
dat <- import("data/scapis_covar_set.tsv")
rownames(dat) <- dat$scapis_id

mgs <- import("data/scapis_metagenomics_mgs_relative_abundances_v1.0.tsv")
rownames(mgs) <- mgs$scapis_id

# adjustment for technical plate
plate <- import("data/scapis_metagenomics_technical_variables_v1.0.tsv")
plate <- plate[c("scapis_id", "extraction_plate")]
rownames(plate) <- plate$scapis_id

# keep only data from analytic sample
dat1 = filter(dat, prevcase == 0) 
rfid <- dat1$scapis_id

# prepare species df
mgs1 <- mgs[match(rfid, mgs$scapis_id), ]

# extract the 9 IHD species 
mgs2 <- mgs1[c("hMGS.00045", "hMGS.00504", "hMGS.00336", "hMGS.01502", "hMGS.01432", "hMGS.00035", "hMGS.01859", "hMGS.06276", "hMGS.00253")]


# get richness data 
rich <- dat[c("scapis_id", "richness")]
rich1 <- rich[match(rfid, rich$scapis_id), ]
rich1 <- rich1[c("richness")]

species_df <- cbind(mgs2, rich1)


dat2 <- dat1[c("scapis_id", "prevcase", "agebase", "sex", "birth_country", "ALAT", "ALATDetectionLimit", 
               "ASAT", "ASATDetectionLimit", "CholesterolDetectionLimit", 
               "CholesterolFormattedResult", "CreatinineDetectionLimit", 
               "CreatinineFormattedResult", "eGFR_CKD_EPI", "eGFR_LM_revised", 
               "CrpDetectionLimit", "CrpFormattedResult", "GGT2", 
               "GGT2DetectionLimit", "GlucoseDetectionLimit", "GlucoseFormattedResult", 
               "HdlDetectionLimit", "HdlFormattedResult", "LdlDetectionLimit", 
               "LdlFormattedResult", "TgDetectionLimit", "TgFormattedResult", "FastingD1", 
               "B_NeutrophilsNumericalResult_LS22", "UricAcidNumericalResult_LS23", 
               "BMI", "Height", "Waist", "Weight", "DBP_Mean", "SBP_Mean", "prev_dm_comb", "Lpa", "ApoB", "CystatinC")]


# as per recommendation from SCAPIS data portal, apply correction factor
# to obtain absolute cystatin c concentration
dat2$cystatinc_corrected <- as.numeric(0.187 + 0.955*dat2$CystatinC)

# check whether we can use the data as is 
dat2[dat2 == ""] <- NA


# The correlations were calculated in 2 different parts: 
# 1) corr for age, sex and birth country were adjusted for technical variation
# 2) corr for the remaining risk factors were adjusted for age, sex, and technical var


# PREPPING STEP PART 1 --------------------------------------------------------#  

# for variables age, sex, and birth country  
# prepare covar df 
# the only covar is plate 
covar_df <- plate[match(rfid, plate$scapis_id), ]
covar_df$scapis_id <- NULL

# function to create dummy coding for covar_df
prepare_covar_matrix <- function(covar_df) {
  
  covar_df[] <- lapply(covar_df, function(x)
    if (is.character(x) || is.factor(x)) factor(x) else x)
  
  mm <- model.matrix(~ ., data = covar_df)
  
  mm[, -1, drop = FALSE]   # remove intercept
}

covar_dummy <- prepare_covar_matrix(covar_df)


# extract variables for factors that will be correlated to the IHD species and richness 

# birth country to recode into Sweden yes or no
dat2$birthSweden <- dat2$birth_country
dat2$birthSweden[dat2$birth_country == "Sweden"] <- 1
dat2$birthSweden[dat2$birth_country == "Europe except Sweden" | dat2$birth_country == "Others"] <- 0
table(dat2$birthSweden, useNA = "ifany")

dat2$sexM <- dat2$sex
dput(names(dat2))

# calculate correlation for all 
# select variables
risk_df <- dat2[c("agebase", "sexM", "birthSweden", "BMI", "Waist", 
                  "SBP_Mean", "DBP_Mean", "CholesterolFormattedResult", 
                "HdlFormattedResult", "LdlFormattedResult", "TgFormattedResult", 
                "GlucoseFormattedResult", "CrpFormattedResult", 
                "CreatinineFormattedResult", "eGFR_CKD_EPI", "ALAT", "ASAT", "GGT2", 
                "prev_dm_comb", "Lpa", "ApoB")]

# convert some var types that are not yet numeric
cols <- c("sexM", "birthSweden", "Waist", "SBP_Mean", "DBP_Mean", "CreatinineFormattedResult", "prev_dm_comb")
risk_df[cols] <- lapply(risk_df[cols], as.numeric)


# check if they have all same dim
dim(species_df)
dim(risk_df)
dim(covar_dummy)

all(rownames(species_df) == rownames(risk_df))
all(rownames(species_df) == rownames(covar_dummy))


# function to run partial Spearman corr (we only need to run this once)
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

head(results)
export(results, "result/results_corr_riskfactors_plate_adjusted_20260616.tsv")
# this is result for when only plate is adjusted for 
# results will be used for age, sex and birth country



# PART 2: OTHER RISK FACTORS THAN AGE, SEX, BIRTH COUNTRY ---------------------#

# 2) age and sex-adjusted correlations for other risk factors than age and sex #
# dat2 can be used 

# prepare covar df 
# plate, age, and sex
dem <- dat1[c("scapis_id", "agebase", "sex")]

covar <- merge(plate, dem, by = "scapis_id", all.y = TRUE)
covar_df <- covar[match(rfid, covar$scapis_id), ]
rownames(covar_df) <- covar_df$scapis_id
# covar_df$batch <- paste(covar_df$sex, covar_df$extraction_plate, sep = "_")

covar_df$scapis_id <- NULL

# run function to create dummy coding
covar_dummy <- prepare_covar_matrix(covar_df)

dput(names(dat2))

# select variables
risk_df <- dat2[c("BMI", "Waist", "SBP_Mean", "DBP_Mean", 
                  "CholesterolFormattedResult", "HdlFormattedResult", "LdlFormattedResult", 
                  "TgFormattedResult", "Lpa", "ApoB", 
                  "GlucoseFormattedResult", "prev_dm_comb", 
                  "CreatinineFormattedResult", "eGFR_CKD_EPI", "cystatinc_corrected", "egfr_combi", "egfr_cystatinc", 
                  "ALAT", "ASAT", "GGT2", "CrpFormattedResult"
                  )]

# convert some var types as numeric 
cols <- c("Waist", "SBP_Mean", "DBP_Mean", "CreatinineFormattedResult", "prev_dm_comb")
risk_df[cols] <- lapply(risk_df[cols], as.numeric)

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

head(results)
export(results, "result/results_corr_riskfactors_agesexadj_20261015_rel_ab.tsv")


# COMBINE RESULTS TO PERFORM MULTIPLE TESTING CORRECTION

# keep results for cystatinc and egfr combined cysc and crea

# calculate adjusted p (FDR corrected)
# stack the age, sex, and birth country correlations to the other risk factors 
resdem <- import("result/results_corr_riskfactors_plate_adjusted_20260616.tsv")

# keep only correlation results for age, sex and born in Sweden
resdem1 = filter(resdem, risk_factor %in% c("agebase", "sexM", "birthSweden"))
# merge the results for age, sex, and born in Sweden with the remaining of the risk factors
results1 <- rbind(resdem1, results)

# remove results for egfr crea only and egfr cysc only 
results2 = filter(results1, risk_factor != "egfr_cystatinc")
results3 = filter(results2, risk_factor != "eGFR_CKD_EPI")

# calculate adjusted p-value (corrected for multiple testing)
results3$pval_adj <- ave(results3$p_value, results3$species, 
                        FUN = function(x) p.adjust(x, method = "BH"))


# create indicator for q < 0.05 
results3$q_sig <- ifelse(results3$pval_adj < 0.05, "yes", "no")
table(results3$species, results3$q_sig, useNA = "ifany")

# indicator for p <0.05
results3$p_sig <- ifelse(results3$p_value < 0.05, "yes", "no")
table(results3$species, results3$p_sig, useNA = "ifany")

# add labels (species taxonomic classification)
anno <- import("data/scapis_metagenomics_mgs_annotations_v1.0.tsv")
results3 <- rename(results3, mgs_id = species)
results4 <- merge(results3, anno, by = "mgs_id", all.x = TRUE)

# relabel 
table(results4$risk_factor, useNA = "ifany")
results4$factor <- results4$risk_factor
results4$factor[which(results4$risk_factor == "agebase")] <- "Age"
results4$factor[which(results4$risk_factor == "birthSweden")] <- "Birth country: Sweden"
results4$factor[which(results4$risk_factor == "CholesterolFormattedResult")] <- "Total cholesterol"
results4$factor[which(results4$risk_factor == "CreatinineFormattedResult")] <- "Creatinine"
results4$factor[which(results4$risk_factor == "cystatinc_corrected")] <- "Cystatin C"
results4$factor[which(results4$risk_factor == "CrpFormattedResult")] <- "hsCRP"
results4$factor[which(results4$risk_factor == "DBP_Mean")] <- "Diastolic BP"
results4$factor[which(results4$risk_factor == "SBP_Mean")] <- "Systolic BP"
results4$factor[which(results4$risk_factor == "GGT2")] <- "GGT"
results4$factor[which(results4$risk_factor == "sexM")] <- "Sex: Male"
results4$factor[which(results4$risk_factor == "GlucoseFormattedResult")] <- "Glucose"
results4$factor[which(results4$risk_factor == "HdlFormattedResult")] <- "HDL cholesterol"
results4$factor[which(results4$risk_factor == "LdlFormattedResult")] <- "LDL cholesterol"
results4$factor[which(results4$risk_factor == "TgFormattedResult")] <- "Triglycerides"
results4$factor[which(results4$risk_factor == "Waist")] <- "Waist circumference"
results4$factor[which(results4$risk_factor == "BMI")] <- "Body mass index"
results4$factor[which(results4$risk_factor == "egfr_combi")] <- "eGFR"
results4$factor[which(results4$risk_factor == "prev_dm_comb")] <- "Prevalent diabetes"
results4$factor[which(results4$risk_factor == "Lpa")] <- "Lp(a)"
table(results4$factor, useNA = "ifany")

# rearrange 
# dput(names(results4))
results4$feature <- ifelse((is.na(results4$maintax)), "Richness", results4$maintax) 
results5 <- results4[c("feature", "factor", "rho", "n", "p_value", "pval_adj", 
                       "q_sig", "p_sig", "genus", "family", "order", "class", 
                       "phylum", "risk_factor", "mgs_id")]

export(results5, "result/results_corr_riskfactors_annotated_factorlabelled_20261015.tsv")

# sessionInfo()

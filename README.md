# Analysis code for “The gut microbiome and incident atherosclerotic cardiovascular events: Prospective analyses in three Swedish cohorts” by Pertiwi et al.

# Folder structure
This repository contains scripts for analyses.  In all folders, character A, B, C refer to script for analyses done in SIMPLER, SCAPIS, and MOS, respectively. The second digit in the file name indicates the type: (1) data preparation, (2) main association analysis, (3) sensitivity analysis, and (4-6) additional analyses elaborated further below. 

# Script
folder cohort/main: scripts used for data preparation (1) and main association analyses (2) in each discovery cohort, including imputation step and pooling <br/>
folder cohort/sensitivity: scripts used for sensitivity analyses (3) in each discovery cohort <br/>
folder meta: scripts used for meta-analyses of main results and results from sensitivity analyses from each discovery cohort <br/>
folder others: scripts for additional analyses <br/>  
A4_1_simpler_risk_factors_species_spearman_corr.R: correlation analyses between associated microbiome features with cardiovascular risk factors in SIMPLER <br/>
B4_1_scapis_risk_factors_species_spearman_corr.R: correlation analyses between associated microbiome features with cardiovascular risk factors in SCAPIS <br/>
B5_1_scapis_metabolomics_species_corr.R: correlation analyses between associated microbiome features with plasma metabolomics in SCAPIS <br/>
B6_1_scapis_posthoc_adjusting_for_oral_health_measures.R: Cox regression for associations between oral species and outcome IHD using the fully adjusted model, and further adjusted for dental health measures <br/>



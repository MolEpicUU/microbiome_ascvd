# LOG2 TRANSFORMATION OF SPECIES RELATIVE ABUNDANCE 
# SIMPLER 


library(rio)
library(dplyr)

sp <- import("data/simpler_metagenomics_mgs_relative_abundances_v2.0.tsv")
# merge with analytic sample indicator
an <- import("data/covariates_set_for_mi_b_aug2025.tsv")
an1 <- an[c("SIMPKEY")] 

a <- merge(sp, an1, by = "SIMPKEY", all.y = TRUE)
rownames(a) <- a$SIMPKEY


######## apply species filtering ########
# species filtering has been performed according to prevalence criteria 
# and has to be met in all cohorts

### species based on prevalence cut-off in all cohorts
sprev <- import("data/species_in_all_cohorts_prev30.tsv")
slist <- sprev$mgs_id
selected <- subset(a, select = names(a) %in% slist)
# rename to dat
dat <- selected

# Apply the transformation (log2 with pseudocount)
c <- as.data.frame(
  apply(dat, 2, function(x) {
    min_pos <- min(x[x > 0], na.rm = TRUE) # find smallest positive value
    x[x == 0] <- min_pos / 2 # replace zeros with half that value
    log2(x) # apply log2 transformation
  })
)

d <- data.frame(SIMPKEY = row.names(c), c)
rownames(d) <- NULL # delete row names (was ids)

export(d, "data/simpler_species_30p_allcohorts_log2.tsv")




### CACS species
# keep only selected species based on species from CACS that are not covered by the 30p set
# load the list of species
spec <- import("data/cacs_species_simpler_non30p.tsv")
speclist <- spec$mgs_id
selectspec <- subset(a, select = names(a) %in% speclist)
# 111 species were selected
# head(selectspec)

# rename
dat <- selectspec

# apply the transformation (log2 with pseudocount)
c <- as.data.frame(
  apply(dat, 2, function(x) {
    min_pos <- min(x[x > 0], na.rm = TRUE) # find smallest positive value
    x[x == 0] <- min_pos / 2 # replace zeros with half that value
    log2(x) # apply log2 transformation
  })
)

d <- data.frame(SIMPKEY = row.names(c), c)
rownames(d) <- NULL # delete row names (was ids)

export(d, "data/simpler_species_cacs_log2.tsv")

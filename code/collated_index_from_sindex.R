################################################################################
# uBMS collated (annual) abundance index per species from site indices (SINDEX)
# with rbms, with bootstrap 95% confidence intervals.
#
# Input : CSV with one row per species, park and year (column names below).
# Output: one CSV, one row per species and year. Species whose index cannot be
#         computed are kept with NA.
#
# Method: Schmucki et al. (2016) J Appl Ecol 53: 501-510; rbms >= 1.3.0
#         (install with remotes::install_github("RetoSchmucki/rbms")).
################################################################################

library(rbms)
library(data.table)

## settings
SINDEX_FILE <- "data/ubms_abundances.csv"
OUT_FILE    <- "output/collated_index_uBMS.csv"
SPECIES_COL <- "SPECIES"; SITE_COL <- "SITE_ID"; YEAR_COL <- "YEAR"; SINDEX_COL <- "sp_abundance"
BOOT_N      <- 1000      # bootstrap samples
SEED        <- 218795    # reset for each species
GLM_FIT     <- "newton"  # same index as "glm", much faster

## site indices; a park-year with any record counts as monitored, and species not
## recorded there get SINDEX = 0 (park-years absent from the file: not monitored)
raw <- fread(SINDEX_FILE)
d <- raw[, .(SPECIES = get(SPECIES_COL), SITE_ID = as.character(get(SITE_COL)),
             M_YEAR = as.numeric(get(YEAR_COL)), SINDEX = get(SINDEX_COL))]
d <- merge(unique(d[, .(SITE_ID, M_YEAR)])[, .(SPECIES = unique(d$SPECIES)), by = .(SITE_ID, M_YEAR)],
           d, by = c("SPECIES", "SITE_ID", "M_YEAR"), all.x = TRUE)
d[is.na(SINDEX), SINDEX := 0]
d[, TOTAL_NM := 1]  # no flight-curve coverage available: equal weights

## collated index of one species: original data (BOOTi = 0) and bootstrap samples
collate_species <- function(sp) {
  set.seed(SEED)
  res <- try(suppressWarnings({
    bs <- boot_sample(d, boot_n = BOOT_N, s_sp = sp)
    rbindlist(lapply(0:BOOT_N, function(i) tryCatch(
      collated_index(d, s_sp = sp, bootID = i, boot_ind = bs, GlmFit = GLM_FIT)$col_index,
      error = function(e) NULL)))
  }), silent = TRUE)
  if (inherits(res, "try-error") || !nrow(res[BOOTi == 0]))
    return(data.table(SPECIES = sp, M_YEAR = sort(unique(d$M_YEAR)), COL_INDEX = NA_real_))
  ci <- res[BOOTi > 0 & is.finite(COL_INDEX),
            .(LWR = quantile(COL_INDEX, 0.025), UPR = quantile(COL_INDEX, 0.975)), by = M_YEAR]
  merge(res[BOOTi == 0, .(SPECIES = sp, M_YEAR, COL_INDEX, NSITE, NSITE_OBS, GROUP)], ci,
        by = "M_YEAR", all.x = TRUE)
}

out <- rbindlist(lapply(sort(unique(d$SPECIES)), collate_species), fill = TRUE)
setcolorder(out, c("SPECIES", "M_YEAR", "COL_INDEX", "LWR", "UPR"))
dir.create(dirname(OUT_FILE), showWarnings = FALSE, recursive = TRUE)
fwrite(out, OUT_FILE)

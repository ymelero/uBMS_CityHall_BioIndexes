################################################################################
# uBMS: sum of the species' collated indices per functional group and year.
#
# Input : output/collated_index_uBMS.csv (from collated_index_from_sindex.R) and
#         the functional-group table (species;cluster).
# Output: one CSV, one row per functional group and year. Taxa without a
#         functional group are listed and left out.
################################################################################

library(data.table)

INDEX_FILE <- "output/collated_index_uBMS.csv"
FG_FILE    <- "data/cluster_uBMS.csv"
OUT_FILE   <- "output/collated_index_FG_uBMS.csv"

ci <- fread(INDEX_FILE)
fg <- fread(FG_FILE, sep = ";")
setnames(fg, trimws(names(fg)))
fg[, species := trimws(species)]

no_fg <- setdiff(unique(ci$SPECIES), fg$species)
if (length(no_fg)) message("Taxa without functional group (left out): ", paste(sort(no_fg), collapse = ", "))

out <- merge(ci, fg, by.x = "SPECIES", by.y = "species")[
  , .(SUM_INDEX = sum(COL_INDEX, na.rm = TRUE), N_SPECIES = sum(!is.na(COL_INDEX))),
  by = .(FG = cluster, M_YEAR)][order(FG, M_YEAR)]

fwrite(out, OUT_FILE)

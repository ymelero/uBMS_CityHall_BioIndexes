# uBMS_CityHall_BioIndexes

Annual biodiversity indices (collated indices) for butterflies functional grups from the urban Butterfly
Monitoring Scheme (uBMS) - BCN.
Computed using collated indexes from with the
[`rbms`](https://github.com/RetoSchmucki/rbms) R package (Schmucki, Harrower & Dennis). Butterfly funcional groups are based on  [`Pla-Narbona et al (2022)`](https://link-springer-com.sire.ub.edu/article/10.1007/s10980-021-01347-y) 

## What the script does

`R/collated_index_from_sindex.R` takes the site indices for each species:

1. draws bootstrap samples of the sites (`rbms::boot_sample()`, stratified by sites with
   and without zeros and by groups of linked years);
2. fits the collated index on the original data and on each bootstrap sample
   (`rbms::collated_index()`): a Poisson GLM of the site indices with site and year
   effects, each site-year weighted by the proportion of the flight curve covered
   (`TOTAL_NM`). The year effect, scaled to the mean over the monitored sites, is the
   collated index (expected number of butterfly-days per site and year);
3. gives the 95% confidence interval of each year's index as the 2.5–97.5% quantiles
   of the bootstrap indices;
4. estimates a log-linear trend (slope of log(index) on year, years with index > 0) with
   its bootstrap 95% CI, and the annual rate of change, `100 × (exp(slope) − 1)` %.

The site indices themselves come from the usual rbms workflow (flight curves with
`flight_curve()`, imputation with `impute_count()`, then `site_index()`); this repo
starts from their output.

## Input

One table of site indices (output of `rbms::site_index()`), as `.csv`, `.rds` or
`.RData`, with one row per species, site and year:

| column     | content                                                        |
|------------|----------------------------------------------------------------|
| `SPECIES`  | species name                                                   |
| `SITE_ID`  | site (transect) id                                             |
| `M_YEAR`   | monitoring year                                                |
| `TOTAL_NM` | proportion of the flight curve covered by the visits (weights) |
| `SINDEX`   | site index                                                     |
| `SCHEME`   | *optional*, `uBMS` or `CBMS`                                   |

If there is no `SCHEME` column, sites whose `SITE_ID` contains `uBMS`
(e.g. `ES_uBMS_Aig`) are assigned to the uBMS and the rest to the CBMS.

## How to run

1. Put the site indices in `data/` (e.g. `data/sindex.csv`).
2. Edit the settings at the top of `R/collated_index_from_sindex.R`:

   | setting        | default             | meaning                                                         |
   |----------------|---------------------|-----------------------------------------------------------------|
   | `SINDEX_FILE`  | `data/sindex.csv`   | input file                                                      |
   | `RDATA_OBJECT` | `NULL`              | object to use inside an `.RData` (first data.frame if `NULL`)  |
   | `SCHEME_COL`   | `SCHEME`            | column with the scheme of each site                            |
   | `UBMS_PATTERN` | `uBMS`              | text identifying uBMS sites when there is no scheme column      |
   | `SPECIES_SEL`  | `NULL`              | species to run (`NULL` = all)                                   |
   | `BOOT_N`       | `1000`              | bootstrap samples (≥ 1000 for reliable intervals)               |
   | `SEED`         | `218795`            | random seed, reset for each species                             |
   | `GLM_FIT`      | `newton`            | `glm`, `newton` or `ipf`: same index, `newton`/`ipf` much faster |
   | `GLM_WEIGHTS`  | `TRUE`              | weight by `TOTAL_NM`                                            |
   | `N_CORES`      | `1`                 | cores for the bootstrap (macOS/Linux)                           |

3. From the repo folder: `Rscript R/collated_index_from_sindex.R`
   (or `source()` it from RStudio with the repo as working directory).

The script installs `rbms` from GitHub if it is missing or older than 1.3.0
(requires R ≥ 4.0 and `remotes`; `data.table` and `mgcv` are installed with it).

## Output (`output/`)

| file                               | content                                                                      |
|------------------------------------|------------------------------------------------------------------------------|
| `collated_index_<scheme>.csv`      | per species and year: `COL_INDEX`, `LWR`, `UPR` (95% CI), `NSITE`, `NSITE_OBS` (sites where observed), `GROUP`, `N_BOOT` |
| `collated_index_<scheme>.pdf`      | one plot per species: index and 95% CI by year                                |
| `collated_index_boot_<scheme>.rds` | all bootstrap indices (`BOOTi` = 0 is the original data)                      |
| `trends.csv`                       | per scheme and species: slope, its 95% CI and annual % change                 |
| `skipped.csv`                      | species with no usable site index in a scheme, and why                        |

## Notes

- **Linked years.** When a species' years are not linked through sites where it was
  observed (e.g. sites change completely between periods), `rbms` fits each group of
  years separately and the levels are only comparable within a group (column `GROUP`;
  a message is printed). No trend is computed for those species. If sites were
  assigned to years at random, `rbms::collated_index_mixed()` can link the groups.
- **Comparing schemes.** Both schemes should use site indices built with the same
  method (season, flight-curve settings). The level of the index is a mean per site, so
  it depends on transect length; its changes between years do not. To compare levels,
  see the `site_length` argument of `collated_index()`.
- **Runtime.** On the rbms example data (~100 sites, 5 years), 100 bootstrap samples took
  about 4 s per species with `GLM_FIT = "newton"`, so ~40 s per species for 1000 samples;
  `"glm"` is slower. Use `N_CORES` or `SPECIES_SEL` to shorten long runs.

## References

- Schmucki R., Pe'er G., Roy D.B., Stefanescu C., Van Swaay C.A.M., Oliver T.H., et al.
  (2016). A regionally informed abundance index for supporting integrative analyses
  across butterfly monitoring schemes. *Journal of Applied Ecology* 53: 501–510.
  https://doi.org/10.1111/1365-2664.12561
- Dennis E.B., Morgan B.J.T., Freeman S.N., Brereton T.M., Roy D.B. (2016). A generalized
  abundance index for seasonal invertebrates. *Biometrics* 72: 1305–1314.
- Schmucki R., Harrower C.A., Dennis E.B. rbms: Computing generalised abundance indices
  for butterfly monitoring count data. https://github.com/RetoSchmucki/rbms

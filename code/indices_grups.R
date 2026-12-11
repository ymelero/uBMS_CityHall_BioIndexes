# =============================================================================
# Population indices by species group (cluster)
# R translation of the "Abundancia_grups" (indices 1-3) and "Comunitat_grups"
# (indices 4-6 and total diversity) sheets in
# Abundancia_grups_especies_07082024.xlsx
#
# Input (paths in section 0), from this repository's pipeline:
#   abundance_file  output/collated_index_FG_uBMS.csv: one row per year and
#                   group (FG, M_YEAR, SUM_INDEX), from sum_by_functional_group.R
#   species_file    output/collated_index_uBMS.csv: one row per species and
#                   year (SPECIES, M_YEAR, COL_INDEX), from collated_index_from_sindex.R
#   cluster_file    data/cluster_uBMS.csv: functional group of each species
# Community metrics (richness, Shannon, evenness) and total diversity are
# computed from the species' collated indices with the functions in sections
# 4 and 7. Taxa not identified to species (families, "sp.") count in the group
# abundances but not in the community metrics. NA indices are removed.
# Catalan/Spanish column names from the Excel file (Any, Abundancia,
# Riquesa d'espècies, Shannon Index, Similaritut, H.total...) are also accepted.
# Comma- or semicolon-separated files are both read.
#
# Code and comments in English; outputs (tables, figures) in Catalan, written
# to out_dir.
#
# Indices (same as in the Excel file):
#   - Index 2. Annual population growth index (Excel column D):
#       I_t = log10(N_t / N_{t-1}) + 1      (first year = 1)
#       1 = no change from the previous year; > 1 increase; < 1 decrease.
#       Note from the Excel file: the most widely used in ecology; population
#       trends (stable, declining...) are derived from it. The log is used
#       because populations do not grow without limit.
#   - Index 3. Annual population variation index (Excel column E):
#       V_t = N_t / N_ref                   (reference year = 1)
#       Comparable to the bird population index (base 2018, no log).
#   - Index 1. Overall variation index (Excel column F):
#       G = N_last / N_ref - 1              (one value per group)
# =============================================================================

library(dplyr)
library(ggplot2)

# ---- 0. Settings ------------------------------------------------------------
abundance_file <- "output/collated_index_FG_uBMS.csv"
species_file   <- "output/collated_index_uBMS.csv"
cluster_file   <- "data/cluster_uBMS.csv"
out_dir        <- "output"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Read a CSV (comma or semicolon separated) and standardise column names
read_data <- function(path) {
  first_line <- readLines(path, n = 1, encoding = "UTF-8", warn = FALSE)
  df <- if (grepl(";", first_line)) {
    read.csv2(path, check.names = FALSE, fileEncoding = "UTF-8-BOM")
  } else {
    read.csv(path, check.names = FALSE, fileEncoding = "UTF-8-BOM")
  }
  names(df) <- trimws(names(df))
  lookup <- c(
    Year = "Any", Year = "Año", Year = "M_YEAR",
    Cluster = "Clúster", Cluster = "Grup", Cluster = "Grupo", Cluster = "FG", Cluster = "cluster",
    Abundance = "Abundancia", Abundance = "Abundància", Abundance = "SUM_INDEX", Abundance = "COL_INDEX",
    Richness = "Riquesa d'espècies", Richness = "SR",
    Shannon = "Shannon Index", Shannon = "H",
    Evenness = "Similaritut", Evenness = "Equitativitat", Evenness = "J",
    H_total = "H.total", SR_total = "SR_total", J_total = "J_total",
    Species = "Especie", Species = "Espècie", Species = "SPECIES", Species = "species"
  )
  lookup <- lookup[lookup %in% names(df) & !names(lookup) %in% names(df)]
  rename(df, all_of(lookup))
}

check_columns <- function(df, needed, file) {
  missing <- setdiff(needed, names(df))
  if (length(missing) > 0) {
    stop("Missing columns in ", file, ": ", paste(missing, collapse = ", "),
         "\nColumns found: ", paste(names(df), collapse = ", "))
  }
  df
}

# Group label shown in outputs: "Grup 2", "Grup 3"... (kept if already "Grup X")
group_label <- function(cluster) {
  cluster <- as.character(cluster)
  if_else(grepl("^Grup", cluster), cluster, paste("Grup", cluster))
}

# ---- 1. Data ----------------------------------------------------------------
data <- read_data(abundance_file) %>%
  check_columns(c("Year", "Cluster", "Abundance"), abundance_file)

n_na <- sum(is.na(data$Abundance))
if (n_na > 0) {
  warning(n_na, " group-year rows with NA abundance in ", abundance_file, " (removed)")
  data <- filter(data, !is.na(Abundance))
}

# Index 2 compares each year with the previous row: warn if a group misses a year
gaps <- data %>%
  group_by(Cluster) %>%
  summarise(ok = all(diff(sort(Year)) == 1), .groups = "drop")
if (!all(gaps$ok)) {
  warning("Missing years in groups ", paste(gaps$Cluster[!gaps$ok], collapse = ", "),
          ": Index 2 will span more than one year there")
}

# Functional group of each taxon
clusters <- read_data(cluster_file) %>%
  check_columns(c("Species", "Cluster"), cluster_file) %>%
  mutate(Species = trimws(Species)) %>%
  distinct(Species, Cluster)
dup <- clusters$Species[duplicated(clusters$Species)]
if (length(dup) > 0) {
  stop("Taxa with more than one group in ", cluster_file, ": ", paste(dup, collapse = ", "))
}

# Collated index per species and year
species_raw <- read_data(species_file) %>%
  check_columns(c("Year", "Species", "Abundance"), species_file) %>%
  mutate(Species = trimws(Species)) %>%
  select(Year, Species, Abundance)

# Warn about taxa that do not match between the two files
no_group <- setdiff(unique(species_raw$Species), clusters$Species)
if (length(no_group) > 0) {
  warning("Taxa in ", species_file, " without a group in ", cluster_file,
          " (excluded from the community metrics): ", paste(no_group, collapse = ", "))
}
no_data <- setdiff(clusters$Species, unique(species_raw$Species))
if (length(no_data) > 0) {
  warning("Taxa in ", cluster_file, " not found in ", species_file, ": ",
          paste(no_data, collapse = ", "))
}

# Species-level data (Year, Species, Abundance, Cluster), NA indices removed
n_na_sp <- sum(is.na(species_raw$Abundance))
if (n_na_sp > 0) message(n_na_sp, " species-year rows with NA index removed")

species_data <- species_raw %>%
  filter(!is.na(Abundance)) %>%
  inner_join(clusters, by = "Species", relationship = "many-to-one")

# Taxa not identified to species (families, "sp."): kept in the group
# abundances, excluded from the community metrics (richness, Shannon, Pielou)
higher_taxa <- unique(species_data$Species[grepl("idae$|\\bsp\\.?$", species_data$Species)])
message("Taxa excluded from the community metrics: ", paste(higher_taxa, collapse = ", "))
species_comm <- filter(species_data, !Species %in% higher_taxa)

# Reference year (2018 in the Excel file). Defaults to the first year in the data.
ref_year <- min(data$Year)

# ---- 2. Index calculation ---------------------------------------------------
indices <- data %>%
  mutate(Group = group_label(Cluster)) %>%
  arrange(Group, Year) %>%
  group_by(Group) %>%
  mutate(
    # Annual population growth index
    growth_index = if_else(Year == ref_year, 1,
                           log10(Abundance / lag(Abundance)) + 1),
    # Annual population variation index (base ref_year)
    variation_index = Abundance / Abundance[Year == ref_year]
  ) %>%
  ungroup()

# Overall variation index (last year vs reference year)
overall_index <- indices %>%
  group_by(Group) %>%
  summarise(
    start_year = ref_year,
    end_year   = max(Year),
    overall_variation = Abundance[Year == max(Year)] /
                        Abundance[Year == ref_year] - 1,
    .groups = "drop"
  )

# Output tables with Catalan column names
indices_cat <- indices %>%
  select(Any = Year, Grup = Group, `Abundància` = Abundance,
         `Índex 2. Creixement poblacional anual` = growth_index,
         `Índex 3. Variació poblacional anual` = variation_index)

overall_cat <- overall_index %>%
  select(Grup = Group, `Any inici` = start_year, `Any final` = end_year,
         `Índex 1. Variació global` = overall_variation)

print(as_tibble(indices_cat), n = Inf)
print(overall_cat)

write.csv(indices_cat, file.path(out_dir, "index_anuals.csv"),          row.names = FALSE, fileEncoding = "UTF-8")
write.csv(overall_cat, file.path(out_dir, "index_variacio_global.csv"), row.names = FALSE, fileEncoding = "UTF-8")

# Same layout as the first sheet of the Excel file: one row per year and group,
# Index 1 only in the last year of each group
excel_sheet1 <- indices %>%
  left_join(select(overall_index, Group, end_year, overall_variation), by = "Group") %>%
  transmute(Any = Year, `Clúster` = Cluster, `Abundància` = Abundance,
            `Índex 2. L'índex de creixement poblacional anual` = growth_index,
            `Índex 3. Índex de variació poblacional anual` = variation_index,
            `Índex 1. Índex de variació global` = if_else(Year == end_year, overall_variation, NA_real_))
write.csv(excel_sheet1, file.path(out_dir, "index_poblacio_grups.csv"), row.names = FALSE,
          na = "", fileEncoding = "UTF-8")

# ---- 3. Figures -------------------------------------------------------------
# Colours from the Excel file; extra groups get colours automatically
excel_colours <- c("Grup 2" = "#FFC000", "Grup 3" = "#FF805F", "Grup 4" = "#AFAEA3")
groups <- sort(unique(indices$Group))
extra  <- setdiff(groups, names(excel_colours))
colours <- c(excel_colours,
             setNames(scales::hue_pal()(max(length(extra), 1))[seq_along(extra)], extra))
colours <- colours[groups]

years <- sort(unique(indices$Year))

# Figure 1. Annual abundance per group (sum of the species' collated indices)
fig_abundance <- ggplot(indices, aes(x = Year, y = Abundance, colour = Group)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  scale_colour_manual(values = colours) +
  scale_x_continuous(breaks = years) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Any", y = "Abundància (suma d'índexs anuals)", colour = NULL) +
  theme_classic() +
  theme(legend.position = "bottom")

# Figure 2. Population trend as in the CBMS: linear regression of ln(abundance)
# on year per group (ln(N) ~ Year). exp(slope) - 1 = mean change per year.
# Band = 95% CI of the fitted line.
trend_logN <- indices %>%
  group_by(Group) %>%
  group_modify(~ {
    m  <- lm(log(Abundance) ~ Year, data = .x)
    ci <- confint(m)["Year", ]
    tibble(slope_ln = coef(m)[["Year"]],
           change_pct = 100 * (exp(coef(m)[["Year"]]) - 1),
           lwr_pct = 100 * (exp(ci[[1]]) - 1), upr_pct = 100 * (exp(ci[[2]]) - 1),
           p = summary(m)$coefficients["Year", 4], n_years = nrow(.x))
  }) %>%
  ungroup()
write.csv(transmute(trend_logN, Grup = Group, `Pendent ln(N)` = round(slope_ln, 4),
                    `Canvi anual (%)` = round(change_pct, 1),
                    `IC 95% inferior (%)` = round(lwr_pct, 1),
                    `IC 95% superior (%)` = round(upr_pct, 1),
                    p = round(p, 3), Anys = n_years),
          file.path(out_dir, "tendencia_logN_grups.csv"), row.names = FALSE, fileEncoding = "UTF-8")
print(trend_logN)

fig_trend <- ggplot(indices, aes(x = Year, y = log(Abundance), colour = Group, fill = Group)) +
  geom_smooth(method = "lm", formula = y ~ x, linetype = "dashed",
              linewidth = 0.8, alpha = 0.18) +
  geom_line(linewidth = 0.5) +
  geom_point(size = 1.8) +
  facet_wrap(~ Group, scales = "free_y") +
  scale_colour_manual(values = colours) +
  scale_fill_manual(values = colours) +
  scale_x_continuous(breaks = seq(ref_year, max(years), by = 2)) +
  labs(x = "Any", y = "ln(abundància)", colour = NULL, fill = NULL) +
  theme_classic() +
  theme(strip.text = element_blank(), strip.background = element_blank(),
        legend.position = "bottom")

# Figure 3. Overall variation index (bars, one value per group)
fig_overall <- ggplot(overall_index, aes(x = Group, y = overall_variation, fill = Group)) +
  geom_col(width = 0.6) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  scale_fill_manual(values = colours) +
  labs(x = NULL, y = "Variació global (N final / N inicial - 1)", fill = NULL) +
  theme_classic() +
  theme(legend.position = "bottom")

# Figure 5. Annual population variation index (bars per year, no trend line)
fig_variation <- ggplot(indices, aes(x = Year, y = variation_index)) +
  geom_col(aes(fill = Group), position = position_dodge(width = 0.8), width = 0.8) +
  geom_hline(yintercept = 1, linewidth = 0.4) +
  scale_fill_manual(values = colours) +
  scale_x_continuous(breaks = years) +
  labs(x = "Any", y = paste0("Índex (", ref_year, " = 1)"), fill = NULL) +
  theme_classic() +
  theme(legend.position = "bottom")

# Figure 4. Annual population growth index (lines)
fig_growth <- ggplot(indices, aes(x = Year, y = growth_index, colour = Group)) +
  geom_hline(yintercept = 1, linewidth = 0.4, colour = "grey40") +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  scale_colour_manual(values = colours) +
  scale_x_continuous(breaks = years) +
  labs(x = "Any", y = "Índex", colour = NULL) +
  theme_classic() +
  theme(legend.position = "bottom")

print(fig_abundance)
print(fig_trend)
print(fig_overall)
print(fig_variation)
print(fig_growth)

ggsave(file.path(out_dir, "fig_abundancia_anual.png"), fig_abundance, width = 7, height = 4, dpi = 300)
ggsave(file.path(out_dir, "fig_tendencia_logN.png"),   fig_trend,     width = 8, height = 3.4, dpi = 300)
ggsave(file.path(out_dir, "fig_variacio_global.png"),  fig_overall,   width = 5, height = 4, dpi = 300)
ggsave(file.path(out_dir, "fig_variacio_anual.png"),   fig_variation, width = 7, height = 4, dpi = 300)
ggsave(file.path(out_dir, "fig_creixement_anual.png"), fig_growth,    width = 7, height = 4, dpi = 300)


# =============================================================================
# COMMUNITY INDICES (sheet "Comunitat_grups" in the Excel file)
#
# Metrics per year and group, from the species' collated indices:
#   Richness  species richness (S)
#   Shannon   Shannon diversity index (H', natural log)
#   Evenness  Pielou's evenness, J = H' / ln(S)
#             (labelled "Similaritut" in the Excel file, but the values are
#              exactly H' / ln(S), i.e. evenness)
#
# Indices (one value per group, last year vs reference year, as in the Excel):
#   Index 4 = S_last / S_ref - 1    variation in species richness
#   Index 5 = H_last / H_ref - 1    variation in community diversity (Shannon)
#   Index 6 = J_last / J_ref - 1    variation in evenness
# =============================================================================

# ---- 4. Community data ------------------------------------------------------
# species_data needs columns Year, Cluster, Species, Abundance.
community_metrics <- function(species_data) {
  species_data %>%
    filter(Abundance > 0) %>%
    group_by(Year, Cluster) %>%
    summarise(
      Richness = n_distinct(Species),
      Shannon  = { p <- Abundance / sum(Abundance); -sum(p * log(p)) },
      .groups  = "drop"
    ) %>%
    mutate(Evenness = if_else(Richness > 1, Shannon / log(Richness), NA_real_))
}
community <- community_metrics(species_comm)

community_ref_year <- min(community$Year)

# ---- 5. Community indices ---------------------------------------------------
community_index <- community %>%
  mutate(Group = group_label(Cluster)) %>%
  group_by(Group) %>%
  summarise(
    start_year = community_ref_year,
    end_year   = max(Year),
    index_4 = Richness[Year == max(Year)] / Richness[Year == community_ref_year] - 1,
    index_5 = Shannon[Year == max(Year)]  / Shannon[Year == community_ref_year]  - 1,
    index_6 = Evenness[Year == max(Year)] / Evenness[Year == community_ref_year] - 1,
    .groups = "drop"
  )

# Output tables with Catalan column names
community_cat <- community %>%
  mutate(Grup = group_label(Cluster)) %>%
  select(Any = Year, Grup, `Riquesa d'espècies` = Richness,
         `Diversitat (Shannon)` = Shannon, `Equitativitat (Pielou)` = Evenness)

community_index_cat <- community_index %>%
  select(Grup = Group, `Any inici` = start_year, `Any final` = end_year,
         `Índex 4. Variació de riquesa d'espècies`     = index_4,
         `Índex 5. Variació de diversitat (Shannon)`   = index_5,
         `Índex 6. Variació d'equitativitat (Pielou)`  = index_6)

print(community_index_cat)

write.csv(community_cat,       file.path(out_dir, "comunitat_anual.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(community_index_cat, file.path(out_dir, "index_comunitat.csv"), row.names = FALSE, fileEncoding = "UTF-8")

# Same layout as the "Comunitat_grups" sheet of the Excel file: one row per year
# and group, indices 4-6 only in the last year of each group
excel_community <- community %>%
  mutate(Group = group_label(Cluster)) %>%
  arrange(Cluster, Year) %>%
  left_join(select(community_index, Group, end_year, index_4, index_5, index_6), by = "Group") %>%
  transmute(Any = Year, Cluster, `Riquesa d'espècies` = Richness,
            `Shannon Index` = Shannon, Similaritut = Evenness,
            `Índex 4. L'índex de variació de riquesa d'espècies` = if_else(Year == end_year, index_4, NA_real_),
            `Índex 5. L'índex de diversitat de la comunitat`      = if_else(Year == end_year, index_5, NA_real_),
            `Índex 6` = if_else(Year == end_year, index_6, NA_real_))
write.csv(excel_community, file.path(out_dir, "comunitat_grups.csv"), row.names = FALSE,
          na = "", fileEncoding = "UTF-8")

# ---- 6. Community figure ----------------------------------------------------
index_labels <- c(
  index_4 = "Índex 4. Riquesa d'espècies",
  index_5 = "Índex 5. Diversitat (Shannon)",
  index_6 = "Índex 6. Equitativitat (Pielou)"
)
index_colours <- setNames(c("#FFC000", "#FF805F", "#AFAEA3"), index_labels)

community_long <- community_index %>%
  tidyr::pivot_longer(c(index_4, index_5, index_6),
                      names_to = "index", values_to = "value") %>%
  mutate(index = factor(index_labels[index], levels = index_labels))

fig_community <- ggplot(community_long, aes(x = Group, y = value, fill = index)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  scale_fill_manual(values = index_colours) +
  labs(x = NULL, y = paste0("Variació (", community_ref_year, "-", max(community$Year), ")"), fill = NULL) +
  theme_classic() +
  theme(legend.position = "bottom", legend.direction = "vertical")

print(fig_community)

ggsave(file.path(out_dir, "fig_comunitat.png"), fig_community, width = 6, height = 5, dpi = 300)


# =============================================================================
# TOTAL COMMUNITY DIVERSITY (table "TOTAL" in sheet "Comunitat_grups")
#
# One value per group for the whole study period (all years pooled):
#   SR_total  total species richness
#   H_total   Shannon diversity index (H', natural log)
#   J_total   Pielou's evenness, J = H_total / ln(SR_total)
# =============================================================================

# ---- 7. Total diversity -----------------------------------------------------
# From species-level data (columns Year, Cluster, Species, Abundance),
# pooling the abundance of each species over all years.
total_diversity_metrics <- function(species_data) {
  species_data %>%
    group_by(Cluster, Species) %>%
    summarise(Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop") %>%
    filter(Abundance > 0) %>%
    group_by(Cluster) %>%
    summarise(
      H_total  = { p <- Abundance / sum(Abundance); -sum(p * log(p)) },
      SR_total = n_distinct(Species),
      .groups  = "drop"
    ) %>%
    mutate(J_total = if_else(SR_total > 1, H_total / log(SR_total), NA_real_))
}
total_diversity <- total_diversity_metrics(species_comm)

# Output table with Catalan column names
total_diversity_cat <- total_diversity %>%
  mutate(Group = group_label(Cluster)) %>%
  select(Grup = Group,
         `Diversitat de Shannon total (H)`       = H_total,
         `Riquesa d'espècies total (S)`          = SR_total,
         `Equitativitat de Pielou total (J)`     = J_total)

print(total_diversity_cat)

write.csv(total_diversity_cat, file.path(out_dir, "diversitat_total.csv"), row.names = FALSE, fileEncoding = "UTF-8")

# Same layout as the "TOTAL" table of the "Comunitat_grups" sheet
write.csv(select(total_diversity, Cluster, H.total = H_total, SR_total, J_total),
          file.path(out_dir, "comunitat_total_grups.csv"), row.names = FALSE, fileEncoding = "UTF-8")

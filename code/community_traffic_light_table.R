# =============================================================================
# Community summary table with traffic lights (indices 4, 5 and 6)
#
# Follows the joint interpretation table of indices 4, 5 and 6 in
# Indicadores_2023_15012023.docx (Indicador 2: Evolució de la comunitat de
# papallones). Code and comments in English; outputs in Catalan.
#
# Input: the object `community_index` created by indices_grups.R
# (columns Group, start_year, end_year, index_4, index_5, index_6), computed
# from the CSV files read there. Run from the repository root.
#
# Packages: dplyr, flextable (install.packages("flextable"))
# =============================================================================

library(dplyr)
library(flextable)

# ---- 1. Input ---------------------------------------------------------------
# Runs the main script (which reads the CSV files) if its results are not
# already loaded
if (!exists("community_index")) source("code/indices_grups.R")

# Changes with absolute value <= tol are treated as "no change".
# 0 = only an exact 0 counts as no change; e.g. 0.01 = changes under 1 % too.
tol <- 0

# ---- 2. Traffic-light colours ----------------------------------------------
light_colours <- c(green = "#3DA04A", yellow = "#F2E205", red = "#E8463C")
# Traffic light drawn as three coloured dots (red, yellow, green): the active
# light in its colour, the other two in light grey. Plain text, so it stays
# editable in Word.
light_off <- "#D9D9D9"
traffic_light <- function(light) {
  dots <- lapply(c("red", "yellow", "green"), function(l)
    as_chunk("●", props = fp_text_default(
      color = if (l == light) light_colours[[l]] else light_off, font.size = 20)))
  do.call(as_paragraph, dots)
}

# ---- 3. Reference table (from the Word document) ----------------------------
reference <- tibble::tribble(
  ~d4,    ~d5,    ~d6,    ~light,   ~description,                                                  ~conclusion,
  "up",   "up",   "up",   "green",  "Més espècies amb abundàncies més equilibrades entre elles",   "Augment de biodiversitat",
  "up",   "down", "down", "yellow", "Més espècies, però amb abundàncies més diferents",            "Augment de les espècies, però no de la biodiversitat",
  "down", "up",   "up",   "yellow", "Menys espècies amb abundàncies més equilibrades entre elles", "Augment de l'equilibri (similitud) de les abundàncies, però no de la biodiversitat",
  "down", "down", "down", "red",    "Menys espècies i amb abundàncies més diferents",              "Pèrdua de biodiversitat"
)

# ---- 4. Classification ------------------------------------------------------
direction <- function(x, tol = 0) {
  case_when(x > tol ~ "up", x < -tol ~ "down", TRUE ~ "same")
}

# Text for combinations that are not in the reference table
compose_description <- function(d4, d5, d6) {
  richness  <- c(up = "Més espècies", down = "Menys espècies",
                 same = "Mateix nombre d'espècies")[d4]
  diversity <- c(up = "més diversitat", down = "menys diversitat",
                 same = "la mateixa diversitat")[d5]
  evenness  <- c(up = "abundàncies més equilibrades entre elles",
                 down = "abundàncies més diferents",
                 same = "abundàncies igual d'equilibrades")[d6]
  paste0(richness, ", ", diversity, " i ", evenness)
}

# Traffic light for combinations that are not in the reference table:
#   only increases (or increases + no change) -> green
#   only decreases (or decreases + no change) -> red
#   mixed changes, or no change at all        -> yellow
fallback_light <- function(d4, d5, d6) {
  n_up   <- (d4 == "up")   + (d5 == "up")   + (d6 == "up")
  n_down <- (d4 == "down") + (d5 == "down") + (d6 == "down")
  case_when(n_up == 0 & n_down == 0 ~ "yellow",
            n_down == 0             ~ "green",
            n_up == 0               ~ "red",
            TRUE                    ~ "yellow")
}

fallback_conclusion <- function(d4, d5, d6, light) {
  case_when(d4 == "same" & d5 == "same" & d6 == "same" ~ "Sense canvis",
            light == "green" ~ "Augment de biodiversitat",
            light == "red"   ~ "Pèrdua de biodiversitat",
            TRUE ~ "Canvis mixtos (combinació no inclosa a la taula de referència)")
}

summary_table <- community_index %>%
  mutate(d4 = direction(index_4, tol),
         d5 = direction(index_5, tol),
         d6 = direction(index_6, tol)) %>%
  left_join(reference, by = c("d4", "d5", "d6")) %>%
  mutate(
    in_reference = !is.na(light),
    light       = coalesce(light, fallback_light(d4, d5, d6)),
    description = coalesce(description, unname(compose_description(d4, d5, d6))),
    conclusion  = coalesce(conclusion, fallback_conclusion(d4, d5, d6, light))
  )

print(select(summary_table, Group, d4, d5, d6, light, conclusion, in_reference))

# ---- 5. Formatted table -----------------------------------------------------
format_change <- function(x, tol = 0) {
  arrow <- unname(c(up = "▲", down = "▼", same = "=")[direction(x, tol)])
  paste0(arrow, " ", sprintf("%+.1f %%", 100 * x))
}
change_colour <- function(x, tol = 0) {
  unname(c(up = "#1E7B2E", down = "#B3261E", same = "#555555")[direction(x, tol)])
}

period <- paste0(min(summary_table$start_year), "–", max(summary_table$end_year))

table_cat <- summary_table %>%
  transmute(
    Grup           = Group,
    `Índex 4`      = format_change(index_4, tol),
    `Índex 5`      = format_change(index_5, tol),
    `Índex 6`      = format_change(index_6, tol),
    `Interpretació` = description,
    `Conclusió`    = conclusion,
    Estat          = ""   # filled with the traffic light below
  )

ft <- flextable(table_cat) %>%
  add_header_row(
    values = c("", "Riquesa d'espècies", "Diversitat (Shannon)",
               "Equitativitat (Pielou)", "", "", ""),
    top = FALSE
  ) %>%
  set_caption(paste0("Evolució de la comunitat de papallones (", period, ")")) %>%
  theme_vanilla() %>%
  bold(part = "header", i = 1) %>%
  italic(part = "header", i = 2) %>%
  fontsize(part = "header", i = 2, size = 9) %>%
  align(j = c("Grup", "Índex 4", "Índex 5", "Índex 6", "Estat"),
        align = "center", part = "all") %>%
  valign(valign = "center", part = "body") %>%
  width(j = "Grup", width = 0.8) %>%
  width(j = c("Índex 4", "Índex 5", "Índex 6"), width = 1.05) %>%
  width(j = c("Interpretació", "Conclusió"), width = 2.3) %>%
  width(j = "Estat", width = 1.1)

# Traffic light and coloured arrows, row by row
for (r in seq_len(nrow(summary_table))) {
  ft <- compose(ft, i = r, j = "Estat", part = "body",
                value = traffic_light(summary_table$light[r]))
  for (k in 4:6) {
    col_name <- paste("Índex", k)
    value    <- summary_table[[paste0("index_", k)]][r]
    ft <- color(ft, i = r, j = col_name, color = change_colour(value, tol), part = "body")
  }
}

ft <- add_footer_lines(ft, paste0(
  "Índex 4: variació de la riquesa d'espècies; Índex 5: variació de la diversitat ",
  "(Shannon, H); Índex 6: variació de l'equitativitat (Pielou, J). ",
  "Variació = valor ", max(summary_table$end_year), " / valor ",
  min(summary_table$start_year), " − 1."
))

ft

# ---- 6. Reference (legend) table, also with traffic lights --------------------
dir_label <- c(up = "Puja / Valor positiu", down = "Baixa / Valor negatiu")

reference_cat <- reference %>%
  transmute(`Índex 4` = dir_label[d4], `Índex 5` = dir_label[d5],
            `Índex 6` = dir_label[d6], `Interpretació` = description,
            `Conclusió` = conclusion, Estat = "")

ft_ref <- flextable(reference_cat) %>%
  set_caption("Interpretació conjunta dels índexs 4, 5 i 6") %>%
  theme_vanilla() %>%
  bold(part = "header") %>%
  align(j = "Estat", align = "center", part = "all") %>%
  valign(valign = "center", part = "body") %>%
  width(j = 1:3, width = 1.1) %>%
  width(j = c("Interpretació", "Conclusió"), width = 2.2) %>%
  width(j = "Estat", width = 1.1)

for (r in seq_len(nrow(reference))) {
  ft_ref <- compose(ft_ref, i = r, j = "Estat", part = "body",
                    value = traffic_light(reference$light[r]))
}

ft_ref

# ---- 7. Save ----------------------------------------------------------------
if (!exists("out_dir")) out_dir <- "output"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Word document with both tables (ready to paste into the report) and HTML
save_as_docx(`Resum comunitat` = ft, `Taula de referència` = ft_ref,
             path = file.path(out_dir, "taula_resum_comunitat.docx"))
save_as_html(`Resum comunitat` = ft, `Taula de referència` = ft_ref,
             path = file.path(out_dir, "taula_resum_comunitat.html"))

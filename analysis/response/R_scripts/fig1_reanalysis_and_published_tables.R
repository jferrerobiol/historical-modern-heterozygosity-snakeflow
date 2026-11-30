# Figure 1 of the response to Liu et al. 2026 (Science 394:525).
# Left: reanalysis of the reads (the ladder), A to C. Right: the paper's own tables (62 species), D and E.
#
# Run from anywhere:  Rscript fig1_reanalysis_and_published_tables.R
# Output: ../figs/fig1_reanalysis_and_published_tables.pdf and .png
#
# Input (all under the Gaoligong_reanalysis folder):
#   results/<prefix>_ladder_heterozygosity.tsv, _ladder_steps.tsv, _ladder_period_steps.tsv, _ladder_fst.tsv
#       (one set a species; or, as on Alpine, <code>/ladder/heterozygosity.tsv and so on)
#   Liu2026_tableS1.tsv                       Table S1 of the paper, one row a bird
#   results/table_checks_species.tsv          one row a species, from Tables S1 and S3 (03_table_checks.py)
#
# Packages: ggplot2, dplyr, tidyr, readr, patchwork, and ggtext (for the two-line axis title of panel E).

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr); library(patchwork)
})

# ---------------------------------------------------------------- settings
this_file <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
root <- if (length(this_file)) normalizePath(file.path(dirname(this_file), "..", "..")) else getwd()

# The species of the top row, in the order of the panels of A (three a row). `prefix` is the start of the
# file names in results/. A species whose tables are not there yet keeps an empty panel in A; it fills in
# when the tables are copied to results/<prefix>_ladder_*.tsv or to <code>/ladder/*.tsv.
# TRSU: the run with the bird the genome was assembled from at 30% of its reads, as in the paper (the first
# run, with all its reads, is kept as results/TRSU_all_reads_of_assembled_bird_*).
species <- tribble(
  ~code,  ~species,                      ~prefix,
  "CHHY", "Chelidorhynx hypoxanthus",    "CHHY",
  "ENSC", "Enicurus scouleri",           "ENSC",
  "TRSU", "Trochalopteron subunicolor",  "TRSU",
  "FIST", "Ficedula strophiata",         "FIST",
  "EUTH", "Eumyias thalassinus",         "EUTH",
  "LELU", "Leiothrix lutea",             "LELU"
)

SITES <- "as_published"   # "as_published" (whole reads, matches Table S1) or "neutral_sites"
# the three steps shown
STEPS <- c(published = "published\npipeline", clipped = "+ overlaps\nclipped", error_model = "+ errors & damage\nmodeled")
# the two estimators of FST in the tables: the one of their commands (ANGSD's default) and Hudson's
FST_ESTIMATORS <- c(as_published = "Default\nestimator", hudson = "Hudson's\nestimator")
# what the default estimator gives to a variant seen on one chromosome only: 1 / (chromosomes in both periods - 1)
FST_ONE_COPY <- c("4 + 4 birds" = 1 / 15, "5 + 5 birds" = 1 / 19)
FST_REPORTED <- c(0.05, 0.10)     # range of FST in 61 of the 62 species (their fig. S5)
# Species left out of panel C. TRSU: two of its five historical birds (KIZ_012878, KIZ_012879) are full siblings,
# which by itself gives an FST of about 0.01 between the periods (trsu_pairwise_distances.R).
FST_LEFT_OUT <- c("TRSU")

museum_colour <- "#D4AF37"; modern_colour <- "#1D3F87"   # gold for the historical birds, navy blue for the modern
period_colours <- c(Historical = museum_colour, Modern = modern_colour)
both_colour <- "#A62F45"   # where a symbol stands for both periods: the crimson that completes the triad with the gold and the navy
all_species <- species$species
species_shapes <- setNames(c(21, 22, 24, 23, 25, 4)[seq_along(all_species)], all_species)
minus <- function(x) gsub("-", "\u2212", format(x, trim = TRUE, drop0trailing = TRUE))   # a true minus sign on the axes
short_name <- function(x) sub("^(\\w)\\w+ ", "\\1. ", x)   # "C. hypoxanthus"

# The y titles of A and D have a superscript, which makes their box taller than that of a plain title, and the
# titles are lined up by the top of the box. The plain titles that share a column with them (B, E) therefore
# carry an invisible superscript on each side, so that the letters of both stand on the same line.
base <- theme_classic(base_size = 7, base_family = "Helvetica") +
  theme(axis.text = element_text(colour = "black", size = 6),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        strip.background = element_blank(), strip.text = element_text(size = 6.5),
        legend.key.size = unit(3, "mm"), legend.text = element_text(size = 6), legend.title = element_blank(),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
        plot.title = element_text(size = 7.5, face = "bold", hjust = 0, margin = margin(b = 3)),
        plot.tag = element_text(size = 9, face = "bold"), plot.margin = margin(3, 4, 3, 3))

# a table of the ladder for every species that has it (NULL if none has)
ladder_path <- function(i, name) {
  paths <- c(file.path(root, "results", paste0(species$prefix[i], "_ladder_", name, ".tsv")),
             file.path(root, species$code[i], "ladder", paste0(name, ".tsv")))
  paths[file.exists(paths)][1]
}
read_ladder <- function(name, needed = TRUE) {
  tables <- lapply(seq_len(nrow(species)), function(i) {
    path <- ladder_path(i, name)
    if (is.na(path)) return(NULL)
    read_tsv(path, show_col_types = FALSE) |> mutate(code = species$code[i], species = species$species[i])
  })
  if (all(sapply(tables, is.null))) { if (needed) stop("no ", name, " table for any species"); return(NULL) }
  bind_rows(tables)
}
# species with the three tables of the ladder; the others are drawn as empty panels
with_tables <- species$species[sapply(seq_len(nrow(species)), function(i)
  !anyNA(sapply(c("heterozygosity", "steps", "period_steps"), function(name) ladder_path(i, name))))]
waiting <- setdiff(species$species, with_tables)

# ---------------------------------------------------------------- data: the ladder
birds <- read_ladder("heterozygosity") |> filter(sites == SITES, depth == "full", species %in% with_tables)
steps <- read_ladder("steps") |> filter(sites == SITES, depth == "full", species %in% with_tables)
periods <- read_ladder("period_steps") |> filter(sites == SITES, depth == "full", species %in% with_tables)

as_period <- function(x) factor(ifelse(x %in% c("historical", "museum", "Museum"), "Historical", "Modern"), levels = c("Historical", "Modern"))
ladder_birds <- birds |> filter(step %in% names(STEPS)) |>
  transmute(species = factor(species, levels = all_species), sample, period = as_period(period),
            step = factor(STEPS[step], levels = STEPS), heterozygosity)
ladder_means <- ladder_birds |> group_by(species, period, step) |> summarise(heterozygosity = mean(heterozygosity), .groups = "drop")
# written in each panel of A: the change from historical to modern at the first and at the last step
change <- ladder_means |> pivot_wider(names_from = period, values_from = heterozygosity) |>
  mutate(change = 100 * (Modern / Historical - 1)) |> select(species, step, change) |>
  pivot_wider(names_from = step, values_from = change)
change$label <- gsub("-", "\u2212", sprintf("%.0f%% \u2192 %+.1f%%", change[[STEPS[1]]], change[[STEPS[length(STEPS)]]]))
change$step <- (length(STEPS) + 1) / 2   # centred under the name of the species

tajima <- periods |> filter(step %in% names(STEPS)) |>
  select(species, step, Historical = tajimas_d_mean_museum, Modern = tajimas_d_mean_modern) |>
  pivot_longer(c(Historical, Modern), names_to = "period", values_to = "D") |>
  mutate(step = factor(STEPS[step], levels = STEPS), period = factor(period, levels = c("Historical", "Modern")),
         species = factor(species, levels = all_species))

fst <- read_ladder("fst", needed = FALSE)
if (!is.null(fst)) fst <- fst |> filter(!code %in% FST_LEFT_OUT, sites == SITES, depth == "full", estimator %in% names(FST_ESTIMATORS), step %in% names(STEPS)) |>
  mutate(step = factor(STEPS[step], levels = STEPS), species = factor(species, levels = all_species)) |>
  group_by(species) |> filter(n() == length(STEPS) * length(FST_ESTIMATORS)) |> ungroup()   # only species with every value
if (!is.null(fst) && nrow(fst) == 0) fst <- NULL   # panel C stays empty until a species has all its values

# where each reanalysed species ends once errors and damage are modelled
modelled <- steps |> filter(step == "error_model") |>
  transmute(species, museum_model = museum_mean, modern_model = modern_mean, h_change_model = change_museum_to_modern_percent) |>
  left_join(periods |> filter(step == "error_model") |> transmute(species, d_change_model = tajimas_d_change), by = "species")

# ---------------------------------------------------------------- data: the published tables
table_s1 <- read_tsv(file.path(root, "Liu2026_tableS1.tsv"), show_col_types = FALSE)
by_species <- read_tsv(file.path(root, "results", "table_checks_species.tsv"), show_col_types = FALSE) |>
  left_join(modelled, by = "species") |>
  mutate(reanalysed = factor(ifelse(species %in% modelled$species, species, NA), levels = all_species))
# panels of A kept for the species whose tables are not there yet: the range of their published values
empty_panels <- table_s1 |> filter(species %in% waiting) |> group_by(species) |>
  summarise(heterozygosity = if (n()) max(h_paper) else NA_real_, .groups = "drop") |>
  mutate(species = factor(species, levels = all_species), step = factor(STEPS[2], levels = STEPS))

# major axis of museum on modern heterozygosity
pc <- prcomp(by_species[, c("h_paper_modern", "h_paper_historical")])
ma_slope <- pc$rotation[2, 1] / pc$rotation[1, 1]
ma_intercept <- mean(by_species$h_paper_historical) - ma_slope * mean(by_species$h_paper_modern)
line_names <- c("no change", sprintf("modern + %.4f", ma_intercept))
lines_d <- tibble(what = factor(line_names, levels = line_names), intercept = c(0, ma_intercept), slope = c(1, ma_slope))

# every bird against the mean of the birds of its species and period
spread <- table_s1 |> group_by(species, period) |> mutate(deviation = h_paper - mean(h_paper)) |> ungroup() |>
  mutate(period = as_period(period))

# ---------------------------------------------------------------- top row
step_axis <- theme(axis.title.x = element_blank(), axis.text.x = element_text(size = 5.3, lineheight = 0.9))
shown <- with_tables   # species in the legend

pA <- ggplot(ladder_birds, aes(step, heterozygosity * 1e3, colour = period)) +
  geom_line(aes(group = sample), linewidth = 0.25, alpha = 0.75, linetype = "42") +   # each bird: thin dashed line
  geom_point(aes(shape = species), size = 0.9, fill = "white", stroke = 0.3, show.legend = FALSE) +   # small open symbol of the species
  geom_line(data = ladder_means, aes(group = period), linewidth = 0.8) +
  # the means carry the open symbol of the species, as in B to D
  geom_point(data = ladder_means, aes(shape = species), size = 1.6, fill = "white", stroke = 0.6, show.legend = FALSE) +
  geom_blank(data = empty_panels, inherit.aes = FALSE, aes(step, heterozygosity * 1e3)) +
  geom_text(data = empty_panels, inherit.aes = FALSE, aes(step, heterozygosity * 1e3 / 2), label = "to be added",
            size = 2, colour = "grey50") +
  geom_text(data = change, inherit.aes = FALSE, aes(step, -Inf, label = label), hjust = 0.5, vjust = -0.7, size = 2.1) +
  facet_wrap(~species, ncol = 3, scales = "free_y", drop = FALSE, labeller = as_labeller(short_name)) +
  scale_x_discrete(drop = FALSE, expand = expansion(add = 0.33)) +   # steps spread out, so that their labels do not touch
  scale_colour_manual(values = period_colours) +
  scale_shape_manual(values = species_shapes, guide = "none") +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.06))) +
  labs(y = expression("Heterozygosity (\u00d7 " * 10^-3 * ")"), title = "Reanalysis of the data: 6 species") +
  base + step_axis + theme(strip.text = element_text(size = 6.5, face = "italic", margin = margin(1.5, 0, 1.5, 0)),
                           panel.spacing.y = unit(2, "mm"), panel.spacing.x = unit(4.5, "mm"),
                           axis.text.x = element_text(size = 5, lineheight = 0.9)) +
  guides(colour = guide_legend(order = 1, override.aes = list(linewidth = 0.6, alpha = 1, size = 1.6)))

pB <- ggplot(tajima, aes(step, D, colour = period, group = interaction(species, period))) +
  geom_line(linewidth = 0.4, show.legend = FALSE) +
  geom_point(aes(shape = species), size = 1.4, fill = "white", stroke = 0.5, show.legend = TRUE) +
  scale_colour_manual(values = period_colours, guide = "none") +
  scale_shape_manual(values = species_shapes, limits = shown, labels = short_name) +
  scale_y_continuous(labels = minus) +
  labs(y = expression(phantom(10^-3) * "Tajima's " * italic(D) * phantom(10^-3))) +   # see `base`: room for a superscript
  base + step_axis + theme(legend.text = element_text(face = "italic")) +
  guides(shape = guide_legend(order = 2, override.aes = list(colour = "black")))

fst_axis <- labs(y = expression(italic(F)[ST] * " between periods"))
if (is.null(fst)) {
  pC <- ggplot(tibble(step = factor(STEPS, levels = STEPS), fst = c(0, NA, FST_REPORTED[2])), aes(step, fst)) +
    geom_blank() + fst_axis + base + step_axis
} else {
  # The y axis is broken in two: the default estimator above, Hudson's below, both drawn to the same scale
  # (the same distance on the page is the same change in FST), so that the change between steps can be seen.
  part <- function(x) factor(x, levels = names(FST_ESTIMATORS))
  fst <- mutate(fst, estimator = part(estimator))
  last <- filter(fst, step == STEPS[length(STEPS)])
  top <- fst$fst_weighted[fst$estimator == "as_published"]; low <- fst$fst_weighted[fst$estimator == "hudson"]
  one_copy <- tibble(estimator = part("as_published"), value = FST_ONE_COPY, label = names(FST_ONE_COPY))
  # the range of each part of the axis
  ranges <- tibble(estimator = part(rep(names(FST_ESTIMATORS), each = 2)), step = factor(STEPS[1], levels = STEPS),
                   fst_weighted = c(FST_REPORTED[1], max(top, FST_ONE_COPY) + 0.008, min(0, low) - 0.0015, max(low) + 0.003))
  # the name of each estimator, written to the right of its lines
  fst_names <- tibble(estimator = part(names(FST_ESTIMATORS)), label = FST_ESTIMATORS,
                      fst_weighted = c(max(top, FST_ONE_COPY) + 0.0045, max(low) - 0.001))
  pC <- ggplot(fst, aes(step, fst_weighted)) +
    geom_blank(data = ranges) +
    geom_rect(data = tibble(estimator = part("as_published")), inherit.aes = FALSE, fill = "grey93",
              aes(xmin = -Inf, xmax = Inf, ymin = FST_REPORTED[1], ymax = Inf)) +
    geom_hline(data = tibble(estimator = part("hudson")), aes(yintercept = 0), linewidth = 0.3, colour = "grey40") +
    geom_hline(data = one_copy, aes(yintercept = value), linewidth = 0.3, linetype = "dashed", colour = "grey30") +
    geom_text(data = one_copy, aes(x = Inf, y = value, label = label), hjust = 1.06, vjust = -0.45, size = 1.9, colour = "grey30") +
    geom_line(aes(group = species), linewidth = 0.4, colour = both_colour) +
    geom_point(aes(shape = species, fill = estimator), size = 1.4, stroke = 0.5, colour = both_colour, show.legend = FALSE) +
    geom_text(data = fst_names, aes(x = length(STEPS) + 0.22, label = label), hjust = 0, size = 1.9, lineheight = 0.9) +
    facet_grid(estimator ~ ., scales = "free_y", space = "free_y") +
    scale_x_discrete(drop = FALSE, expand = expansion(add = c(0.4, 1.15))) +   # room at the right for the names
    scale_shape_manual(values = species_shapes, limits = shown) +
    scale_fill_manual(values = c(as_published = both_colour, hudson = "white")) +
    scale_y_continuous(breaks = function(limits) if (max(limits) > 0.03) seq(0, 0.2, 0.01) else seq(-0.02, 0.03, 0.005),
                       labels = minus, expand = expansion(0)) +
    fst_axis + base + step_axis +
    theme(axis.text.x = element_text(size = 5, lineheight = 0.9), strip.text = element_blank(), panel.spacing.y = unit(2.5, "mm"))
}

# ---------------------------------------------------------------- published tables
arrow_end <- arrow(length = unit(1.3, "mm"), type = "closed")
hit <- filter(by_species, !is.na(reanalysed))

# the key of the three lines, drawn in the top left corner of the panel
d_top <- 1.04e3 * c(max(by_species$h_paper_modern), max(by_species$h_paper_historical))
key_d <- lines_d |> mutate(x = 0.03 * d_top[1], xend = 0.14 * d_top[1], y = d_top[2] * (0.99 - 0.055 * (seq_along(what) - 1)))

pD <- ggplot(by_species, aes(h_paper_modern * 1e3, h_paper_historical * 1e3)) +
  geom_abline(data = lines_d, aes(intercept = intercept * 1e3, slope = slope, linetype = what), linewidth = 0.35, show.legend = FALSE) +
  geom_segment(data = key_d, inherit.aes = FALSE, aes(x = x, xend = xend, y = y, yend = y, linetype = what), linewidth = 0.35, show.legend = FALSE) +
  geom_text(data = key_d, inherit.aes = FALSE, aes(x = xend + 0.02 * d_top[1], y = y, label = what), hjust = 0, size = 2) +
  geom_point(size = 1, colour = both_colour) +
  geom_segment(data = filter(hit, !is.na(museum_model)),
               aes(xend = modern_model * 1e3, yend = museum_model * 1e3), linewidth = 0.35, arrow = arrow_end) +
  geom_point(data = arrange(hit, reanalysed), aes(shape = reanalysed), size = 1.6, fill = "white", stroke = 0.6, show.legend = FALSE) +   # open symbols
  scale_shape_manual(values = species_shapes, limits = shown) +
  scale_linetype_manual(values = c("solid", "longdash")) +
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.04))) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.04))) +
  labs(x = expression("Modern heterozygosity (\u00d7 " * 10^-3 * ")"), y = expression("Historical heterozygosity (\u00d7 " * 10^-3 * ")"),
       title = "Published tables: 62 species") +
  base +   # the same length for the same heterozygosity on both axes: set by the sizes of the layout (below)
  # the x title is placed below the two-line step labels of A, which share its row: bring it back up to its own axis
  theme(axis.title.x = element_text(margin = margin(t = -4)))

pE <- ggplot(spread, aes(deviation * 1e3, fill = period, colour = period)) +
  geom_histogram(binwidth = 0.25, boundary = 0.125, position = "identity", alpha = 0.55, linewidth = 0.25, show.legend = FALSE) +
  scale_fill_manual(values = period_colours) + scale_colour_manual(values = period_colours) +
  scale_x_continuous(labels = minus) + scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  # the title on two lines; it is pulled up because patchwork puts it below the two-line labels of B and C
  labs(x = "Individual heterozygosity (\u00d7 10<sup>\u22123</sup>)<br>minus species mean", y = expression(phantom(10^-3) * "Individuals" * phantom(10^-3))) +
  base + theme(axis.title.x = ggtext::element_markdown(lineheight = 1.1, margin = margin(t = -3)))

# ---------------------------------------------------------------- assemble
# left: A (two rows of three species), with B and C under it; right: D beside A, E beside B and C.
# One legend under the whole figure.
# Width of the column of D and E, relative to that of B or of C. D has the same scale on both axes, so its
# shape is fixed; this value makes the column as wide as D needs (wider leaves empty space beside D).
# The right column and the top row are given in cm, so that the panel of D has the same length for the same
# heterozygosity on both axes and D and E still share one column (y axes and their titles in line).
# coord_fixed() would do the first but centres the panel of D in the column.
D_WIDTH_CM <- 3.75
d_ranges <- ggplot_build(pD)$layout$panel_params[[1]]
d_height_cm <- D_WIDTH_CM * diff(d_ranges$y.range) / diff(d_ranges$x.range)
design <- "
AAD
BCE
"
figure <- pA + pB + pC + pD + pE +
  plot_layout(design = design, widths = unit(c(1, 1, D_WIDTH_CM), c("null", "null", "cm")),
              heights = unit(c(d_height_cm, 1), c("cm", "null")), guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag.position = c(0, 1), legend.position = "bottom", legend.box = "horizontal",
        legend.spacing.x = unit(6, "mm"))

out <- file.path(root, "response", "figs", "fig1_reanalysis_and_published_tables")
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)   # the folder is not kept in the repository
ggsave(paste0(out, ".pdf"), figure, width = 18.4, height = 13.5, units = "cm", device = cairo_pdf)
ggsave(paste0(out, ".png"), figure, width = 18.4, height = 13.5, units = "cm", dpi = 400)
message("written: ", out, ".pdf and .png")

#!/usr/bin/env Rscript
# chry_family.R — builds img/chry_family.png and img/chry_similarity.png
#
#   usage:  Rscript chry_family.R [data_dir] [out_dir]
#
# The allele-sharing percentages are printed by analysis.py.

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
DATA <- if (length(args) >= 1) args[1] else "data"
OUT  <- if (length(args) >= 2) args[2] else "."

FLOOR <- 0.002

SURFACE <- "#fcfcfb"; INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"
GRIDC <- "#e1e0d9"
MALE <- "#2a78d6"; FEMALE <- "#eb6834"
MALE_L <- "#7fb0ea"; FEMALE_L <- "#f3a07c"
CLASS_COLOURS <- c("XTR" = "#00b894", "centromeric satellite" = "#f2a600",
                   "proximal-PAR2 satellite" = "#6a4ce2", "MSY unique" = "#7d7c77")

base_theme <- theme_minimal(base_size = 13) +
  theme(plot.background = element_rect(fill = SURFACE, colour = NA),
        panel.background = element_rect(fill = SURFACE, colour = NA),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = GRIDC, linewidth = 0.3),
        axis.text = element_text(colour = MUTED, size = 10),
        axis.title = element_text(colour = INK2, size = 11.5),
        strip.text = element_text(colour = INK2, size = 11, hjust = 0),
        plot.title = element_text(colour = INK, size = 13.5, hjust = 0),
        plot.subtitle = element_text(colour = INK2, size = 11.5, hjust = 0),
        plot.margin = margin(8, 10, 8, 10))

windows <- read.delim(file.path(DATA, "windows.tsv")) %>%
  filter(nfrac < 0.5, !grepl("PAR1|PAR2\\(", class))

people <- tribble(
  ~column,               ~label,                              ~colour,
  "NA12878_mother",      "XX  NA12878 · mother",              FEMALE,
  "NA12879_daughter",    "XX  NA12879 · her daughter",        FEMALE_L,
  "NA12882_son",         "XY  NA12882 · her son",             MALE,
  "NA12889_unrel_male",  "XY  NA12889 · her father-in-law",   MALE_L
)

tracks <- windows %>%
  select(start, all_of(people$column)) %>%
  pivot_longer(-start, names_to = "column", values_to = "depth") %>%
  inner_join(people, by = "column") %>%
  mutate(mb = start / 1e6,
         depth = pmax(depth, FLOOR),
         label = factor(label, levels = people$label))

depth_panel <- function(data, title, breaks, show_labels) {
  ggplot(data, aes(mb, depth, colour = colour)) +
    geom_hline(yintercept = 0.5, linetype = "dashed", colour = MUTED, linewidth = 0.35) +
    geom_line(linewidth = 0.45) +
    scale_colour_identity() +
    scale_y_log10(breaks = c(0.01, 0.1, 0.5, 1, 10, 100),
                  labels = c("0.01", "0.1", "0.5", "1", "10", "100"),
                  limits = c(FLOOR, 150)) +
    scale_x_continuous(breaks = breaks, labels = function(x) format(x, drop0trailing = TRUE)) +
    facet_grid(label ~ ., switch = "y") +
    labs(subtitle = title, x = NULL, y = NULL) +
    base_theme +
    theme(strip.placement = "outside",
          strip.text.y.left = if (show_labels) element_text(angle = 0, hjust = 1, size = 11)
                              else element_blank(),
          axis.text.y = if (show_labels) element_text() else element_blank(),
          plot.subtitle = element_text(colour = INK2, size = 10.5),
          panel.spacing.y = unit(10, "pt"))
}

family <- depth_panel(filter(tracks, mb < 30), "chrY 2.8–26.6 Mb: Yp and proximal Yq",
                      c(5, 10, 15, 20, 25), TRUE) +
  depth_panel(filter(tracks, mb > 50), "near PAR2", c(56.7, 56.85), FALSE) +
  plot_layout(widths = c(12, 1.1)) +
  plot_annotation(
    title = "chrY read depth in one family, GRCh38, DRAGEN v4.2.4",
    subtitle = "The two XX samples have no Y chromosome. Dashed line: one copy of a haploid chromosome (0.5x).",
    caption = "x: chrY position (Mb) · y: depth ÷ autosomal mean, 10 kb windows",
    theme = base_theme + theme(plot.caption = element_text(colour = MUTED, size = 10.5, hjust = 0.5)))

ggsave(file.path(OUT, "chry_family.png"), family, width = 14.4, height = 8.4, dpi = 100, bg = SURFACE)

others <- tribble(
  ~column,               ~label,
  "NA12879_daughter",    "XX  NA12879 · her daughter",
  "NA12882_son",         "XY  NA12882 · her son",
  "NA12889_unrel_male",  "XY  NA12889 · her father-in-law"
)

pairs <- windows %>%
  select(class, mother = NA12878_mother, all_of(others$column)) %>%
  pivot_longer(all_of(others$column), names_to = "column", values_to = "other") %>%
  inner_join(others, by = "column") %>%
  mutate(label = factor(label, levels = others$label),
         class = factor(class, levels = names(CLASS_COLOURS)))

correlations <- pairs %>%
  group_by(label) %>%
  summarise(r = sprintf("r = %.2f", cor(mother, other)), .groups = "drop")

scatter <- ggplot(pairs, aes(pmax(mother, FLOOR), pmax(other, FLOOR), colour = class)) +
  geom_point(size = 1.1, alpha = 0.65, stroke = 0) +
  geom_text(data = correlations, aes(x = 0.003, y = 60, label = r),
            inherit.aes = FALSE, hjust = 0, size = 4.6, colour = INK) +
  scale_colour_manual(values = CLASS_COLOURS, name = NULL) +
  scale_x_log10(breaks = c(0.01, 0.1, 1), labels = c("0.01", "0.1", "1")) +
  scale_y_log10(breaks = c(0.01, 0.1, 1, 10, 100), labels = c("0.01", "0.1", "1", "10", "100")) +
  facet_wrap(~label, nrow = 1) +
  labs(title = "Depth in each 10 kb chrY window, NA12878 (XX, mother) against three relatives",
       x = "NA12878 depth ÷ autosomal mean", y = "relative's depth ÷ autosomal mean") +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  base_theme +
  theme(legend.position = "bottom", legend.text = element_text(colour = INK2, size = 11),
        panel.grid.major.x = element_line(colour = GRIDC, linewidth = 0.3))

sharing <- tribble(
  ~label,                                ~pct,  ~colour,
  "XX  NA12879\nher daughter",           97.7,  FEMALE_L,
  "XY  NA12882\nher son",                21.6,  MALE,
  "XY  NA12886\nher son",                18.3,  MALE,
  "XY  NA12889\nher father-in-law",      15.2,  MALE_L,
  "XY  NA12891\nher father",             39.0,  MALE_L
) %>% mutate(label = factor(label, levels = label))

bars <- ggplot(sharing, aes(label, pct, fill = colour)) +
  geom_col(width = 0.62) +
  geom_text(aes(label = sprintf("%.1f%%", pct)), vjust = -0.5, size = 4.4, colour = INK2) +
  scale_fill_identity() +
  scale_y_continuous(limits = c(0, 108), breaks = c(0, 50, 100), expand = expansion(0)) +
  labs(title = "Share of the 1,003 non-reference alleles in NA12878's chrY reads (X-transposed region) found in each relative",
       x = NULL, y = "% of her alleles") +
  base_theme +
  theme(axis.text.x = element_text(colour = INK2, size = 10.5))

ggsave(file.path(OUT, "chry_similarity.png"), scatter / bars + plot_layout(heights = c(1.15, 1)),
       width = 13.5, height = 9.6, dpi = 100, bg = SURFACE)

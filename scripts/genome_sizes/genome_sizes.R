#!/usr/bin/env Rscript
# genome_sizes.R — builds img/genome_sizes.png from the README's largest and
# smallest genome lists
#
#   usage:  Rscript genome_sizes.R [out_dir]

suppressPackageStartupMessages(library(ggplot2))

args <- commandArgs(trailingOnly = TRUE)
OUT <- if (length(args) >= 1) args[1] else "."

SURFACE <- "#fcfcfb"; INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"
GRIDC <- "#e1e0d9"
STATUS_COLOURS <- c("sequenced" = "#2a78d6", "not sequenced" = "#eb6834",
                    "for scale" = "#7d7c77")

genomes <- read.table(header = TRUE, sep = "|", strip.white = TRUE, text = "
name                                  | bp      | low     | high    | status
Polychaos dubium (amoeba)             | 6.7e11  | 6.0e11  | 1.3e12  | not sequenced
Dinoflagellates                       | 2.5e11  | NA      | NA      | not sequenced
Tmesipteris oblanceolata (fork fern)  | 1.6e11  | NA      | NA      | not sequenced
Paris japonica                        | 1.49e11 | NA      | NA      | not sequenced
Tmesipteris obliqua                   | 1.47e11 | NA      | NA      | not sequenced
South American lungfish               | 9.1e10  | NA      | NA      | sequenced
European mistletoe                    | 9.0e10  | NA      | NA      | sequenced
Antarctic krill                       | 4.8e10  | NA      | NA      | sequenced
Australian lungfish                   | 4.3e10  | NA      | NA      | sequenced
Axolotl                               | 3.2e10  | NA      | NA      | sequenced
Wild garlic                           | 3.0e10  | NA      | NA      | not sequenced
Human                                 | 3.1e9   | NA      | NA      | for scale
E. coli                               | 4.6e6   | NA      | NA      | for scale
Pandoravirus                          | 2.5e6   | NA      | NA      | sequenced
Mycoplasma genitalium                 | 5.8e5   | NA      | NA      | sequenced
Sukunaarchaeum mirabile               | 2.38e5  | NA      | NA      | sequenced
Carsonella ruddii                     | 1.6e5   | NA      | NA      | sequenced
Nasuia deltocephalinicola             | 1.12e5  | NA      | NA      | sequenced
Vidania (planthopper symbiont)        | 5.0e4   | NA      | NA      | sequenced
")
genomes$name <- factor(genomes$name, levels = rev(genomes$name))
genomes$status <- factor(genomes$status, levels = names(STATUS_COLOURS))

label_bp <- function(x) {
  ifelse(x >= 1e12, paste0(x / 1e12, " Tb"),
  ifelse(x >= 1e9, paste0(x / 1e9, " Gb"),
         ifelse(x >= 1e6, paste0(x / 1e6, " Mb"), paste0(x / 1e3, " kb"))))
}

p <- ggplot(genomes, aes(x = bp, y = name, colour = status)) +
  geom_segment(aes(x = low, xend = high, yend = name), linewidth = 1.2,
               alpha = 0.5, na.rm = TRUE, show.legend = FALSE) +
  geom_point(size = 3) +
  scale_x_log10(breaks = 10^(5:12), labels = label_bp) +
  scale_colour_manual(values = STATUS_COLOURS, name = NULL) +
  labs(x = "Genome size (log scale)", y = NULL,
       title = "The largest and smallest known genomes") +
  theme_minimal(base_size = 13) +
  theme(plot.background = element_rect(fill = SURFACE, colour = NA),
        panel.background = element_rect(fill = SURFACE, colour = NA),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = GRIDC, linewidth = 0.3),
        axis.text.x = element_text(colour = MUTED, size = 10),
        axis.text.y = element_text(colour = INK2, size = 10.5),
        axis.title = element_text(colour = INK2, size = 11.5),
        plot.title = element_text(colour = INK, size = 13.5, hjust = 0),
        plot.subtitle = element_text(colour = INK2, size = 11.5, hjust = 0),
        plot.title.position = "plot",
        legend.position = "top", legend.justification = "left",
        legend.text = element_text(colour = INK2, size = 10.5),
        plot.margin = margin(8, 14, 8, 10))

ggsave(file.path(OUT, "genome_sizes.png"), p, width = 8, height = 6, dpi = 150,
       bg = SURFACE)

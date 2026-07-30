### diagnosticPlots.R -----------------------------------------------------------
### Diagnostic figures for the Phase 4 deliverable `sizeclass_carbon_ctd.csv`
### (210 bottles x 21 columns; see PLAN_sizeclass_carbon_dataset.md and
###  sizeclass_carbon_ctd_DICTIONARY.md).
###
### Purpose is diagnosis, not presentation: coverage, distributions, the
### documented caveats (phyto_C > POC, the nanoeukaryote 15 pg C/cell factor,
### the TONGA_2019 ambiguous bottles) and the carbon <-> optics relationships
### that the dataset exists to support.
###
### Run from the parent directory, like the rest of the pipeline:
###   setwd("C:/Users/petit/Documents"); source("phytofloat_nick/diagnosticPlots.R")
### Writes PNGs to phytofloat_nick/diagnostics/ and prints a text summary.

library(tidyverse)
library(patchwork)
library(ragg)

inDir  <- "phytofloat_nick"
outDir <- file.path(inDir, "diagnostics")
if (!dir.exists(outDir)) dir.create(outDir)

d <- read_csv(file.path(inDir, "sizeclass_carbon_ctd.csv"), show_col_types = FALSE)
d$DEPTH_BIN[is.na(d$DEPTH_BIN)] <- "unlabelled"
d$DEPTH_BIN <- factor(d$DEPTH_BIN, levels = c("SURF", "DCM", "SDCM", "unlabelled"))
d$CRUISE <- factor(d$CRUISE, levels = sort(unique(d$CRUISE)))

## palette -----------------------------------------------------------------
## Categorical: first three slots only (all-pairs CVD-safe). Size class is also
## carried by facet strip or direct label everywhere, so identity is never
## colour-alone.
sizeCols <- c(pico = "#2a78d6", nano = "#eb6834", micro = "#1baf7a")
binCols  <- c(SURF = "#2a78d6", DCM = "#eb6834", SDCM = "#1baf7a", unlabelled = "#8a8983")
seqBlue  <- c("#cde2fb", "#86b6ef", "#3987e5", "#256abf", "#0d366b")
divBR    <- c("#0d366b", "#2a78d6", "#9ec5f4", "#f0efec", "#f2a3a2", "#e34948", "#8f2020")

surface <- "#fcfcfb"; inkHi <- "#0b0b0b"; inkLo <- "#52514e"; inkMute <- "#8a8983"

theme_pf <- function(base = 10) {
  theme_minimal(base_size = base) +
    theme(
      plot.background   = element_rect(fill = surface, colour = NA),
      panel.background  = element_rect(fill = surface, colour = NA),
      panel.grid.major  = element_line(colour = "#e6e5e1", linewidth = 0.3),
      panel.grid.minor  = element_blank(),
      axis.text         = element_text(colour = inkLo),
      axis.title        = element_text(colour = inkLo, size = base - 0.5),
      plot.title        = element_text(colour = inkHi, face = "bold", size = base + 2),
      plot.subtitle     = element_text(colour = inkLo, size = base - 0.5),
      plot.caption      = element_text(colour = inkMute, size = base - 2, hjust = 0),
      strip.text        = element_text(colour = inkHi, face = "bold", size = base - 0.5),
      legend.position   = "top",
      legend.title      = element_text(colour = inkLo, size = base - 1),
      legend.text       = element_text(colour = inkLo, size = base - 1),
      legend.key.height = unit(9, "pt")
    )
}

savePlot <- function(p, file, w, h) {
  agg_png(file.path(outDir, file), width = w, height = h, units = "in", res = 200,
          background = surface)
  print(p); dev.off()
  print(paste("wrote", file))
}

logLab <- function(x) format(x, big.mark = "", trim = TRUE, scientific = FALSE, drop0trailing = TRUE)

## long form used by several figures ---------------------------------------
dLong <- d %>%
  select(CRUISE, STATION, BOTTLE, DEPTH, DEPTH_BIN, CLASS, biome, TEMP, PSAL,
         CHL_470, BBP_700, CP, POC, phyto_C, pico_C, nano_C, micro_C) %>%
  pivot_longer(c(pico_C, nano_C, micro_C), names_to = "size_class", values_to = "C") %>%
  mutate(size_class = factor(sub("_C$", "", size_class), levels = c("pico", "nano", "micro")))

################################################################################
## FIG 1 - coverage: what is actually in the file
################################################################################

cruiseN <- d %>% count(CRUISE) %>% mutate(CRUISE = fct_rev(CRUISE))

p1a <- ggplot(cruiseN, aes(n, CRUISE)) +
  geom_col(fill = "#2a78d6", width = 0.62) +
  geom_text(aes(label = n), hjust = -0.35, size = 3, colour = inkLo) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(title = "a. Bottles per cruise", x = "bottles", y = NULL) +
  theme_pf() + theme(panel.grid.major.y = element_blank())

p1b <- ggplot(d, aes(DEPTH, fct_rev(CRUISE), colour = DEPTH_BIN)) +
  geom_point(position = position_jitter(height = 0.16, width = 0), size = 1.9, alpha = 0.85) +
  geom_point(data = filter(d, BOTTLE_AMBIGUOUS),
             shape = 21, size = 3.4, stroke = 0.7, colour = "#e34948", fill = NA) +
  scale_colour_manual(values = binCols, name = "sampling target") +
  scale_x_continuous(breaks = c(0, 100, 200, 300, 400)) +
  labs(title = "b. Sampling depths", x = "bottle depth (dbar)", y = NULL,
       caption = "red rings: BOTTLE_AMBIGUOUS (6 TONGA_2019 rows, one bottle number on two casts)") +
  theme_pf() + theme(panel.grid.major.y = element_blank())

fig1 <- (p1a | p1b) + plot_layout(widths = c(1, 2)) +
  plot_annotation(title = "Coverage of sizeclass_carbon_ctd.csv",
                  subtitle = "210 complete-case bottles, 12 cruises, 0-398 dbar",
                  theme = theme_pf())
savePlot(fig1, "fig1_coverage.png", 11, 5)

################################################################################
## FIG 2 - carbon distributions per size class and cruise
################################################################################

fig2 <- ggplot(dLong, aes(CRUISE, C, fill = size_class, colour = size_class)) +
  geom_boxplot(width = 0.6, outlier.shape = NA, alpha = 0.25, linewidth = 0.35) +
  geom_point(position = position_jitter(width = 0.14), size = 1.1, alpha = 0.55) +
  scale_y_log10(labels = logLab) +
  scale_fill_manual(values = sizeCols, guide = "none") +
  scale_colour_manual(values = sizeCols, guide = "none") +
  facet_grid(size_class ~ ., scales = "free_y") +
  labs(title = "Size-class carbon by cruise",
       subtitle = "log scale; box = IQR + median, points = individual bottles",
       x = NULL, y = expression(paste("carbon (", mu, "g C / L)")),
       caption = paste0("nano_C spans ", sprintf("%.3f", min(d$nano_C)), " - ",
                        sprintf("%.1f", max(d$nano_C)),
                        " ug C/L on a fixed 15 pg C/cell factor - the widest range of the three")) +
  theme_pf() +
  theme(axis.text.x = element_text(angle = 40, hjust = 1))
savePlot(fig2, "fig2_distributions.png", 10, 7.5)

################################################################################
## FIG 3 - community composition
################################################################################

frac <- dLong %>%
  group_by(CRUISE, STATION, BOTTLE, DEPTH, DEPTH_BIN) %>%
  mutate(f = C / sum(C)) %>%
  ungroup()

fracCruise <- frac %>%
  group_by(CRUISE, size_class) %>%
  summarize(f = mean(f), .groups = "drop") %>%
  group_by(CRUISE) %>%
  arrange(desc(size_class), .by_group = TRUE) %>%
  mutate(ypos = cumsum(f) - f / 2) %>%
  ungroup()

p3a <- ggplot(fracCruise, aes(CRUISE, f, fill = size_class)) +
  geom_col(width = 0.66, colour = surface, linewidth = 0.7) +
  geom_text(data = filter(fracCruise, f >= 0.08),
            aes(y = ypos, label = paste0(round(100 * f), "%")),
            size = 2.7, colour = "white", fontface = "bold") +
  scale_fill_manual(values = sizeCols, name = NULL) +
  scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.02))) +
  labs(title = "a. Mean bottle composition per cruise", x = NULL, y = "share of phyto_C") +
  theme_pf() +
  theme(axis.text.x = element_text(angle = 40, hjust = 1),
        panel.grid.major.x = element_blank())

p3b <- ggplot(frac, aes(f, DEPTH, colour = size_class)) +
  geom_point(size = 1.5, alpha = 0.6) +
  scale_y_reverse() +
  scale_x_continuous(labels = scales::percent) +
  scale_colour_manual(values = sizeCols, guide = "none") +
  facet_wrap(~ size_class, nrow = 1) +
  labs(title = "b. Composition with depth", x = "share of phyto_C", y = "depth (dbar)") +
  theme_pf()

fig3 <- (p3a / p3b) + plot_layout(heights = c(1.15, 1)) +
  plot_annotation(caption = paste("shares are the mean of per-bottle fractions.",
                                  "nano_C is cytometry-only - the nano/micro boundary is",
                                  "instrumental gating, not an agreed size cutoff"),
                  theme = theme_pf())
savePlot(fig3, "fig3_composition.png", 9.5, 8)

################################################################################
## FIG 4 - carbon budget closure against measured POC (documented caveat)
################################################################################

dp <- filter(d, !is.na(POC)) %>% mutate(ratio = phyto_C / POC)
nOver <- sum(dp$ratio > 1)

p4a <- ggplot(dp, aes(POC, phyto_C)) +
  geom_abline(slope = 1, intercept = 0, colour = inkMute, linetype = "22", linewidth = 0.5) +
  geom_point(size = 1.8, alpha = 0.75, colour = "#2a78d6") +
  scale_x_log10(labels = logLab) + scale_y_log10(labels = logLab) +
  facet_wrap(~ CRUISE, nrow = 3) +
  labs(title = "a. phyto_C vs measured POC", subtitle = "dashed line is 1:1",
       x = expression(paste("POC (", mu, "g C / L)")),
       y = expression(paste("phyto_C (", mu, "g C / L)"))) +
  theme_pf()

p4b <- ggplot(dp, aes(ratio)) +
  geom_histogram(bins = 34, fill = "#2a78d6", colour = surface, linewidth = 0.4) +
  geom_vline(xintercept = 1, colour = "#e34948", linewidth = 0.6) +
  annotate("text", x = 1.12, y = Inf, vjust = 1.6, hjust = 0, size = 3, colour = "#e34948",
           label = paste0(nOver, " of ", nrow(dp), " bottles\nexceed POC")) +
  scale_x_log10(breaks = c(0.05, 0.1, 0.25, 0.5, 1, 2, 4), labels = logLab) +
  labs(title = "b. phyto_C / POC", x = "ratio (log)", y = "bottles") +
  theme_pf()

fig4 <- (p4a | p4b) + plot_layout(widths = c(2.1, 1)) +
  plot_annotation(title = "Carbon closure - the flagged caveat",
                  subtitle = paste0("median phyto_C/POC = ", sprintf("%.3f", median(dp$ratio)),
                                    "; phytoplankton carbon cannot physically exceed total POC, ",
                                    "so the fixed 15 pg C/cell nanoeukaryote factor is too coarse on some cruises"),
                  caption = "DARK_EDGE has no POC at all and is absent from panel a. Reproduced faithfully from the committed method, not corrected.",
                  theme = theme_pf())
savePlot(fig4, "fig4_poc_closure.png", 12.5, 6.5)

################################################################################
## FIG 5 - carbon against the co-located optics
################################################################################

optLong <- dLong %>%
  pivot_longer(c(CHL_470, BBP_700, CP), names_to = "optic", values_to = "optval") %>%
  mutate(optic = factor(optic, levels = c("CHL_470", "BBP_700", "CP")))

## Inf/-Inf placement does not survive a log transform (it becomes NaN and the
## label is dropped), so anchor the annotation on the data range instead.
rhoTab <- optLong %>%
  group_by(size_class, optic) %>%
  summarize(rho = cor(log10(C), log10(optval), method = "spearman"),
            r2  = cor(log10(C), log10(optval))^2,
            xpos = min(C), ypos = max(optval), .groups = "drop") %>%
  mutate(lab = paste0("rho = ", sprintf("%.2f", rho), "\nR2(log) = ", sprintf("%.2f", r2)))

fig5 <- ggplot(optLong, aes(C, optval, colour = size_class)) +
  geom_point(size = 1.4, alpha = 0.55) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = inkLo, linewidth = 0.55) +
  geom_text(data = rhoTab, aes(x = xpos, y = ypos, label = lab), inherit.aes = FALSE,
            hjust = 0, vjust = 1, size = 2.8, colour = inkLo) +
  scale_x_log10(labels = logLab) + scale_y_log10(labels = logLab) +
  scale_colour_manual(values = sizeCols, guide = "none") +
  facet_grid(optic ~ size_class, scales = "free_y",
             labeller = labeller(optic = c(CHL_470 = "CHL_470  (mg m-3)",
                                           BBP_700 = "BBP_700  (m-1)",
                                           CP      = "CP  (m-1)"))) +
  labs(title = "Size-class carbon vs co-located bio-optics",
       subtitle = "log-log, all 210 bottles pooled; grey line is an OLS fit in log space",
       x = expression(paste("carbon (", mu, "g C / L)")), y = NULL,
       caption = "Spearman rho on the pooled set; cruise-level structure is not removed, so these are upper bounds on a global relationship.") +
  theme_pf()
savePlot(fig5, "fig5_carbon_vs_optics.png", 9.5, 8.5)

################################################################################
## FIG 6 - vertical structure per cruise
################################################################################

fig6 <- ggplot(dLong, aes(C, DEPTH, colour = size_class)) +
  geom_point(size = 1.4, alpha = 0.7) +
  scale_x_log10(labels = logLab) +
  scale_y_reverse() +
  scale_colour_manual(values = sizeCols, name = NULL) +
  facet_wrap(~ CRUISE, nrow = 3, scales = "free_y") +
  labs(title = "Vertical structure of size-class carbon",
       subtitle = "depth axis free per cruise; bottles from all stations of a cruise pooled",
       x = expression(paste("carbon (", mu, "g C / L, log)")), y = "depth (dbar)") +
  theme_pf()
savePlot(fig6, "fig6_profiles.png", 11, 7.5)

################################################################################
## FIG 7 - hydrographic context
################################################################################

p7a <- ggplot(d, aes(PSAL, TEMP, colour = log10(phyto_C))) +
  geom_point(size = 2.2, alpha = 0.9) +
  scale_colour_gradientn(colours = seqBlue, name = "log10 phyto_C") +
  labs(title = "a. T-S, coloured by phytoplankton carbon",
       x = "salinity (PSU)", y = expression(paste("temperature (", degree, "C)"))) +
  theme_pf()

p7b <- ggplot(d, aes(TEMP, phyto_C, colour = CLASS)) +
  geom_point(size = 1.8, alpha = 0.8) +
  scale_y_log10(labels = logLab) +
  scale_colour_manual(values = c(BLOOM = "#2a78d6", DCM = "#eb6834"), name = "profile class") +
  labs(title = "b. phyto_C vs temperature",
       x = expression(paste("temperature (", degree, "C)")),
       y = expression(paste("phyto_C (", mu, "g C / L)"))) +
  theme_pf()

p7c <- ggplot(d, aes(fct_reorder(biome, phyto_C, .fun = median), phyto_C)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, fill = "#cde2fb",
               colour = "#256abf", linewidth = 0.35) +
  geom_point(position = position_jitter(width = 0.14), size = 1.1, alpha = 0.6,
             colour = "#256abf") +
  scale_y_log10(labels = logLab) +
  labs(title = "c. phyto_C by biome", x = NULL,
       y = expression(paste("phyto_C (", mu, "g C / L)"))) +
  theme_pf()

fig7 <- (p7a | p7b) / p7c + plot_layout(heights = c(1.25, 1)) +
  plot_annotation(title = "Hydrographic and biogeographic context",
                  caption = "TEMP/PSAL are bottle-level values from the HPLC pigment master file, not from CTD_data/.",
                  theme = theme_pf())
savePlot(fig7, "fig7_hydrography.png", 10, 8)

################################################################################
## FIG 8 - rank-correlation structure of the whole table
################################################################################

vars <- c("pico_C", "nano_C", "micro_C", "phyto_C", "POC",
          "CHL_470", "BBP_700", "CP", "TEMP", "PSAL", "DEPTH")
cm <- cor(as.matrix(d[, vars]), method = "spearman", use = "pairwise.complete.obs")

cmLong <- as.data.frame(as.table(cm)) %>%
  setNames(c("v1", "v2", "rho")) %>%
  mutate(v1 = factor(v1, levels = vars), v2 = factor(v2, levels = rev(vars)))

fig8 <- ggplot(cmLong, aes(v1, v2, fill = rho)) +
  geom_tile(colour = surface, linewidth = 1) +
  geom_text(aes(label = sprintf("%.2f", rho),
                colour = abs(rho) > 0.6), size = 2.7, show.legend = FALSE) +
  scale_fill_gradientn(colours = divBR, limits = c(-1, 1), name = "Spearman rho") +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = inkHi)) +
  coord_equal() +
  labs(title = "Rank-correlation structure",
       subtitle = "Spearman, pairwise complete (POC present on 161 of 210 bottles)",
       x = NULL, y = NULL) +
  theme_pf() +
  theme(panel.grid.major = element_blank(),
        axis.text.x = element_text(angle = 40, hjust = 1))
savePlot(fig8, "fig8_correlations.png", 7.5, 7)

################################################################################
## text diagnostics
################################################################################

print("---- diagnostic summary ----")
print(paste("rows:", nrow(d), " cruises:", n_distinct(d$CRUISE),
            " stations:", n_distinct(paste(d$CRUISE, d$STATION))))
print(paste("NAs in the nine required columns:",
            sum(is.na(d[, c("pico_C", "nano_C", "micro_C", "TEMP", "PSAL",
                            "DEPTH", "CHL_470", "BBP_700", "CP")]))))
print(paste("phyto_C reproduces pico+nano+micro to",
            format(max(abs(d$phyto_C - (d$pico_C + d$nano_C + d$micro_C))), digits = 3)))
print(paste("bottles with POC:", nrow(dp),
            " phyto_C > POC on", nOver, sprintf("(%.1f%%)", 100 * nOver / nrow(dp)),
            " nano_C alone > POC on", sum(dp$nano_C > dp$POC)))
print(paste("median phyto_C/POC:", sprintf("%.3f", median(dp$ratio))))

print("median carbon per size class (ug C/L):")
print(dLong %>% group_by(size_class) %>%
        summarize(median = median(C), min = min(C), max = max(C)) %>% as.data.frame())

print("mean bottle composition (share of phyto_C):")
print(frac %>% group_by(size_class) %>% summarize(share = mean(f)) %>% as.data.frame())

print("bottles where one size class holds >90% of phyto_C:")
print(frac %>% filter(f > 0.9) %>% count(size_class) %>% as.data.frame())

print(paste("BOTTLE_AMBIGUOUS rows:", sum(d$BOTTLE_AMBIGUOUS)))
print(paste("figures written to", outDir))

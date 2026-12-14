# 08_figure_trait_latitude.R
# Figure 3: latitudinal profile of the 14 accessory traits.
#   A  four panels, one per nutrient class, one line per trait, latitude on y;
#      they share the single tag A and read as one unit
#   B  skew: how far the N, Fe-replete traits sit above the P traits at each
#      latitude, as a difference of class-mean z-scores
#   C  WOA23 annual nutricline depth Z_NO3 (3 umol/kg) and Z_PO4 (0.188 umol/kg),
#      zonal means over all ocean cells, cropped to the sampled latitudes
#   D  Z_NO3 minus Z_PO4
#   E  satellite iron stress, the fluorescence quantum yield Phi_F
#
#   Rscript --vanilla manuscript_code/08_figure_trait_latitude.R
#
# Reads out/bins_core.rds, data/WOA23_annual_{NO3,PO4}_nutricline_grid.csv and
# data/PhiF_latitudinal_mean.csv; writes out/trait_latitude_figure.{png,pdf},
# out/trait_latitude_peaks.csv, out/trait_latitude_skew.csv and
# out/nutricline_latitude.csv.
#
# Panels C, D and E are RAW: these are objectively analysed climatologies, so
# 1-degree cells are averaged within 1-degree latitude bands. No smoother.
#
# Each line in A is a Tweedie GAM of copies per genome on latitude, z-scored
# over the latitude grid within each trait. Tweedie because the response is
# non-negative and ~24% zero; a Gaussian fit runs below zero in 10 of 14 traits.
# The z-score costs the magnitude, so each trait's unscaled peak is tabulated.
#
# NO line is solid in A or B: a solid line among dashed ones reads as a mean or
# reference rather than as one trait among equals. Panel C is exempt -- two
# curves, told apart by colour, neither a summary of the other.

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(colorspace)
  library(mgcv) })

OUT  <- "manuscript_code/out"
NCD  <- "manuscript_code/data"
# ISME J: double-column width 183 mm; printable depth limit 247 mm
FIGW <- 7.2; FIGH <- 7.0
PT   <- 9
NGRID <- 250L

B <- readRDS(file.path(OUT, "bins_core.rds"))
am <- B$am; TR <- B$TR; TN <- B$TN; MPs <- B$MPs
stopifnot(identical(rownames(am), MPs$samp_name), length(TR) == 14L)

CLA  <- c(P = "#6A4C93", N = "#8AC926", Nd = "#D88BB3", Fe = "#FF595E")
CLAB <- c(P = "P", N = "N, Fe-replete", Nd = "N, Fe-deplete", Fe = "Fe")
LT   <- c("42", "22", "4212", "1343", "11")      # none solid, on purpose
LATBRK <- seq(-40, 40, 20)
CLS  <- c("P", "N", "Nd", "Fe")
# Figures drop the Mo parenthetical from the nitrate trait to save horizontal
# space; the CSVs keep the full name.
FIGLAB <- function(x) sub(" \\(incl\\. Mo cofactor\\)", "", as.character(x))


TAB <- sapply(TR, function(g) rowMeans(am[, g, drop = FALSE]))
TOT <- data.table(trait = colnames(TAB), m = colMeans(TAB))   # shade ranking

## ---- 1  one Tweedie GAM per trait, z-scored over the grid -------------------------
grid <- seq(min(MPs$lat), max(MPs$lat), length.out = NGRID)
FIT <- rbindlist(lapply(colnames(TAB), function(tr) {
  m <- gam(y ~ s(x, bs = "cs"), family = tw(),
           data = data.frame(x = MPs$lat, y = TAB[, tr]))
  f <- as.numeric(predict(m, data.frame(x = grid), type = "response"))
  data.table(trait = tr, class = TN[[tr]], lat = grid, raw = f,
             z = (f - mean(f)) / sd(f))
}))
stopifnot(nrow(FIT) == length(TR) * NGRID, all(is.finite(FIT$z)),
          FIT[, all(abs(mean(z)) < 1e-9 & abs(sd(z) - 1) < 1e-9), by = trait][, all(V1)])

PK <- FIT[, .SD[which.max(raw)], by = .(trait, class)][
  , .(class, trait, peak_cpg = round(raw, 4), peak_lat = round(lat, 1))]
setorder(PK, class, -peak_cpg)
fwrite(PK, file.path(OUT, "trait_latitude_peaks.csv"))

## ---- 2  class panels ---------------------------------------------------------------
shades <- function(C, k) {
  p <- colorRampPalette(c(lighten(C, .55), darken(C, .40)))(5)
  p[if (k >= 5L) 1:5 else round(seq(2, 5, length.out = k))]
}
wrp <- function(x, n = 19)
  vapply(as.character(x), function(s) paste(strwrap(s, width = n), collapse = "\n"),
         character(1), USE.NAMES = FALSE)
ZLIM <- range(FIT$z)

panel <- function(cl, showy, wrap) {
  tr <- TOT[trait %chin% names(TR)[TN[names(TR)] == cl]][order(-m), trait]
  D  <- FIT[trait %chin% tr][, trait := factor(trait, tr)]
  cols <- setNames(rev(shades(CLA[[cl]], length(tr))), tr)
  lab  <- if (wrap) wrp(FIGLAB(tr)) else FIGLAB(tr)
  ggplot(D, aes(z, lat, colour = trait, group = trait)) +
    geom_hline(yintercept = 0, colour = "grey90", linewidth = .25) +
    geom_vline(xintercept = 0, colour = "grey85", linewidth = .25) +
    # orientation = "y" is required: without it geom_line sorts the points by
    # the x aesthetic (the z-score) instead of following latitude, which turns
    # each curve into a zig-zag blob
    geom_line(aes(linetype = trait), linewidth = .6, orientation = "y") +
    scale_colour_manual(values = cols, labels = lab, name = NULL) +
    scale_linetype_manual(values = setNames(LT[seq_along(tr)], tr), labels = lab,
                          name = NULL) +
    scale_y_continuous(limits = range(MPs$lat), breaks = LATBRK,
                       labels = function(z) paste0(z, "\u00b0")) +
    scale_x_continuous(limits = ZLIM, breaks = seq(-2, 3, 1),
                       expand = expansion(mult = c(.03, .03))) +
    guides(colour = guide_legend(ncol = 1), linetype = guide_legend(ncol = 1)) +
    labs(title = CLAB[[cl]], x = "Trait Z-score",
         y = if (showy) "Latitude" else NULL) +
    theme_classic(base_size = PT) +
    theme(plot.title = element_text(size = PT, face = "bold", colour = CLA[[cl]],
                                    margin = margin(b = 3)),
          axis.title = element_text(size = PT, colour = "grey25"),
          axis.text = element_text(size = PT - 1, colour = "grey25"),
          axis.text.y = if (showy) element_text(size = PT - 1, colour = "grey25")
                        else element_blank(),
          axis.ticks.y = if (showy) element_line() else element_blank(),
          axis.line.y  = if (showy) element_line() else element_blank(),
          legend.position = "bottom", legend.text = element_text(size = PT - 2),
          legend.key.width = unit(.75, "cm"), legend.key.height = unit(.3, "cm"),
          legend.margin = margin(t = 0), legend.box.spacing = unit(.08, "cm"),
          plot.margin = margin(2, 4, 1, 2))
}
PS <- Map(panel, CLS, c(TRUE, FALSE, FALSE, FALSE), CLS %chin% c("Nd", "Fe"))

## ---- 3  skew: P minus N, Fe-replete --------------------------------------------------
# Class means of the per-trait z-scores, so the contrast asks which class sits
# further above its own latitudinal average -- not which is more abundant.
SK <- dcast(FIT[class %chin% c("P", "N"), .(z = mean(z)), by = .(class, lat)],
            lat ~ class, value.var = "z")
SK[, d := N - P]
stopifnot(nrow(SK) == NGRID, !anyNA(SK$d))
fwrite(SK[, .(lat = round(lat, 2), z_P = round(P, 4), z_N = round(N, 4),
              skew = round(d, 4))], file.path(OUT, "trait_latitude_skew.csv"))
cat(sprintf("skew (N, Fe-replete - P): N-leaning over %.0f%% of the latitude range; max %+.2f SD at %.1f, min %+.2f SD at %.1f\n",
            100 * mean(SK$d > 0), max(SK$d), SK$lat[which.max(SK$d)],
            min(SK$d), SK$lat[which.min(SK$d)]))

pskew <- ggplot(SK, aes(d, lat)) +
  geom_hline(yintercept = 0, colour = "grey90", linewidth = .25) +
  geom_ribbon(aes(xmin = pmin(d, 0), xmax = 0), orientation = "y",
              fill = CLA[["P"]], alpha = .55) +
  geom_ribbon(aes(xmin = 0, xmax = pmax(d, 0)), orientation = "y",
              fill = CLA[["N"]], alpha = .55) +
  geom_vline(xintercept = 0, colour = "grey35", linewidth = .3) +
  geom_path(colour = "grey20", linewidth = .5) +
  annotate("text", x = max(SK$d) * .95, y = min(MPs$lat) + 3,
           label = "N, Fe-replete", colour = darken(CLA[["N"]], .3),
           fontface = "bold", size = (PT - 2) / .pt, hjust = 1) +
  annotate("text", x = min(SK$d) * .95, y = min(MPs$lat) + 3, label = "P",
           colour = darken(CLA[["P"]], .2), fontface = "bold", size = PT / .pt,
           hjust = 0) +
  scale_y_continuous(limits = range(MPs$lat), breaks = LATBRK,
                     labels = function(z) paste0(z, "\u00b0")) +
  labs(title = "Mean trait skew", x = "N, Fe-replete \u2212 P  (SD)", y = "Latitude") +
  theme_classic(base_size = PT) +
  theme(plot.title = element_text(size = PT, face = "bold", colour = "grey25",
                                  margin = margin(b = 3)),
        axis.title = element_text(size = PT, colour = "grey25"),
        axis.text = element_text(size = PT - 1, colour = "grey25"),
        plot.margin = margin(2, 4, 1, 2))

## ---- 4  nutriclines, raw -------------------------------------------------------------
# WOA23 annual climatology on a 1-degree grid: depth at which NO3 first exceeds
# 3 umol/kg and PO4 first exceeds 0.188 umol/kg. Zero means the threshold is met
# at the surface. The mean is over EVERY ocean cell in the band, not only the
# cells the cruises visited, then cropped to the latitude span of the trait
# panels: ~260 cells a band instead of ~8, which is what makes these curves
# smooth enough to read. Cells missing either nutrient are dropped, so both
# nutrients are averaged over the identical cells in every band and panel G is
# literally the green line of F minus the purple line of F; the guard below
# confirms that this equals differencing within each cell first.
NO3 <- fread(file.path(NCD, "WOA23_annual_NO3_nutricline_grid.csv"))
PO4 <- fread(file.path(NCD, "WOA23_annual_PO4_nutricline_grid.csv"))
setnames(NO3, "Nutricline_m", "no3"); setnames(PO4, "Nutricline_m", "po4")
WOA <- merge(NO3, PO4, by = c("Latitude", "Longitude"))
setnames(WOA, c("Latitude", "Longitude"), c("clat", "clon"))
stopifnot(nrow(WOA) == nrow(NO3), !anyDuplicated(WOA[, .(clat, clon)]))

LATLIM <- range(MPs$lat)
NL <- WOA[!is.na(no3) & !is.na(po4),
          .(no3 = mean(no3), po4 = mean(po4),
            d_cellwise = mean(no3 - po4), n = .N), by = .(lat = clat)][order(lat)]
NL[, d := no3 - po4]            # difference of the two band means, as plotted
stopifnot(NL[, max(abs(d - d_cellwise))] < 1e-9)   # same as differencing per cell
NL[, d_cellwise := NULL]
NL <- NL[lat + .5 > LATLIM[1] & lat - .5 < LATLIM[2]]   # crop to the trait panels
stopifnot(nrow(NL) > 80, NL[, min(n)] > 50)
fwrite(NL[, .(lat, n_cells = n, no3_m = round(no3, 1), po4_m = round(po4, 1),
              no3_minus_po4_m = round(d, 1))],
       file.path(OUT, "nutricline_latitude.csv"))
cat(sprintf("nutricline: %d bands over %.1f to %.1f, %d-%d ocean cells each; NO3-PO4 %+.0f m at %.1f to %+.0f m at %.1f, negative in %.0f%% of bands\n",
            nrow(NL), min(NL$lat), max(NL$lat), min(NL$n), max(NL$n),
            min(NL$d), NL$lat[which.min(NL$d)], max(NL$d), NL$lat[which.max(NL$d)],
            100 * mean(NL$d < 0)))

NCOL <- c(no3 = unname(CLA[["N"]]), po4 = unname(CLA[["P"]]))
ND   <- melt(NL, id.vars = "lat", measure.vars = c("no3", "po4"),
             variable.name = "nut", value.name = "z")
LPOS <- NL[which.max(d)]                                 # widest separation
pdep <- ggplot(ND, aes(z, lat, colour = nut)) +
  geom_hline(yintercept = 0, colour = "grey90", linewidth = .25) +
  geom_line(linewidth = .5, orientation = "y") +
  # both labels sit inside the gap between the curves at their widest
  # separation, so neither runs off the right edge of the panel
  annotate("text", x = LPOS$no3 - 10, y = LPOS$lat, label = "Z[NO[3]]", parse = TRUE,
           colour = darken(NCOL[["no3"]], .35), fontface = "bold",
           size = PT / .pt, hjust = 1) +
  annotate("text", x = LPOS$po4 - 10, y = LPOS$lat, label = "Z[PO[4]]", parse = TRUE,
           colour = darken(NCOL[["po4"]], .15), fontface = "bold",
           size = PT / .pt, hjust = 1) +
  scale_colour_manual(values = NCOL, guide = "none") +
  scale_y_continuous(limits = range(MPs$lat), breaks = LATBRK,
                     labels = function(z) paste0(z, "\u00b0")) +
  scale_x_continuous(expand = expansion(mult = c(.08, .08))) +
  labs(title = "Nutricline depth", x = "Depth (m)", y = "Latitude") +
  theme_classic(base_size = PT) +
  theme(plot.title = element_text(size = PT, face = "bold", colour = "grey25",
                                  margin = margin(b = 3)),
        axis.title = element_text(size = PT, colour = "grey25"),
        axis.text = element_text(size = PT - 1, colour = "grey25"),
        plot.margin = margin(2, 4, 1, 2))

# Filled the same way as the skew panel and reading the same direction: in both,
# green to the right means N is the scarcer nutrient -- a deeper NO3 nutricline
# in D, N, Fe-replete traits above their own latitudinal average in B.
pnoff <- ggplot(NL, aes(d, lat)) +
  geom_hline(yintercept = 0, colour = "grey90", linewidth = .25) +
  geom_ribbon(aes(xmin = pmin(d, 0), xmax = 0), orientation = "y",
              fill = CLA[["P"]], alpha = .55) +
  geom_ribbon(aes(xmin = 0, xmax = pmax(d, 0)), orientation = "y",
              fill = CLA[["N"]], alpha = .55) +
  geom_vline(xintercept = 0, colour = "grey35", linewidth = .3) +
  geom_path(colour = "grey20", linewidth = .5) +
  scale_y_continuous(limits = range(MPs$lat), breaks = LATBRK,
                     labels = function(z) paste0(z, "\u00b0")) +
  labs(title = "Nutricline offset",
       x = expression(Z[NO[3]] - Z[PO[4]] ~ "(m)"), y = "Latitude") +
  theme_classic(base_size = PT) +
  theme(plot.title = element_text(size = PT, face = "bold", colour = "grey25",
                                  margin = margin(b = 3)),
        axis.title = element_text(size = PT, colour = "grey25"),
        axis.text = element_text(size = PT - 1, colour = "grey25"),
        plot.margin = margin(2, 4, 1, 2))

## ---- 4b  satellite iron stress ---------------------------------------------------
# Phi_F, the quantum yield of chlorophyll fluorescence, is a satellite proxy for
# iron stress (high Phi_F = stressed); PHITHR is the threshold the source
# product uses. Supplied already averaged into 1-degree latitude bands, the same
# grid as the nutriclines, so it needs only the same crop.
PHITHR <- 0.015
PHI <- fread(file.path(NCD, "PhiF_latitudinal_mean.csv"))
setnames(PHI, c("Latitude", "PhiF_mean"), c("lat", "phi"))
PHI <- PHI[!is.na(phi) & lat + .5 > LATLIM[1] & lat - .5 < LATLIM[2]][order(lat)]
stopifnot(nrow(PHI) == nrow(NL), identical(PHI$lat, NL$lat))
cat(sprintf("iron stress: %d bands, Phi_F %.4f-%.4f, above %.3f in %d (%.0f%%)\n",
            nrow(PHI), min(PHI$phi), max(PHI$phi), PHITHR, sum(PHI$phi > PHITHR),
            100 * mean(PHI$phi > PHITHR)))

pphi <- ggplot(PHI, aes(phi, lat)) +
  geom_hline(yintercept = 0, colour = "grey90", linewidth = .25) +
  geom_ribbon(aes(xmin = pmin(phi, PHITHR), xmax = PHITHR), orientation = "y",
              fill = "grey70", alpha = .55) +
  geom_ribbon(aes(xmin = PHITHR, xmax = pmax(phi, PHITHR)), orientation = "y",
              fill = CLA[["Fe"]], alpha = .55) +
  geom_vline(xintercept = PHITHR, colour = "grey35", linewidth = .3) +
  geom_path(colour = "grey20", linewidth = .5) +
  scale_y_continuous(limits = range(MPs$lat), breaks = LATBRK,
                     labels = function(z) paste0(z, "\u00b0")) +
  scale_x_continuous(breaks = seq(.010, .020, .005)) +
  labs(title = "Iron stress", x = expression(Phi[F]), y = "Latitude") +
  theme_classic(base_size = PT) +
  theme(plot.title = element_text(size = PT, face = "bold", colour = "grey25",
                                  margin = margin(b = 3)),
        axis.title = element_text(size = PT, colour = "grey25"),
        axis.text = element_text(size = PT - 1, colour = "grey25"),
        plot.margin = margin(2, 4, 1, 2))

# B-E share one latitude axis, drawn on B only, as the four A panels share theirs
dropy <- theme(axis.title.y = element_blank(), axis.text.y = element_blank(),
               axis.ticks.y = element_blank(), axis.line.y = element_blank())
pdep  <- pdep  + dropy
pnoff <- pnoff + dropy
pphi  <- pphi  + dropy

# B and D now carry the same sign convention, so they correlate positively
cat(sprintf("skew vs nutricline offset: r = %.2f over %d bands\n",
            cor(approx(SK$lat, SK$d, xout = NL$lat, rule = 2)$y, NL$d), nrow(NL)))

## ---- 5  assembly ----------------------------------------------------------------------
# 12 columns so the top row divides into 4 and the bottom row into 3
AR <- c(area(1, 1, 1, 3), area(1, 4, 1, 6), area(1, 7, 1, 9), area(1, 10, 1, 12),
        area(2, 1, 2, 12),                     # collected legend
        # both rows divide into four, so the columns line up top to bottom
        area(3, 1, 3, 3), area(3, 4, 3, 6), area(3, 7, 3, 9), area(3, 10, 3, 12))
# A is the four class panels together, so only the leftmost carries the tag
fig <- wrap_plots(c(Map(function(p, tg) p + labs(tag = tg), PS,
                        c("A", "", "", "")),
                    list(guide_area(), pskew + labs(tag = "B"),
                         pdep + labs(tag = "C"), pnoff + labs(tag = "D"),
                         pphi + labs(tag = "E"))),
                  design = AR, heights = c(1, .45, 1),
                  guides = "collect") &
  theme(plot.tag = element_text(face = "bold", size = PT + 2),
        legend.position = "bottom", legend.box = "horizontal")

ggsave(file.path(OUT, "trait_latitude_figure.png"), fig, width = FIGW, height = FIGH,
       dpi = 400, bg = "white")
ggsave(file.path(OUT, "trait_latitude_figure.pdf"), fig, width = FIGW, height = FIGH,
       bg = "white", device = cairo_pdf)
cat("\n-- unscaled peak of each smooth --\n"); print(PK, row.names = FALSE)
cat(sprintf("\nwritten: %s\n", file.path(OUT, "trait_latitude_figure.png")))

# 05_figure_breadth_core.R
# Figure 4: where each trait lives, and how it tracks the acquisition gradient.
#   A  standardised Levins' breadth of all 18 traits on ISEA res-5 hexagons
#      (* = core)
#   B  core-trait copies per genome across the five bins
#
#   Rscript --vanilla manuscript_code/05_figure_breadth_core.R
#
# Reads out/bins_core.rds; writes out/breadth_core_composite.{png,pdf},
# out/breadth_core_accessory_abundance.csv, out/trait_breadth_ranked.csv,
# out/bin_geographic_breadth.csv, out/trait_copies_by_bin.csv and
# out/sample_trait_copies.csv (the sample x trait matrix with metadata).

DATA <- "/Users/rmaher2/Library/CloudStorage/OneDrive-UCIrvine/Projects/Bio-GO-SHIP/nutrient_analysis"
OUT  <- "manuscript_code/out"

# ISME J: double-column width 183 mm; printable depth limit 247 mm
FIGW <- 7.2; FIGH <- 3.6
.libPaths(c(file.path(DATA, "Rlib"), .libPaths()))          # dggridR
suppressMessages({ library(data.table); library(ggplot2); library(patchwork)
                   library(colorspace); library(dggridR) })

NBOOT <- 2000L; SEED_BOOT <- 7L                             # breadth bootstrap
SEED_BINS <- 13L                                            # bin-mean bootstrap
BLK_LAT <- 15; BLK_LON <- 30                                 # spatial bootstrap block, degrees
HEX_RES <- 5

B <- readRDS(file.path(OUT, "bins_core.rds"))
TR <- B$TR; TN <- B$TN; am <- B$am; MPs <- B$MPs; SH <- B$SH
stopifnot(nrow(am) == nrow(MPs), identical(rownames(am), MPs$samp_name))

## ---- 1  core reference traits ---------------------------------------------------
# All four are >= 95% prevalent, which is why the clustering excludes them.
CORE <- list(
  "Ammonium transport"                = "amt1",
  "Urea transport and hydrolysis"       = c("ureA","ureB","ureC","ureD","ureE","ureF","ureG",
                                          "urtA","urtB","urtC","urtD","urtE"),
  "Phosphate transport"               = c("pstS","pstC","pstA","pstB"),
  "Ferric iron transport"             = c("futA","futB","futC"))
# Figures drop the Mo parenthetical from the nitrate trait to save horizontal
# space; the CSVs keep the full name.
FIGLAB <- function(x) sub(" \\(incl\\. Mo cofactor\\)", "", as.character(x))
CORE_NUT <- c("Ammonium transport" = "N", "Urea transport and hydrolysis" = "N",
              "Phosphate transport" = "P", "Ferric iron transport" = "Fe")
stopifnot(all(unlist(CORE) %in% colnames(am)), all(unlist(TR) %in% colnames(am)),
          length(intersect(unlist(CORE), unlist(TR))) == 0L)

## ---- 2  copies per genome per trait ----------------------------------------------
# Mean over member genes, so a 12-gene operon and a 1-gene trait both read ~1.0
# at single copy and core and accessory traits sit on one axis.
ALLT <- c(CORE, TR)
TAB  <- sapply(ALLT, function(g) rowMeans(am[, g, drop = FALSE]))
AB <- data.table(
  trait    = names(ALLT),
  set      = ifelse(names(ALLT) %in% names(CORE), "core", "accessory"),
  nutrient = c(CORE_NUT[names(CORE)], TN[names(TR)]),
  n_genes  = lengths(ALLT),
  prev_pct = round(apply(TAB, 2, function(x) 100 * mean(x > 0)), 2),
  mean_cpg = round(colMeans(TAB), 4),
  q10 = round(apply(TAB, 2, quantile, .10), 4),
  q50 = round(apply(TAB, 2, median), 4),
  q90 = round(apply(TAB, 2, quantile, .90), 4))
AB[, iscore := set == "core"]
fwrite(AB[, !"iscore"], file.path(OUT, "breadth_core_accessory_abundance.csv"))

# Sample x trait matrix with its metadata: the per-sample source table behind
# every trait figure. Columns after the metadata are the 18 traits in copies per
# genome, named exactly as in trait_definitions.csv so the two join on `trait`.
# Join theta stress class on samp_name from out/theta_classifications.csv.
STT <- cbind(MPs[, .(samp_name, cruise = short_name, eventDate, lon, lat, depth,
                     norm_factor, bin, pc1 = round(B$pc1, 4))],
             as.data.table(round(TAB, 6)))
stopifnot(nrow(STT) == nrow(MPs), !anyDuplicated(STT$samp_name),
          identical(STT$samp_name, rownames(TAB)),
          ncol(STT) == 9L + length(ALLT))
fwrite(STT, file.path(OUT, "sample_trait_copies.csv"))

## ---- 3  geographic breadth of the core and accessory traits -----------------------
# Copies per genome, averaged within hexagon x cruise x year visits before the
# hexagon mean, so repeatedly occupied sites count once per occupation. Levins'
# B normalises each trait over hexagons, so core and accessory traits are
# directly comparable despite the ~10x difference in absolute abundance.
dd <- data.table(MPs[, .(lon, lat, cruise = short_name, yr = substr(eventDate, 1, 4),
                         bin = as.character(bin))],
                 as.data.table(TAB))
TRN <- names(ALLT); stopifnot(all(TRN %in% names(dd)), !anyNA(dd$cruise))

dg <- dgconstruct(projection = "ISEA", topology = "HEXAGON", res = HEX_RES)
dd[, hex := dgGEO_to_SEQNUM(dg, lon, lat)$seqnum]
dd[, visit := paste(hex, cruise, yr)]
vmean <- as.matrix(dd[, lapply(.SD, mean), by = visit, .SDcols = TRN][, -1])
vhex  <- dd[, .(hex = hex[1]), by = visit]$hex
cmv   <- rowsum(vmean, vhex) / as.numeric(table(vhex))
cmv   <- cmv[order(as.numeric(rownames(cmv))), , drop = FALSE]
nhex  <- nrow(cmv)
cat(sprintf("breadth grid: %d hexagons from %d visits of %d samples\n", nhex, length(vhex), nrow(dd)))

# Standardised Levins' B: 0 = all of a trait's abundance in one hexagon,
# 1 = spread evenly over all of them.
BAfun <- function(M) apply(M, 2, function(x) { p <- x / sum(x); ((1 / sum(p^2)) - 1) / (nrow(M) - 1) })
Bfun  <- function(M) apply(M, 2, function(x) { p <- x / sum(x); 1 / sum(p^2) })
BA_obs <- BAfun(cmv); B_obs <- Bfun(cmv)

# Hexagons are resampled inside blocks, so the interval respects the fact that
# neighbouring hexagons on one transect are not independent.
hxy <- dd[, .(lat = mean(lat), lon = mean(lon)), by = hex]; setkey(hxy, hex)
blk <- hxy[J(as.numeric(rownames(cmv))),
           paste(floor(lat / BLK_LAT), floor(((lon + 180) %% 360) / BLK_LON))]
hex_by_blk <- split(seq_len(nhex), blk); bl <- names(hex_by_blk)
set.seed(SEED_BOOT)
boot <- replicate(NBOOT, {
  idx <- unlist(lapply(sample(bl, length(bl), TRUE),
                       function(b) { h <- hex_by_blk[[b]]; sample(h, length(h), TRUE) }))
  BAfun(cmv[idx, , drop = FALSE]) })
qi <- t(apply(boot, 1, quantile, c(.025, .975)))

BR <- data.table(trait = TRN,
                 set = ifelse(TRN %in% names(CORE), "core", "accessory"),
                 nutrient = unname(c(CORE_NUT, TN)[TRN]),
                 B = round(as.numeric(B_obs[TRN])), BA = as.numeric(BA_obs[TRN]),
                 lo = qi[TRN, 1], hi = qi[TRN, 2],
                 max_hex_share_pct = round(sapply(TRN, function(t) 100 * max(cmv[, t] / sum(cmv[, t]))), 2))
stopifnot(!anyNA(BR$nutrient), nrow(BR) == length(TR) + length(CORE))
setorder(BR, -BA)
fwrite(BR[, .(trait, set, nutrient, B_effective_hexagons = B, BA_standardised = round(BA, 4),
              BA_lo95 = round(lo, 4), BA_hi95 = round(hi, 4), max_hex_share_pct)],
       file.path(OUT, "trait_breadth_ranked.csv"))

# Bin breadth uses each bin's share of samples within a hexagon-cruise-year
# visit, then averages visits within hexagons so repeat visits do not dominate.
BINS <- levels(MPs$bin)
visit_info <- dd[, .(hex = hex[1], n_samples = .N), by = visit]
bin_counts <- dd[, .(n = .N), by = .(visit, bin)]
bin_visits <- merge(CJ(visit = visit_info$visit, bin = BINS, unique = TRUE),
                    visit_info, by = "visit", all.x = TRUE)
bin_visits <- merge(bin_visits, bin_counts, by = c("visit", "bin"),
                    all.x = TRUE)
bin_visits[is.na(n), n := 0L]
bin_visits[, share := n / n_samples]
bin_hex <- bin_visits[, .(share = mean(share)), by = .(hex, bin)]
bin_hex_wide <- dcast(bin_hex, hex ~ bin, value.var = "share", fill = 0)
bin_hex_wide <- bin_hex_wide[match(as.numeric(rownames(cmv)), hex)]
bin_mat <- as.matrix(bin_hex_wide[, ..BINS])
stopifnot(identical(as.character(bin_hex_wide$hex), rownames(cmv)),
          all(colSums(bin_mat) > 0), nrow(bin_mat) > 1L)
bin_BA <- BAfun(bin_mat)
bin_B <- Bfun(bin_mat)
bin_boot <- replicate(NBOOT, {
  idx <- unlist(lapply(sample(bl, length(bl), TRUE),
                       function(b) { h <- hex_by_blk[[b]]; sample(h, length(h), TRUE) }))
  BAfun(bin_mat[idx, , drop = FALSE])
})
bin_qi <- t(apply(bin_boot, 1, quantile, c(.025, .975)))
BIN_BREADTH <- data.table(
  bin = BINS,
  samples = as.integer(table(factor(MPs$bin, levels = BINS))),
  occupied_hexagons = colSums(bin_mat > 0),
  B_effective_hexagons = round(as.numeric(bin_B[BINS])),
  BA_standardised = as.numeric(bin_BA[BINS]),
  BA_lo95 = bin_qi[BINS, 1],
  BA_hi95 = bin_qi[BINS, 2],
  max_hex_share_pct = round(sapply(BINS, function(b) 100 * max(bin_mat[, b] / sum(bin_mat[, b]))), 2)
)
fwrite(BIN_BREADTH[, `:=`(BA_standardised = round(BA_standardised, 4),
                         BA_lo95 = round(BA_lo95, 4), BA_hi95 = round(BA_hi95, 4))],
       file.path(OUT, "bin_geographic_breadth.csv"))

## ---- 4  shared figure vocabulary -------------------------------------------------
CLA  <- c(P = "#6A4C93", N = "#8AC926", Nd = "#D88BB3", Fe = "#FF595E")
CLAB <- c(P = "P", N = "N, Fe-replete", Nd = "N, Fe-deplete", Fe = "Fe")
stopifnot(setequal(names(CLA), unique(c(TN, CORE_NUT))))
BINLAB <- sub("^Bin_", "", levels(MPs$bin))
SHP <- c(21, 22, 24, 23, 25)                 # per-trait point shapes, within a panel
LT  <- c("solid", "22", "42", "1343", "4222")
PT  <- 8                                     # every text element, in points
DODGE  <- 0.13                               # per-trait horizontal offset, bin widths
YLIN   <- c(0.68, 1.53)                      # panel B, linear
YACC   <- NULL                               # panel C, linear; set from the data

wrp <- function(x, n = 17)                   # keep a legend narrower than its panel
  vapply(as.character(x), function(s) paste(strwrap(s, width = n), collapse = "\n"),
         character(1), USE.NAMES = FALSE)

th0 <- theme_classic(base_size = PT) +
  theme(axis.title = element_text(size = PT, colour = "grey25"),
        axis.text = element_text(size = PT, colour = "grey25"),
        legend.text = element_text(size = PT - 1), legend.title = element_blank(),
        legend.key.width = unit(.7, "cm"), legend.key.height = unit(.3, "cm"),
        legend.margin = margin(t = 0), legend.box.spacing = unit(.08, "cm"),
        plot.title = element_text(size = PT + 1, face = "bold", margin = margin(b = 2)),
        plot.margin = margin(2, 3, 1, 2))

## ---- 5  panel A, geographic breadth ----------------------------------------------
BR[, disp := ifelse(set == "core", paste0(FIGLAB(trait), "*"), FIGLAB(trait))]
BR[, lab := factor(disp, levels = rev(BR$disp))]
pa <- ggplot(BR, aes(BA, lab, colour = nutrient)) +
  geom_vline(xintercept = 1, colour = "grey88", linewidth = .25) +
  geom_segment(aes(x = lo, xend = hi, yend = lab), linewidth = .5, alpha = .55) +
  geom_point(size = 1.6) +
  geom_text(aes(label = B), x = 1.04, hjust = 0, size = PT / .pt,
            colour = "grey45", show.legend = FALSE) +
  scale_colour_manual(values = CLA, labels = CLAB, breaks = names(CLA), name = NULL) +
  guides(colour = guide_legend(override.aes = list(shape = 16, linetype = 0), nrow = 1)) +
  scale_x_continuous(limits = c(0, 1.15), expand = expansion(mult = c(.01, .01)),
                     breaks = seq(0, 1, .2)) +
  labs(title = "Geographic breadth", y = NULL,
       x = expression("Standardized Levins' Breadth  " * B[A])) +
  th0 + theme(legend.position = "bottom",
              panel.grid.major.x = element_line(colour = "grey94", linewidth = .25))

## ---- 6  bin means with bootstrap intervals ----------------------------------------
L <- melt(data.table(bin = MPs$bin, as.data.table(TAB)), id.vars = "bin",
          variable.name = "trait", value.name = "cpg", variable.factor = FALSE)
set.seed(SEED_BINS)
S <- L[, { x <- cpg; n <- length(x)
           bs <- replicate(NBOOT, mean(x[sample.int(n, n, replace = TRUE)]))
           .(n = n, n_detected = sum(x > 0), mean = mean(x),
             lo = unname(quantile(bs, .025)), hi = unname(quantile(bs, .975))) },
       by = .(trait, bin)]
S[, class := ifelse(trait %chin% names(CORE), "Core", CLAB[c(TN, CORE_NUT)[trait]])]
# A bin mean of exactly zero -- the trait absent from every sample of that bin --
# cannot sit on a log axis. Those points are squished onto the floor and drawn
# open; non-zero means below the floor are squished too but stay filled.
S[, zero := mean == 0]
S[, `:=`(y = mean, ylo = lo, yhi = hi)]
# Panel B is linear: core moves over a 1.7-fold band well above 1.
fwrite(S[, .(class, trait, bin, n, n_detected, mean = round(mean, 6),
             ci_lo = round(lo, 6), ci_hi = round(hi, 6))][order(class, trait, bin)],
       file.path(OUT, "trait_copies_by_bin.csv"))
TOT <- L[, .(m = mean(cpg)), by = trait]     # within-panel shade/shape ranking

shades <- function(C, k) {                   # light -> dark, k steps
  p <- colorRampPalette(c(lighten(C, .55), darken(C, .40)))(5)
  p[if (k >= 5L) 1:5 else round(seq(2, 5, length.out = k))]
}

# Within a panel the darkest line is the most abundant trait, matching the
# dark-is-more reading of the trait-map supplement; one hue cannot separate five
# lines, so linetype and point shape carry trait identity.
linepanel <- function(traits, cols, ttl, col_ttl, shortlab = NULL,
                      ylim, ybreaks, ylab = NULL, wrap = FALSE, showy = TRUE) {
  tr <- TOT[trait %chin% traits][order(-m), trait]
  D  <- S[trait %chin% tr]
  D[, trait := factor(trait, tr)]
  D[, x := as.integer(bin) + (as.integer(trait) - (length(tr) + 1) / 2) * DODGE]
  cols <- cols[tr]
  lab  <- if (is.null(shortlab)) FIGLAB(tr) else unname(shortlab[tr])
  if (wrap) lab <- wrp(lab)
  ggplot(D, aes(x, y, colour = trait, group = trait)) +
    geom_hline(yintercept = 1, colour = "grey88", linewidth = .25) +
    geom_ribbon(aes(ymin = ylo, ymax = yhi, fill = trait), alpha = .12,
                colour = NA, show.legend = FALSE) +
    geom_line(aes(linetype = trait), linewidth = .45) +
    geom_point(data = D[!(zero)], aes(shape = trait, fill = trait), size = 1.25,
               stroke = .35) +
    geom_point(data = D[(zero)], aes(shape = trait), fill = "white", size = 1.25,
               stroke = .45, show.legend = FALSE) +
    scale_colour_manual(values = cols, labels = lab, name = NULL) +
    scale_fill_manual(values = cols, labels = lab, name = NULL) +
    scale_linetype_manual(values = setNames(LT[seq_along(tr)], tr), labels = lab,
                          name = NULL) +
    scale_shape_manual(values = setNames(SHP[seq_along(tr)], tr), labels = lab,
                       name = NULL) +
    scale_x_continuous(breaks = seq_along(BINLAB), labels = BINLAB,
                       limits = c(.5, length(BINLAB) + .5)) +
    scale_y_continuous(limits = ylim, breaks = ybreaks) +
    guides(colour = guide_legend(ncol = 1), fill = guide_legend(ncol = 1),
           linetype = guide_legend(ncol = 1), shape = guide_legend(ncol = 1)) +
    labs(title = ttl, x = NULL, y = ylab) +
    th0 + theme(legend.position = "bottom",
                axis.text.x = element_text(size = PT - 1, angle = 45, hjust = 1),
                axis.text.y = if (showy) element_text(size = PT, colour = "grey25")
                              else element_blank(),
                axis.ticks.y = if (showy) element_line() else element_blank(),
                axis.line.y  = if (showy) element_line() else element_blank(),
                plot.title = element_text(size = PT + 1, face = "bold",
                                          colour = col_ttl, margin = margin(b = 2)))
}

## ---- 7  panel B, core traits ------------------------------------------------------
# Colour family = nutrient class, threading back to panel A; where a class holds
# two core traits, lightness separates them.
COREB <- names(CORE)
SHADE <- c("Ammonium transport" = .30, "Urea transport and hydrolysis" = -.28,
           "Phosphate transport" = -.32, "Ferric iron transport" = 0)
CCOL <- sapply(COREB, function(tr) {
  nu <- CORE_NUT[[tr]]; k <- if (sum(CORE_NUT[COREB] == nu) > 1) SHADE[[tr]] else 0
  if (k > 0) lighten(CLA[[nu]], k) else if (k < 0) darken(CLA[[nu]], -k) else CLA[[nu]] })
SHORT <- c("Ammonium transport" = "Ammonium", "Urea transport and hydrolysis" = "Urea",
           "Phosphate transport" = "Phosphate", "Ferric iron transport" = "Ferric iron")
stopifnot(!anyNA(CCOL), !anyNA(SHORT[COREB]))
pb <- linepanel(COREB, CCOL, "Core", "grey25", SHORT, ylim = YLIN,
                ybreaks = seq(.8, 1.4, .2), ylab = "Copies per genome") +
  guides(colour = guide_legend(nrow = 2), fill = guide_legend(nrow = 2),
         linetype = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

## ---- 8  assembly ---------------------------------------------------------------------
# The accessory class panels that used to sit here are now panel D of Figure 1,
# directly under the trait dendrogram and the composition matrix they belong
# with. This figure is the two reference panels only.
fig <- (pa + labs(tag = "A")) + (pb + labs(tag = "B")) +
  plot_layout(widths = c(1.12, 1)) &
  theme(plot.tag = element_text(face = "bold", size = PT + 2))
ggsave(file.path(OUT, "breadth_core_composite.png"), fig, width = FIGW, height = FIGH,
       dpi = 400, bg = "white")
ggsave(file.path(OUT, "breadth_core_composite.pdf"), fig, width = FIGW, height = FIGH,
       bg = "white", device = cairo_pdf)

## ---- 9  guards -----------------------------------------------------------------------
FEV <- dcast(S[trait %chin% COREB], trait ~ bin, value.var = "mean")
stopifnot(nrow(AB) == length(TR) + length(CORE),
          "core must out-abundance every accessory trait" =
            min(AB[iscore == TRUE, mean_cpg]) > max(AB[iscore == FALSE, mean_cpg]),
          "core prevalence must clear the 95% threshold" = min(AB[iscore == TRUE, prev_pct]) >= 95,
          "no core trait may be absent from a whole bin" = !any(S[trait %chin% COREB, zero]),
          "panel B's linear limits must not clip a core interval" =
            S[trait %chin% COREB, min(lo) >= YLIN[1] && max(hi) <= YLIN[2]])

cat("\n-- breadth --\n")
print(BR[, .(trait, set, nutrient, B, BA = round(BA, 3), lo = round(lo, 3), hi = round(hi, 3))], row.names = FALSE)
cat("\n-- geographic breadth by bin --\n")
print(BIN_BREADTH[, .(bin, samples, occupied_hexagons, B_effective_hexagons,
                      BA = round(BA_standardised, 3), lo = round(BA_lo95, 3), hi = round(BA_hi95, 3))],
      row.names = FALSE)
cat("\n-- core by bin --\n")
print(FEV[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)], row.names = FALSE)
cat("\n-- bin means of exactly zero, drawn as open symbols --\n")
print(S[(zero), .(trait, bin, n, n_detected)], row.names = FALSE)
cat(sprintf("\nwritten: %s\n", file.path(OUT, "breadth_core_composite.png")))

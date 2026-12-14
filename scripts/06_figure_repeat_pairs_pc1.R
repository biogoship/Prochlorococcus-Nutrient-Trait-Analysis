# 06_figure_repeat_pairs_pc1.R
# Figure 5: two repeat occupations on the utilization axis.
#   A  I09N 2016 vs 2025, PC1 against latitude
#   B  AMT28-2018 vs A16N-2023, PC1 against latitude
#   C  I09N accessory-trait change by region (Brock et al. 2023)
#   D  Atlantic accessory-trait change by Longhurst province
#
#   Rscript --vanilla manuscript_code/06_figure_repeat_pairs_pc1.R
#
# Reads out/bins_core.rds, out/theta_classifications.csv,
# out/theta_gene_loadings.csv and the Longhurst v4 shapefile; writes
# out/repeat_pairs_pc1_figure.{png,pdf}, out/repeat_pairs_pc1_cells.csv,
# out/repeat_pairs_stress_cells.csv and out/repeat_pairs_trait_change.csv.
#
# The stress cells are computed here but NOT plotted here: Figure S5 reads
# out/repeat_pairs_stress_cells.csv, so this script must run before it.

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(sf) })

DATA <- "/Users/rmaher2/Library/CloudStorage/OneDrive-UCIrvine/Projects/Bio-GO-SHIP/nutrient_analysis"
OUT  <- "manuscript_code/out"

# ISME J: double-column width 183 mm; printable depth limit 247 mm
FIGW <- 7.2; FIGH <- 9.0
NBOOT <- 4000L; CELL <- 1                      # matched latitude cell width, degrees

B <- readRDS(file.path(OUT, "bins_core.rds"))
MPs <- B$MPs; TN <- B$TN; ord <- B$ord
TH <- fread(file.path(OUT, "theta_classifications.csv"))
LD <- fread(file.path(OUT, "theta_gene_loadings.csv"))

# house nutrient-stress palette, as in Figure S5
STRESS <- c(P = "#4A98D4", `P/N` = "#006B34", N = "#F6B21A", `N/Fe` = "#F46A1F",
            Fe = "#E63B96", `Fe/P` = "#35308F", unassigned = "grey70")
stopifnot(nrow(LD) > 0L)                       # 02 must have run
CLA <- c(P = "#6A4C93", N = "#8AC926", Nd = "#D88BB3", Fe = "#FF595E")
gcol <- B$VIR

# the 14 accessory traits, per-gene mean copies per genome
TT <- data.table(tkey = ord, cls = unname(TN[ord]))
TT[, disp := tkey]
# Figures drop the Mo parenthetical from the nitrate trait to save horizontal
# space; the CSVs keep the full name.
FIGLAB <- function(x) sub(" \\(incl\\. Mo cofactor\\)", "", as.character(x))

TT[, col := unname(CLA[cls])]
V <- B$TA[, TT$tkey, drop = FALSE]; colnames(V) <- TT$disp
stopifnot(nrow(TT) == 14L, identical(rownames(V), MPs$samp_name))

## ---- 1  the two occupation pairs ------------------------------------------------
CRUISE <- data.table(
  short_name = c("I09N-2016", "I09N-2025", "AMT28-2018", "A16N-2023"),
  pair = rep(c("I09N", "ATL"), each = 2), when = rep(c("earlier", "later"), 2))
M <- merge(MPs[, .(samp_name, short_name, lat, lon, bin)], CRUISE, by = "short_name")
stopifnot(uniqueN(M$short_name) == 4L)
M[, pc1 := B$pc1[match(samp_name, MPs$samp_name)]]
M[, `:=`(theta_deg = TH$theta_deg[match(samp_name, TH$samp_name)],
         sclass    = TH$class[match(samp_name, TH$samp_name)])]
stopifnot(!anyNA(M$theta_deg), !anyNA(M$sclass), all(M$sclass %in% names(STRESS)))

# each pair is restricted to the latitude range both occupations covered
RG <- M[, .(lo = min(lat), hi = max(lat)), by = .(pair, when)][, .(lo = max(lo), hi = min(hi)), by = pair]
MS <- merge(M, RG, by = "pair")[lat >= lo & lat <= hi]
MS[, cell := floor(lat / CELL) * CELL]

## ---- 2  regions ------------------------------------------------------------------
# Indian Ocean: latitude bands of Brock et al. (2023), half-open [south, north).
REG_I <- data.table(region = c("S. Indian Ocean gyre", "Equatorial", "Bay of Bengal"),
                    lo = c(-31, -12, 5), hi = c(-12, 5, 18))
SI <- MS[pair == "I09N"]
SI[, region := REG_I$region[findInterval(lat, c(REG_I$lo, 18), rightmost.closed = TRUE)]]
stopifnot(!anyNA(SI$region))

# Atlantic: the three Longhurst provinces both cruises sampled. CNRY and SATL are
# A16N-only; the A16N limb toward Iberia lies ~10 degrees east of the AMT28 track.
REG_A <- data.table(region = c("NASE", "NATR", "WTRA"),
                    label = c("N Atlantic subtropical gyre (east)", "N Atlantic tropical gyre",
                              "Western tropical Atlantic"))
SA <- MS[pair == "ATL"]
suppressMessages(sf_use_s2(FALSE))
LH <- st_read(list.files(file.path(DATA, "metadata/longhurst_v4_2010"), pattern = "shp$", full.names = TRUE)[1],
              quiet = TRUE)
SA[, region := suppressMessages(st_join(st_as_sf(SA, coords = c("lon", "lat"), crs = 4326, remove = FALSE),
                                        LH))$ProvCode]
SA <- SA[!(when == "later" & lat >= 29 & lat <= 37 & lon > -19.5)][region %in% REG_A$region]

REG_I[, `:=`(lo = pmax(lo, min(SI$lat)), hi = pmin(hi, max(SI$lat)))]
REG_A <- merge(REG_A, SA[, .(lo = min(lat), hi = max(lat)), by = region], by = "region")
setorder(REG_I, lo); setorder(REG_A, lo)
SI[, region := factor(region, REG_I$region)]; SA[, region := factor(region, REG_A$region)]

PAIRS <- list(
  I09N = list(S = SI, REG = REG_I, tag_t = "A", tag_d = "C",
              title = "Eastern Indian Ocean",
              lab = c(earlier = "I09N 2016", later = "I09N 2025"),
              binkey = TRUE, skey = TRUE,
              legpos = c(.015, .03), legjust = c(0, 0),
              xlab = "Change in copies per genome (I09N 2025 vs 2016)"),
  ATL  = list(S = SA, REG = REG_A, tag_t = "B", tag_d = "D",
              title = "Northeastern Atlantic Ocean",
              lab = c(earlier = "AMT28 2018", later = "A16N 2023"),
              binkey = FALSE, skey = FALSE,
              legpos = c(.45, .78), legjust = c(.5, .5),
              xlab = "Change in copies per genome (A16N 2023 vs AMT28 2018)"))
for (nm in names(PAIRS)) {
  cat(nm, "samples per region x occupation:\n")
  print(dcast(PAIRS[[nm]]$S, region ~ when, fun.aggregate = length))
}

## ---- 3  bin and PC1 change by region ------------------------------------------------
# Two tests per region: Fisher exact on the per-sample bin mix, and a paired
# Wilcoxon on cell-mean PC1 over 1-degree cells sampled in both occupations.
# PC1 carries the figure's sign, so a positive change is a shift toward the Fe end.
bin_change <- function(P, seed) {
  S <- P$S
  set.seed(seed)
  R <- S[, .(n_earlier = sum(when == "earlier"), n_later = sum(when == "later"),
             pc1_median_earlier = median(pc1[when == "earlier"]),
             pc1_median_later = median(pc1[when == "later"]),
             p_bins_fisher = fisher.test(table(when, factor(bin, names(gcol))),
                                         simulate.p.value = TRUE, B = 2e4)$p.value,
             p_pc1_samples = wilcox.test(pc1 ~ when)$p.value), by = region]
  C <- dcast(S[, .(pc1 = mean(pc1)), by = .(region, cell, when)],
             region + cell ~ when, value.var = "pc1")[!is.na(earlier) & !is.na(later)]
  R <- merge(R, C[, .(n_cells = .N, pc1_change_cells = mean(later - earlier),
                      p_pc1_cells = suppressWarnings(
                        wilcox.test(later, earlier, paired = TRUE, exact = FALSE))$p.value),
                  by = region], by = "region")
  R[, direction := fifelse(pc1_change_cells > 0, "toward Fe end", "toward P end")]
  BN <- merge(CJ(region = levels(S$region), when = c("earlier", "later"), bin = names(gcol)),
              S[, .N, by = .(region, when, bin)], all.x = TRUE)[is.na(N), N := 0]
  BN[, pct := round(100 * N / sum(N), 1), by = .(region, when)]
  R <- merge(R, dcast(BN, region ~ bin + when, value.var = "pct"), by = "region")
  R[, region := factor(as.character(region), levels(S$region))]
  setorder(R, region)
  R[]
}
BC <- rbindlist(lapply(names(PAIRS), function(nm) cbind(pair = nm, bin_change(PAIRS[[nm]], 11))))
fwrite(BC[, lapply(.SD, function(x) if (is.double(x)) signif(x, 3) else x)],
       file.path(OUT, "repeat_pairs_bin_change.csv"))
print(BC[, .(pair, region, n_earlier, n_later, p_bins_fisher = signif(p_bins_fisher, 2),
             n_cells, pc1_change_cells = round(pc1_change_cells, 2),
             p_pc1_cells = signif(p_pc1_cells, 2), direction)])

## ---- 4  accessory-trait change over matched latitude cells -------------------------
# Each 1-degree cell sampled in both occupations gives one paired value, so
# closely spaced stations in one occupation do not outweigh the sparser other.
trait_change <- function(S, seed) {
  L <- melt(cbind(S[, .(samp_name, region, when, cell)], as.data.table(V[S$samp_name, TT$disp])),
            id.vars = c("samp_name", "region", "when", "cell"), variable.name = "trait", value.name = "v")
  C <- dcast(L[, .(v = mean(v)), by = .(region, trait, cell, when)],
             region + trait + cell ~ when, value.var = "v")[!is.na(earlier) & !is.na(later)]
  set.seed(seed)
  R <- C[, { d <- later - earlier; bs <- replicate(NBOOT, mean(sample(d, replace = TRUE)))
    .(n_cells = .N, mean_earlier = mean(earlier), mean_later = mean(later), delta = mean(d),
      ci_lo = unname(quantile(bs, .025)), ci_hi = unname(quantile(bs, .975)),
      cells_up = sum(d > 0), cells_down = sum(d < 0),
      p = suppressWarnings(wilcox.test(later, earlier, paired = TRUE, exact = FALSE))$p.value) },
    by = .(region, trait)]
  R[, q_BH := p.adjust(p, "BH"), by = region]
  R <- merge(R, TT[, .(trait = disp, class = cls, tc = col)], by = "trait")
  R[, `:=`(sig = q_BH < .05, trait = factor(as.character(trait), TT$disp),
           tlab = factor(FIGLAB(trait), FIGLAB(rev(TT$disp))))]
  setorder(R, region, trait)
  R[]
}
for (nm in names(PAIRS)) PAIRS[[nm]]$TR <- trait_change(PAIRS[[nm]]$S, 21)
stopifnot(sapply(PAIRS, function(P) nrow(P$TR)) == 3L * nrow(TT))
fwrite(rbindlist(lapply(names(PAIRS), function(nm)
  cbind(pair = nm, PAIRS[[nm]]$TR[, .(region, trait, class, n_cells, mean_earlier, mean_later, delta,
                                      ci_lo, ci_hi, cells_up, cells_down, p, q_BH)]))
  )[, lapply(.SD, function(x) if (is.double(x)) signif(x, 4) else x)],
  file.path(OUT, "repeat_pairs_trait_change.csv"))
for (nm in names(PAIRS)) {
  cat(sprintf("\n%s significant trait changes (BH q < 0.05):\n", nm))
  print(PAIRS[[nm]]$TR[sig == TRUE, .(region, trait, n_cells, delta = signif(delta, 2), q = signif(q_BH, 2))])
}

## ---- 5  panels -----------------------------------------------------------------------
# Panel letters are set as the first run of a markdown title: patchwork tags drift
# away from the plot edge under free().
ttl <- function(tag, txt) sprintf(
  "<span style='font-size:12pt'>**%s**</span><span style='color:#FFFFFF00'>xx</span>**%s**", tag, txt)
YL <- range(MS$pc1); YL <- YL + c(-.04, .16) * diff(YL)
th <- theme_classic(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 10), plot.title.position = "plot",
        axis.text = element_text(colour = "black", size = 8), plot.margin = margin(2, 2, 2, 2))
stopifnot(MS[bin == levels(bin)[1], mean(pc1)] < 0)   # P end negative, as in Figure 1

pc1_panel <- function(P) {
  S <- copy(P$S)[, occ := factor(P$lab[when], P$lab)]
  C <- S[, .(pc1 = mean(pc1), n = .N), by = .(occ, cell)][order(occ, cell)]
  C[, seg := cumsum(c(TRUE, diff(cell) > 3)), by = occ][, lat := cell + .5]
  RG <- copy(P$REG)[, band := rep(c("grey95", "white"), length.out = .N)]
  LVL <- data.table(lat = NA_real_, pc1 = NA_real_, bin = factor(names(gcol), names(gcol)))
  set.seed(3)
  p <- ggplot() +
    geom_rect(data = RG, aes(xmin = lo, xmax = hi, ymin = -Inf, ymax = Inf), fill = RG$band, colour = NA) +
    geom_vline(xintercept = (head(RG$hi, -1) + tail(RG$lo, -1)) / 2, linetype = "dashed",
               colour = "grey50", linewidth = .35) +
    geom_text(data = RG, aes(x = (lo + hi) / 2, y = YL[2], label = region), vjust = 1, size = 2.9,
              fontface = "bold", colour = "grey25") +
    geom_hline(yintercept = 0, colour = "grey75", linewidth = .3) +
    geom_point(data = LVL, aes(lat, pc1, colour = bin), na.rm = TRUE) +
    geom_point(data = S[sample(.N)], aes(lat, pc1, colour = bin, shape = occ), size = 1.1,
               alpha = .75, stroke = .4) +
    geom_path(data = C, aes(lat, pc1, linetype = occ, group = interaction(occ, seg)),
              colour = "grey15", linewidth = .4) +
    scale_colour_manual(values = gcol, limits = names(gcol), drop = FALSE, name = NULL) +
    scale_shape_manual(values = setNames(c(1, 16), P$lab), name = NULL) +
    scale_linetype_manual(values = setNames(c("22", "solid"), P$lab), name = NULL) +
    scale_x_continuous(breaks = seq(-40, 50, 10), expand = expansion(c(.01, .01)),
                       labels = function(b) ifelse(b < 0, paste0(-b, "\u00b0S"),
                                                   ifelse(b > 0, paste0(b, "\u00b0N"), "0\u00b0"))) +
    coord_cartesian(ylim = YL) +
    # The bin colours are keyed once at the top of the figure (bin_legend), and
    # each panel keys only its own two occupations, inside the panel beside the
    # curves they describe: with both pairs collected at the foot of the block
    # the reader met five colours and two near-identical line keys at once.
    guides(colour = "none",
           shape = guide_legend(order = 2, override.aes = list(size = 1.4, colour = "grey15")),
           linetype = guide_legend(order = 2, keywidth = unit(.9, "lines"))) +
    labs(x = "Latitude", y = "PC1 (P end \u2190   \u2192 Fe end)") +
    th + theme(legend.position = "inside", legend.position.inside = P$legpos,
               legend.justification.inside = P$legjust, legend.direction = "horizontal",
               legend.margin = margin(1, 3, 1, 3), legend.text = element_text(size = 8.5),
               legend.background = element_rect(fill = "#FFFFFFBF", colour = NA),
               legend.key = element_rect(fill = "#FFFFFF00", colour = NA),
               legend.key.height = unit(.3, "cm"), legend.key.spacing.x = unit(.05, "cm"))
  list(p = p, C = C)
}

# One tile per matched latitude cell per occupation, filled by that cell's
# MODAL stress class (ties broken by the palette order). The strip shares
# pc1_panel's x scale and sits directly beneath it, so each tile lines up with
# the samples above it.
SLV <- names(STRESS)[names(STRESS) %chin% unique(MS$sclass)]
stress_cells <- function(P) {
  S <- copy(P$S)[, occ := factor(P$lab[when], P$lab)]
  S[, .(n = .N, n_classes = uniqueN(sclass),
        cls = names(which.max(table(factor(sclass, SLV))))), by = .(occ, cell)]
}

trait_panel <- function(P)
  ggplot(P$TR, aes(delta, tlab)) +
    geom_vline(xintercept = 0, colour = "grey45", linewidth = .35) +
    geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi), width = 0, orientation = "y",
                  colour = "grey60", linewidth = .3) +
    geom_point(aes(fill = I(ifelse(sig, tc, "white")), colour = I(tc)), shape = 21, size = 1.3, stroke = .5) +
    facet_wrap(~ region, nrow = 1, scales = "free_x") +
    scale_x_continuous(n.breaks = 4, expand = expansion(mult = .08)) +
    labs(x = P$xlab, y = NULL, title = ttl(P$tag_d, P$title)) +
    th + theme(axis.text.y = element_text(colour = rev(TT$col), face = "bold", size = 8),
               axis.text.x = element_text(size = 8), strip.background = element_blank(),
               strip.text = element_text(face = "bold", size = 9),
               panel.grid.major.y = element_line(colour = "grey93", linewidth = .3),
               panel.spacing.x = unit(.5, "lines"))

# Legend-only strip: theme_void() leaves an empty panel, so the key is placed at
# the top of the strip and the blank remainder below it becomes the gap before
# panel A's title.
bin_legend <- function() {
  LVL <- data.table(x = NA_real_, y = NA_real_, bin = factor(names(gcol), names(gcol)))
  ggplot(LVL, aes(x, y, colour = bin)) +
    geom_point(na.rm = TRUE) +
    scale_colour_manual(values = gcol, limits = names(gcol), name = "Acquisition bin") +
    guides(colour = guide_legend(nrow = 1, override.aes = list(size = 1.8))) +
    leg_th() + theme(legend.key.spacing.x = unit(.14, "cm"))
}

# The panel title moves out of the scatter so the bin key can sit between the two.
# The strip carries the SAME y scale with every mark drawn transparent, so its
# axis reserves exactly the width the scatter's axis does and the tag lands where
# it did when the title was part of the panel.
title_strip <- function(P)
  ggplot(data.table(x = 0, y = 0)) + geom_blank(aes(x, y)) +
    scale_y_continuous(limits = YL, breaks = seq(-10, 15, 5)) +
    labs(x = NULL, y = "PC1 (P end \u2190   \u2192 Fe end)", title = ttl(P$tag_t, P$title)) +
    th + theme(axis.text = element_text(colour = "transparent", size = 8),
               axis.title.y = element_text(colour = "transparent"),
               axis.ticks = element_line(colour = "transparent"),
               axis.line = element_blank(), plot.margin = margin(2, 2, 0, 2))

# shared settings for the two legend-only strips
leg_th <- function() theme_void(base_size = 9) +
  theme(legend.position = "top", legend.justification = "center",
        legend.title = element_text(face = "bold", size = 8.5, vjust = .5),
        legend.title.position = "left",
        legend.text = element_text(size = 8.5), legend.margin = margin(0, 0, 0, 0),
        # default legend.box.spacing is 11 pt, which is most of the gap between
        # a strip's key and the panel it sits against
        legend.box.spacing = unit(0, "pt"), plot.margin = margin(3, 2, 0, 2))


pA <- pc1_panel(PAIRS$I09N); pB <- pc1_panel(PAIRS$ATL)
fwrite(rbind(cbind(pair = "I09N", pA$C), cbind(pair = "ATL", pB$C))[, pc1 := round(pc1, 3)],
       file.path(OUT, "repeat_pairs_pc1_cells.csv"))
SC <- rbindlist(lapply(names(PAIRS), function(nm)
  cbind(pair = nm, stress_cells(PAIRS[[nm]]))))
fwrite(SC[order(pair, occ, cell)], file.path(OUT, "repeat_pairs_stress_cells.csv"))
cat(sprintf("stress tiles: %d cells, %d (%.0f%%) unanimous on class\n",
            nrow(SC), SC[n_classes == 1L, .N], 100 * SC[, mean(n_classes == 1L)]))

WID <- c(diff(range(SI$lat)), diff(range(SA$lat)))
# ONE patchwork for the whole top block: a single grid is what keeps the tiles
# under their samples and each title over its own column. The two keys span both
# columns, and wrap_elements(full=) opts them out of panel alignment so they
# centre on the full figure width rather than on the panel area, which had left
# them sitting off to the right.
# No guide collection anywhere: collection pools every key into one box, which is
# what the collaborator found hard to read, and `& theme(legend.position=)` would
# also override the panels' inside legends.
DES <- c(area(1, 1), area(1, 2),            # titles
         area(2, 1, 2, 2),                  # acquisition-bin key
         area(3, 1), area(3, 2))            # scatters
top <- title_strip(PAIRS$I09N) + title_strip(PAIRS$ATL) +
  wrap_elements(full = bin_legend()) +
  pA$p + pB$p +
  # a theme_void() strip still has a panel, which becomes blank space under the
  # key: these three rows are sized so that remainder is a hairline, not a gap
  plot_layout(design = DES, widths = WID, heights = c(.012, .005, 1))
fig <- free(top) / trait_panel(PAIRS$I09N) / trait_panel(PAIRS$ATL) +
  plot_layout(heights = c(2.30, 1, 1)) &
  theme(plot.title = ggtext::element_markdown(size = 10, margin = margin(t = 1, b = 3)),
        plot.title.position = "plot")
ggsave(file.path(OUT, "repeat_pairs_pc1_figure.png"), fig, width = FIGW, height = FIGH, dpi = 300, bg = "white")
ggsave(file.path(OUT, "repeat_pairs_pc1_figure.pdf"), fig, width = FIGW, height = FIGH, bg = "white", device = cairo_pdf)
cat(sprintf("\nwritten: %s\n", file.path(OUT, "repeat_pairs_pc1_figure.png")))

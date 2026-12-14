# 03_figure_bins_composite.R
# Figure 1: the five nutrient acquisition bins.
#   A  PC1 x PC2 ordination with trait loadings
#   B  PC1 x PC3
#   C  trait dendrogram over each bin's share of accessory trait abundance
#   D  accessory copies per genome across the bins, by nutrient class
#
#   Rscript --vanilla manuscript_code/03_figure_bins_composite.R
#
# Reads out/bins_core.rds; writes out/bins_composite_figure.{png,pdf}.

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork)
  library(colorspace) })

OUT <- "manuscript_code/out"

# ISME J: double-column width 183 mm; printable depth limit 247 mm
FIGW <- 7.2; FIGH <- 9.5

B <- readRDS(file.path(OUT, "bins_core.rds"))
TR <- B$TR; TN <- B$TN; ord <- B$ord; VIR <- B$VIR; VAR <- B$VAR; MPs <- B$MPs

# Figures drop the Mo parenthetical from the nitrate trait to save horizontal
# space; the CSVs keep the full name.
FIGLAB <- function(x) sub(" \\(incl\\. Mo cofactor\\)", "", as.character(x))
CLA  <- c(P = "#6A4C93", N = "#8AC926", Nd = "#D88BB3", Fe = "#FF595E")   # trait class
TLAB <- B$TNLAB[names(CLA)]
XM <- numeric(length(TR) - 1L)            # internal-node x, filled by the tree loop
tcol <- setNames(unname(CLA[TN[ord]]), ord)                              # one colour per class
HEAT_CAP <- 0.40
stopifnot(identical(names(CLA), B$NUT), setequal(names(tcol), names(TR)))

BS <- 9                                   # arrow labels stay at 5.5 pt, see pA
LEGPT <- 8.5                              # every legend in the figure
th <- theme_classic(base_size = BS) + theme(
  plot.title.position = "plot", axis.text = element_text(size = BS - 1),
  legend.text = element_text(size = LEGPT),
  legend.title = element_text(size = LEGPT, face = "bold"),
  plot.tag = element_text(face = "bold", size = BS + 2),
  plot.margin = margin(2, 2, 2, 2))
binscale <- function(guide = "none", aes = "fill")
  scale_discrete_manual(aes, values = VIR, name = "bin", guide = guide)

## ---- ordination ---------------------------------------------------------------
s <- sign(cor(B$pc1, B$pcc$x[, 1]))
D <- data.table(p = B$pc1, pc2 = B$pcc$x[, 2], pc3 = B$pcc$x[, 3], v5 = MPs$bin)
TOP <- tail(names(VIR), 2)                       # the two Fe-end bins, for the AUC below
LD <- data.table(trait = rownames(B$pcc$rotation), l1 = B$pcc$rotation[, 1] * s,
                 l2 = B$pcc$rotation[, 2], cls = TN[rownames(B$pcc$rotation)])
AS <- 0.85 * min(diff(range(D$p)), diff(range(D$pc2))) / 2 / max(sqrt(LD$l1^2 + LD$l2^2))
LD[, `:=`(x = l1 * AS, y = l2 * AS)]
stopifnot(LD[cls == "P", mean(x)] < 0, LD[cls == "Fe", mean(x)] > 0)   # P end negative

auc <- function(a, b) { r <- rank(c(a, b))
  (sum(r[seq_along(a)]) - length(a) * (length(a) + 1) / 2) / (length(a) * length(b)) }
AUC45 <- sapply(c("p", "pc2", "pc3"), function(j) {
  a <- auc(D[v5 == TOP[2], get(j)], D[v5 == TOP[1], get(j)]); max(a, 1 - a) })
cat(sprintf("%s vs %s separation (AUC): PC1 %.2f, PC2 %.2f, PC3 %.2f\n",
            TOP[2], TOP[1], AUC45[1], AUC45[2], AUC45[3]))

pA <- ggplot() +
  geom_point(data = D[order(v5 == TOP[2])], aes(p, pc2, colour = v5), shape = 16, size = .75, alpha = .7) +
  binscale(aes = "colour") + ggnewscale::new_scale_colour() +
  geom_segment(data = LD, aes(0, 0, xend = x, yend = y, colour = cls), linewidth = .35,
               arrow = arrow(length = unit(.9, "mm"), type = "closed")) +
  ggrepel::geom_label_repel(data = LD, aes(x, y, label = FIGLAB(trait), colour = cls), size = 1.95,   # 5.5 pt, left small by request
               fontface = "bold", fill = scales::alpha("white", .7), linewidth = 0,
               label.padding = unit(.08, "lines"), label.r = unit(.05, "lines"),
               min.segment.length = Inf, box.padding = .08,
               max.overlaps = Inf, seed = 1, show.legend = FALSE) +
  # two rows, like panel B's bin legend: at the larger legend type the four
  # class names on one row run into panel B's legend title
  scale_colour_manual(values = CLA, labels = TLAB, breaks = names(CLA), name = "trait class",
                      guide = guide_legend(nrow = 2,
                                           override.aes = list(linewidth = 1.1))) +
  th + theme(legend.position = "bottom", legend.text = element_text(size = LEGPT),
             legend.title = element_text(size = LEGPT, face = "bold"),
             legend.key.width = unit(.46, "cm"), legend.spacing.x = unit(.1, "cm")) +
  labs(x = sprintf("PC1 (%.1f%%)", VAR[1]), y = sprintf("PC2 (%.1f%%)", VAR[2]))

pB <- ggplot(D[order(v5 == TOP[2])], aes(p, pc3, colour = v5)) +
  geom_point(shape = 16, size = .85, alpha = .7) +
  binscale(aes = "colour", guide = guide_legend(override.aes = list(size = 1.5, alpha = 1), nrow = 2)) +   # 2 rows: Bin_NFe+ is too wide for one
  th + theme(legend.position = "bottom") +
  labs(x = sprintf("PC1 (%.1f%%)", VAR[1]), y = sprintf("PC3 (%.1f%%)", VAR[3]))

## ---- trait dendrogram, which sets the column order ------------------------------
# Ward.D2 on the traits, the transpose of the sample clustering in 01: centre each
# trait column of CL and take the euclidean distance between columns, which equals
# sqrt((n - 1) * tau_ij) for the compositional log-ratio variation tau. All four
# classes come out contiguous, so the class bars below the matrix still work.
hct  <- hclust(dist(t(scale(B$CL, center = TRUE, scale = FALSE))), method = "ward.D2")
TORD <- colnames(B$CL)[hct$order]
pos  <- numeric(length(TORD)); pos[hct$order] <- seq_along(TORD)
SEG  <- rbindlist(lapply(seq_len(nrow(hct$merge)), function(i) {
  j  <- hct$merge[i, ]
  cx <- ifelse(j < 0, pos[abs(j)], NA_real_); ch <- ifelse(j < 0, 0, NA_real_)
  for (k in 1:2) if (j[k] > 0) { cx[k] <- XM[j[k]]; ch[k] <- hct$height[j[k]] }
  XM[i] <<- mean(cx); h <- hct$height[i]
  # a negative merge entry is a leaf, so these two verticals are the tips; they
  # take the trait's class colour, every internal branch stays grey
  tip <- ifelse(j < 0, unname(TN[colnames(B$CL)[abs(j)]]), NA_character_)
  data.table(x = c(cx[1], cx[2], cx[1]), xend = c(cx[1], cx[2], cx[2]),
             y = c(ch[1], ch[2], h),     yend = c(h, h, h),
             cls = c(tip[1], tip[2], NA_character_)) }))
stopifnot(SEG[!is.na(cls), .N] == length(TORD), all(SEG$cls[!is.na(SEG$cls)] %in% names(CLA)))

## ---- trait composition of each bin ----------------------------------------------
CM <- copy(B$CM)
CM[, trait := factor(as.character(trait), TORD)]        # dendrogram order
CM[, cell_fill := mapply(function(h, f) colorRampPalette(c("#FFFFFF", h))(101)[round(f * 100) + 1],
                         tcol[as.character(trait)], pmin(share / HEAT_CAP, 1))]
CM[, cell_lum := farver::decode_colour(cell_fill, to = "hcl")[, "l"]]
CM[, yb := factor(sub("  .*", "", as.character(ugroup)), rev(names(VIR)))]
stopifnot(!anyNA(CM$yb), CM[, abs(sum(share) - 1) < 1e-8, by = ugroup]$V1)

TL  <- levels(CM$trait)
CLS <- data.table(trait = TL, cls = TN[TL], x = seq_along(TL))[, .(x0 = min(x) - .45, x1 = max(x) + .45), by = cls]
CLS[, lab := c(P = "P", N = "N, Fe-replete", Nd = "N, Fe-deplete", Fe = "Fe")[cls]]
stopifnot(identical(CLS$cls, names(CLA)),               # classes in display order
          "the dendrogram order must keep every class contiguous" =
            all(vapply(split(seq_along(TL), TN[TL]),
                       function(i) max(i) - min(i) + 1L == length(i), logical(1))))
NB <- length(VIR)
XLIM <- c(1 - .75, length(TL) + .1)                     # shared with the dendrogram
# The top labels are angled and anchored at their column, so the rightmost one
# runs off the panel; both C sub-panels carry the same right pad to stay aligned.
RPAD <- 44

# Flattened with a square-root height axis and no scale: at full linear scale the
# root merge at 381 is 3.5x the next-deepest, and everything below 110 collapses
# into a few pixels. The tree is here for the column ORDER and the grouping, not
# for reading merge heights off.
pdend <- ggplot(SEG) +
  geom_segment(aes(x, y, xend = xend, yend = yend, colour = cls),
               linewidth = .45, lineend = "round", show.legend = FALSE) +
  scale_colour_manual(values = CLA, na.value = "grey55") +
  scale_x_continuous(limits = XLIM, expand = c(0, 0), position = "top",
                     breaks = seq_along(TORD), labels = FIGLAB(TORD)) +
  scale_y_sqrt(expand = expansion(mult = c(0, .03))) +
  th + theme(axis.line = element_blank(), axis.ticks = element_blank(),
             axis.text.x.top = element_text(angle = 40, hjust = 0, size = BS - .5),
             axis.text.y = element_blank(),
             plot.margin = margin(1, RPAD, 1, 2)) +
  labs(x = NULL, y = NULL)

pheat <- ggplot(CM, aes(trait, yb)) +
  geom_tile(aes(fill = cell_fill), colour = "white", linewidth = .25) +
  geom_text(aes(label = ifelse(share >= .02, sprintf("%.0f", 100 * share), "")), size = 2.8,
            colour = ifelse(CM$cell_lum < 55, "white", "grey15")) +
  scale_fill_identity() +
  geom_tile(data = data.table(trait = TL[1], yb = factor(names(VIR), rev(names(VIR)))),
            aes(x = .2, y = yb), width = .28, height = .82, fill = VIR, colour = "grey45",
            linewidth = .15, inherit.aes = FALSE) +
  # class bars now sit UNDER the matrix, the trait names on top under the tree
  geom_segment(data = CLS, aes(x = x0, xend = x1, y = .40, yend = .40, colour = cls),
               linewidth = .8, inherit.aes = FALSE, show.legend = FALSE) +
  geom_text(data = CLS, aes(x = (x0 + x1) / 2, y = .02, label = lab, colour = cls), size = 3.2,
            fontface = "bold", inherit.aes = FALSE, show.legend = FALSE) +
  scale_colour_manual(values = CLA) +
  scale_x_discrete(expand = expansion(add = c(.75, .1))) +
  scale_y_discrete(expand = expansion(add = c(1.05, .5))) +
  coord_cartesian(clip = "off") +
  th + theme(axis.line = element_blank(), axis.ticks = element_blank(),
             axis.text.x = element_blank(),
             axis.text.y = element_text(size = BS, face = "bold"),
             plot.margin = margin(0, RPAD, 6, 2)) +
  labs(x = NULL, y = NULL)

pC <- (pdend + labs(tag = "C")) / pheat + plot_layout(heights = c(.26, 1))

## ---- panel D, accessory copies per genome across the bins ------------------------
# Transplanted from the breadth figure. The bin means and their bootstrap
# intervals are recomputed here over ALL 18 traits with the same seed and the
# same trait order as 05, so the numbers are identical to trait_copies_by_bin.csv.
CORE <- list(
  "Ammonium transport"            = "amt1",
  "Urea transport and hydrolysis" = c("ureA","ureB","ureC","ureD","ureE","ureF","ureG",
                                      "urtA","urtB","urtC","urtD","urtE"),
  "Phosphate transport"           = c("pstS","pstC","pstA","pstB"),
  "Ferric iron transport"         = c("futA","futB","futC"))
NBOOT <- 2000L; SEED_BINS <- 13L
PT <- BS - 1
SHP <- c(21, 22, 24, 23, 25); LT <- c("solid", "22", "42", "1343", "4222")
DODGE <- 0.13
BINLAB <- names(VIR)
CLAB <- B$TNLAB

TAB <- sapply(c(CORE, TR), function(g) rowMeans(B$am[, g, drop = FALSE]))
L <- melt(data.table(bin = MPs$bin, as.data.table(TAB)), id.vars = "bin",
          variable.name = "trait", value.name = "cpg", variable.factor = FALSE)
set.seed(SEED_BINS)
S <- L[, { x <- cpg; n <- length(x)
           bs <- replicate(NBOOT, mean(x[sample.int(n, n, replace = TRUE)]))
           .(mean = mean(x), lo = unname(quantile(bs, .025)),
             hi = unname(quantile(bs, .975))) }, by = .(trait, bin)]
S[, zero := mean == 0]
YACC <- c(0, max(S[!trait %chin% names(CORE), hi]) * 1.03)
TOT <- L[, .(m = mean(cpg)), by = trait]
shades <- function(C, k) {
  p <- colorRampPalette(c(colorspace::lighten(C, .55), colorspace::darken(C, .40)))(5)
  p[if (k >= 5L) 1:5 else round(seq(2, 5, length.out = k))] }
wrp <- function(x, n = 17)
  vapply(as.character(x), function(s) paste(strwrap(s, width = n), collapse = "\n"),
         character(1), USE.NAMES = FALSE)

accpanel <- function(cl) {
  tr <- TOT[trait %chin% names(TR)[TN[names(TR)] == cl]][order(-m), trait]
  D  <- S[trait %chin% tr][, trait := factor(trait, tr)]
  D[, x := as.integer(bin) + (as.integer(trait) - (length(tr) + 1) / 2) * DODGE]
  cols <- setNames(rev(shades(CLA[[cl]], length(tr))), tr)
  lab  <- if (cl %chin% c("Nd", "Fe")) wrp(FIGLAB(tr)) else FIGLAB(tr)
  showy <- cl == "P"
  ggplot(D, aes(x, mean, colour = trait, group = trait)) +
    geom_ribbon(aes(ymin = lo, ymax = hi, fill = trait), alpha = .12, colour = NA,
                show.legend = FALSE) +
    geom_line(aes(linetype = trait), linewidth = .45) +
    geom_point(data = D[!(zero)], aes(shape = trait, fill = trait), size = 1.25, stroke = .35) +
    geom_point(data = D[(zero)], aes(shape = trait), fill = "white", size = 1.25,
               stroke = .45, show.legend = FALSE) +
    scale_colour_manual(values = cols, labels = lab, name = NULL) +
    scale_fill_manual(values = cols, labels = lab, name = NULL) +
    scale_linetype_manual(values = setNames(LT[seq_along(tr)], tr), labels = lab, name = NULL) +
    scale_shape_manual(values = setNames(SHP[seq_along(tr)], tr), labels = lab, name = NULL) +
    scale_x_continuous(breaks = seq_along(BINLAB), labels = BINLAB,
                       limits = c(.5, length(BINLAB) + .5)) +
    scale_y_continuous(limits = YACC, breaks = seq(0, .8, .2)) +
    guides(colour = guide_legend(ncol = 1), fill = guide_legend(ncol = 1),
           linetype = guide_legend(ncol = 1), shape = guide_legend(ncol = 1)) +
    labs(x = NULL, y = if (showy) "Copies per genome" else NULL) +
    theme_classic(base_size = PT) +
    theme(axis.title = element_text(size = PT, colour = "grey25"),
          axis.text = element_text(size = PT, colour = "grey25"),
          axis.text.x = element_text(size = PT - 1, angle = 45, hjust = 1),
          axis.text.y = if (showy) element_text(size = PT, colour = "grey25") else element_blank(),
          axis.ticks.y = if (showy) element_line() else element_blank(),
          axis.line.y  = if (showy) element_line() else element_blank(),
          legend.position = "bottom", legend.text = element_text(size = LEGPT),
          legend.key.width = unit(.7, "cm"), legend.key.height = unit(.3, "cm"),
          legend.margin = margin(t = 0), legend.box.spacing = unit(.08, "cm"),
          plot.margin = margin(4, 3, 1, 2))
}
pd <- lapply(names(CLA), accpanel)
pD <- ((pd[[1]] + labs(tag = "D")) + pd[[2]] + pd[[3]] + pd[[4]] + plot_layout(nrow = 1)) /
  guide_area() + plot_layout(heights = c(1, .5), guides = "collect") &
  theme(legend.position = "bottom", legend.box = "horizontal")

## ---- assembly ---------------------------------------------------------------------
fig <- (((pA + labs(tag = "A")) | (pB + labs(tag = "B"))) +
          plot_layout(widths = c(1.1, 1))) / pC /
  free(pD, type = "panel", side = "lr") +
  plot_layout(heights = c(.70, 1.16, 1.00)) &
  theme(plot.tag = element_text(face = "bold", size = BS + 2),
        plot.tag.position = c(0, 1))
ggsave(file.path(OUT, "bins_composite_figure.png"), fig, width = FIGW, height = FIGH, dpi = 300, bg = "white")
ggsave(file.path(OUT, "bins_composite_figure.pdf"), fig, width = FIGW, height = FIGH, device = cairo_pdf)
cat(sprintf("dendrogram order: %s\n", paste(FIGLAB(TORD), collapse = " | ")))
cat(sprintf("written: %s (n = %d surface metagenomes)\n", file.path(OUT, "bins_composite_figure.png"), nrow(MPs)))

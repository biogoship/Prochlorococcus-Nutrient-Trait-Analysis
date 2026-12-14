# 04_figure_world_maps.R
# Figure 2: global distribution of the nutrient acquisition bins. One panel.
#
#   Rscript --vanilla manuscript_code/04_figure_world_maps.R
#
# Reads out/bins_core.rds and out/theta_classifications.csv; writes
# out/world_maps_figure.{png,pdf} and out/bin_stress_class_proportions.csv
# (a source table, not part of any figure).

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork); library(sf) })

DATA <- "/Users/rmaher2/Library/CloudStorage/OneDrive-UCIrvine/Projects/Bio-GO-SHIP/nutrient_analysis"
OUT  <- "manuscript_code/out"
# ISME J: double-column width 183 mm; printable depth limit 247 mm
FIGW <- 7.2; FIGH <- 3.90    # height set so the 2:1 map is height-bound, not letterboxed
BS   <- 9; PTSIZE <- 1.2

VIR  <- readRDS(file.path(OUT, "bins_core.rds"))$VIR
MPs  <- readRDS(file.path(OUT, "bins_core.rds"))$MPs
TH   <- fread(file.path(OUT, "theta_classifications.csv"))

# house nutrient-stress palette; single-nutrient classes first, then co-stress
STRESS <- c(P = "#4A98D4", `P/N` = "#006B34", N = "#F6B21A", `N/Fe` = "#F46A1F", 
            Fe = "#E63B96", `Fe/P` = "#35308F", unassigned = "grey70")
stopifnot(all(TH$class %in% names(STRESS)))

## ---- bin x stress-class proportions -------------------------------------------
BIN_STRESS_SAMPLES <- merge(MPs[, .(samp_name, bin)],
                             TH[, .(samp_name, class)],
                             by = "samp_name", all = FALSE)
stopifnot(nrow(BIN_STRESS_SAMPLES) == nrow(MPs),
          !anyDuplicated(BIN_STRESS_SAMPLES$samp_name),
          !anyNA(BIN_STRESS_SAMPLES$bin),
          !anyNA(BIN_STRESS_SAMPLES$class))

bin_levels <- levels(MPs$bin)
bin_stress <- merge(CJ(bin = bin_levels, class = names(STRESS)),
                    BIN_STRESS_SAMPLES[, .N, by = .(bin, class)],
                    by = c("bin", "class"), all.x = TRUE)
bin_stress[is.na(N), N := 0L]
bin_stress <- merge(bin_stress,
                    BIN_STRESS_SAMPLES[, .(samples = .N), by = bin],
                    by = "bin")
bin_stress[, proportion := N / samples]
bin_stress <- dcast(bin_stress, bin + samples ~ class,
                    value.var = "proportion", fill = 0)
bin_stress[, bin_order := match(bin, bin_levels)]
setorder(bin_stress, bin_order)
bin_stress[, bin_order := NULL]
bin_stress[, (names(STRESS)) := lapply(.SD, round, 6), .SDcols = names(STRESS)]
fwrite(bin_stress, file.path(OUT, "bin_stress_class_proportions.csv"))

## ---- shared basemap ------------------------------------------------------------
# The lon_0 = 210 recentring is baked into the PROJ string, so sample longitudes
# transform as-is with no manual rotation.
bm <- readRDS(file.path(DATA, "trait_analysis/basemap_pacific_v210.rds"))
basemap <- list(geom_sf(data = bm$bb, fill = "white", colour = NA),
                geom_sf(data = bm$gr, colour = "grey95", linewidth = .16),
                geom_sf(data = bm$land, fill = "grey45", colour = "grey45", linewidth = .13))
LAND <- st_make_valid(bm$land)

world_map <- function(D, pal, name) {
  D <- D[, cls := factor(as.character(cls), names(pal))][!is.na(cls)]
  pts <- st_transform(st_as_sf(D[order(-as.integer(cls))], coords = c("lon", "lat"), crs = 4326), bm$prj)
  stopifnot(sum(lengths(st_intersects(pts, LAND)) > 0) == 0)
  lv <- levels(droplevels(D$cls))
  ggplot() + basemap +
    geom_sf(data = pts, aes(colour = cls), shape = 16, size = PTSIZE) +
    scale_colour_manual(values = pal, breaks = lv, name = name,
                        guide = guide_legend(override.aes = list(size = 1.6), nrow = 1)) +
    coord_sf(crs = bm$prj, expand = FALSE) +
    theme_void(base_size = BS) +
    theme(plot.tag = element_text(face = "bold", size = BS + 2), legend.position = "bottom",
          legend.text = element_text(size = BS), legend.title = element_text(size = BS, face = "bold"),
          legend.key.spacing.x = unit(.12, "cm"), legend.margin = margin(t = 1),
          legend.key.height = unit(.3, "cm"), plot.margin = margin(1, 1, 1, 1))
}

fig <- world_map(MPs[, .(lon, lat, cls = bin)], VIR, "Acquisition bin")
ggsave(file.path(OUT, "world_maps_figure.png"), fig, width = FIGW, height = FIGH, dpi = 300, bg = "white")
ggsave(file.path(OUT, "world_maps_figure.pdf"), fig, width = FIGW, height = FIGH, bg = "white", device = cairo_pdf)
cat(sprintf("written: %s (n = %d surface metagenomes)\n",
            file.path(OUT, "world_maps_figure.png"), nrow(MPs)))

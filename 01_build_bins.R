# 01_build_bins.R
# Nutrient utilization bins from Prochlorococcus accessory gene abundance.
#
# Sample x gene abundances (already normalised to single-copy core genes) are
# reduced to 14 substrate traits, converted to compositions, CLR-transformed,
# and cut into five bins along the compositional P -> Fe axis.
#
#   Rscript --vanilla 01_build_bins.R
#
# Writes out/bins_core.rds (consumed by scripts 02-04), out/bin_assignments.csv,
# out/trait_definitions.csv, out/sample_accounting.csv and
# out/sample_trait_shares.csv.

suppressPackageStartupMessages({ library(data.table); library(cluster) })

DATA <- "/Users/rmaher2/Library/CloudStorage/OneDrive-UCIrvine/Projects/Bio-GO-SHIP/nutrient_analysis"
OUT  <- "manuscript_code/out"
dir.create(OUT, showWarnings = FALSE)

SEED_REPLICATE <- 1L                                    # biological-replicate draw
TARA_LOWER     <- "0.22"                                # prokaryotic size fractions kept
TARA_UPPER     <- c(1.6, 3)
DEPTH_MAX      <- 20                                    # surface samples, m
NORM_MIN       <- 10                                    # minimum SCCG depth
QC_EXCLUDE     <- c("GS_I08S_2024_044_MG", "GS_I08S_2024_052_MG") # mislabelled samples
PREV_ACCESSORY <- c(5, 95)                              # accessory prevalence window, %
K              <- 5L                                    # number of bins

## ---- 1  inputs ---------------------------------------------------------------
cov <- fread(file.path(DATA, "hpc_output/prochlorococcus_cov50_all_results.tsv"), quote = "",
             select = c("sample", "consensus_ck_cluster", "norm_factor", "norm_abund"))
meta <- setDT(readRDS(file.path(DATA, "seqmeta.rds")))
genes <- fread(file.path(DATA, "trait_analysis/pro_nutrient_genes_final.tsv"))[genus == "Prochlorococcus"]

## ---- 2  sample selection -------------------------------------------------------
# TARA contributes six size fractions; only the two prokaryotic fractions are
# comparable with the GO-SHIP libraries. Other cruises have no fraction column.
stopifnot(!anyNA(meta$short_name),
          meta[short_name == "TARA", uniqueN(paste(size_fraction_lower, size_fraction_upper)),
               by = samp_name][, all(V1 == 1L)])
meta[, keep_fraction := short_name != "TARA" |
       (!is.na(size_fraction_lower) & size_fraction_lower == TARA_LOWER &
          size_fraction_upper %in% TARA_UPPER)]
n_tara_drop <- meta[short_name == "TARA" & !keep_fraction, uniqueN(samp_name)]

# Some sequencing runs carry the dual index in lib_id
# (xR128-L6-G1-P001-TAAGGCGA-GCGATCTA) while the coverage table names the
# library without it. Match on both forms or the whole run falls through.
meta[, lib_core := sub("^(.*)-[ACGT]{6,}-[ACGT]{6,}$", "\\1", as.character(lib_id))]

# results keys appear under samp_name, lib_id, the index-stripped lib_id or NCBI_SRR
br <- unique(rbindlist(lapply(c("samp_name", "lib_id", "lib_core", "NCBI_SRR"), function(k)
  meta[keep_fraction == TRUE,
       .(key = sub("_meta$", "", as.character(get(k))), samp_name = as.character(samp_name),
         short_name = as.character(short_name), eventDate = as.character(eventDate),
         lon = decimalLongitude, lat = decimalLatitude,
         depth = maximumDepthInMeters, cat = samp_category)]
)))[!is.na(key) & key != ""]
stopifnot("a join key maps to >1 samp_name" = br[, uniqueN(samp_name), by = key][, all(V1 == 1L)],
          "cruise and date must be single-valued within samp_name" =
            br[, uniqueN(paste(short_name, eventDate)), by = samp_name][, all(V1 == 1L)])
br <- br[, .SD[1], by = key]

# CK cluster -> gene, summing clusters that map to the same gene
P <- merge(cov, unique(genes[, .(ck_cluster, gene)]), by.x = "consensus_ck_cluster", by.y = "ck_cluster")
P <- P[, .(norm_abund = sum(norm_abund), norm_factor = norm_factor[1]), by = .(sample, gene)]
P <- merge(P, br, by.x = "sample", by.y = "key")
SM <- unique(P[, .(samp_name, short_name, eventDate, lon, lat, depth, cat, norm_factor)])[, .SD[1], by = samp_name]

# surface, adequate Prochlorococcus coverage, real samples, located
pass <- SM[depth <= DEPTH_MAX & norm_factor >= NORM_MIN & cat == "sample" &
             !samp_name %in% QC_EXCLUDE & !is.na(lon) & !is.na(lat) & !is.na(eventDate)]
stopifnot(!anyNA(pass$depth))

# one biological replicate per water sample: samples sharing position, depth and
# date are repeat bottles of the same water, so one is drawn at random
set.seed(SEED_REPLICATE)
keep <- pass[sample(.N)][, .SD[1], by = .(lat, lon, depth, eventDate)]
n_rep_drop <- nrow(pass) - nrow(keep)
keep <- keep$samp_name

AM <- dcast(P[samp_name %in% keep, .(norm_abund = sum(norm_abund)), by = .(samp_name, gene)],
            samp_name ~ gene, value.var = "norm_abund", fill = 0)
am <- as.matrix(AM[, -1]); rownames(am) <- AM$samp_name
presA <- am > 0
MPs <- SM[samp_name %in% keep][match(rownames(am), samp_name)]
stopifnot(identical(MPs$samp_name, rownames(am)))

## ---- 3  substrate traits -------------------------------------------------------
# Genes present in essentially every genome cannot discriminate samples, and
# genes seen in almost none are too sparse to cluster on.
prv <- 100 * colMeans(presA)
ACC <- names(prv)[prv >= PREV_ACCESSORY[1] & prv < PREV_ACCESSORY[2]]

TR <- list(
  "Nitrate uptake and reduction (incl. Mo cofactor)"     = "nrtP narB narM moaA moaB moaC moaD moaE mobA moeA g43390 narX2",
  "Nitrite transport"          = "focA",
  "Nitrite reduction"          = "nirA nirX",
  "Cyanate assimilation"                    = "cynA cynB cynD cynS g55128",
  "Nitrile / cyanide assimilation"          = "nitB nitC nitD nitE nitF nitG nitH",
  "Amino-acid transport"       = "bgtA natF natG natH",
  "Amino-acid catabolism"        = "g1744 leuDH soxA",
  "Phosphite assimilation"                  = "ptxA ptxB ptxC ptxD",
  "Phosphonate transport"      = "phnC2 phnD2 phnE2 phnE3",
  "Phosphonate C\u2013P cleavage"   = "phnY phnZ",
  "Phosphoester hydrolysis"               = "phoA phoX psip1",
  "Arsenite / chromate efflux" = "acr3 chrA",
  "Siderophore uptake"         = "cirA exbD febB fepC fepD tolQ tonB",
  "ARTO complex"               = "ctaC2 ctaD2 ctaE2 g1536 g1898 g1899 g49546")
TR <- lapply(TR, function(s) strsplit(s, " ")[[1]])

# trait -> nutrient class; N is split by the Fe status of the waters where each
# strategy is enriched (Dore et al. 2023). Positional: mirrors names(TR).
TN <- setNames(c("N", "N", "N", "N", "N", "Nd", "Nd", rep("P", 5), rep("Fe", 2)), names(TR))
TNLAB <- c(P = "P", N = "N, Fe-replete", Nd = "N, Fe-deplete", Fe = "Fe")
NUT <- c("P", "N", "Nd", "Fe")

stopifnot(length(TR) == 14L, sum(lengths(TR)) == 63L, !anyDuplicated(unlist(TR)),
          identical(unname(TN[c("Nitrate uptake and reduction (incl. Mo cofactor)", "Phosphoester hydrolysis", "ARTO complex")]),
                    c("N", "P", "Fe")),
          all(unlist(TR) %in% ACC))

# trait abundance = mean over member genes, so a 12-gene operon and a 1-gene
# trait both read ~1.0 at single copy
TA <- sapply(TR, function(g) rowMeans(am[, g, drop = FALSE]))

ok <- rowSums(TA) > 0                              # composition undefined otherwise
MPs <- MPs[ok]; am <- am[MPs$samp_name, ]; presA <- presA[MPs$samp_name, ]; TA <- TA[ok, , drop = FALSE]

## ---- 4  composition and CLR ------------------------------------------------------
# Shares remove the "how much accessory content" axis and leave "which substrates
# the population is equipped for"; CLR makes euclidean distance on those shares
# meaningful (= Aitchison distance).
SH <- TA / rowSums(TA)
CL <- log(SH + 1e-4); CL <- CL - rowMeans(CL)
stopifnot(all(is.finite(CL)))

## ---- 5  bins along PC1 --------------------------------------------------------
Dc <- dist(CL)
hc <- hclust(Dc, method = "ward.D2")
MPs[, cl := cutree(hc, K)]

pcc <- prcomp(CL)
isl <- rowMeans(presA[, unlist(TR[TN == "P"]), drop = FALSE])   # P-island completeness
# prcomp's PC1 sign is arbitrary: anchor it so the P-island end is NEGATIVE and
# the Fe end positive, then order the bins along it.
pc1 <- as.numeric(pcc$x[, 1]) * -sign(cor(pcc$x[, 1], isl, method = "spearman"))
VAR <- round(100 * summary(pcc)$importance[2, 1:3], 1)

# bins are labelled along PC1, from the P-island end to the Fe end
UG <- data.table(cl = order(as.numeric(tapply(pc1, MPs$cl, mean))))
BINLAB <- c("Bin_P", "Bin_NP", "Bin_NFe+", "Bin_NFe-", "Bin_Fe")
stopifnot(length(BINLAB) == K)
UG[, grp := BINLAB[seq_len(.N)]]
MPs[, ugroup := UG$grp[match(cl, UG$cl)]]
MPs[, bin := factor(BINLAB[match(cl, UG$cl)], BINLAB)]
VIR <- setNames(c("#6A4C93", "#3A9B94", "#8AC926", "#D88BB3","#FF595E"), BINLAB)
# the bins must run from the P-island end to the Fe end
stopifnot(mean(isl[MPs$cl == UG$cl[1]]) > mean(isl[MPs$cl == UG$cl[K]]),
          mean(rowSums(SH[MPs$cl == UG$cl[K], names(TN)[TN == "Fe"], drop = FALSE])) >
            mean(rowSums(SH[MPs$cl == UG$cl[1], names(TN)[TN == "Fe"], drop = FALSE])))

## ---- 6  display order and outputs --------------------------------------------
ord <- unlist(lapply(NUT, function(nu) { tt <- names(TR)[TN == nu]; tt[order(-colMeans(SH)[tt])] }))
CM <- melt(as.data.table(cbind(as.data.table(SH), ugroup = as.character(MPs$ugroup)))[
             , lapply(.SD, mean), by = ugroup],
           id.vars = "ugroup", variable.name = "trait", value.name = "share")
CM[, `:=`(trait = factor(trait, ord), ugroup = factor(ugroup, UG$grp))]

SACC <- Reduce(function(x, y) merge(x, y, by = "short_name", all = TRUE), list(
  SM[, .(libraries_bridged = .N), by = short_name],
  meta[keep_fraction == FALSE, .(dropped_size_fraction = uniqueN(samp_name)), by = short_name],
  pass[, .(after_filters = .N), by = short_name],
  SM[samp_name %in% keep, .(after_replicate_draw = .N), by = short_name],
  MPs[, .(analysis_samples = .N), by = short_name]))
for (j in setdiff(names(SACC), "short_name")) set(SACC, which(is.na(SACC[[j]])), j, 0L)
SACC[, `:=`(dropped_biological_replicate = after_filters - after_replicate_draw,
           dropped_zero_composition = after_replicate_draw - analysis_samples)]
setcolorder(SACC, c("short_name", "libraries_bridged", "dropped_size_fraction", "after_filters",
                   "dropped_biological_replicate", "dropped_zero_composition", "analysis_samples"))
setorder(SACC, -analysis_samples, short_name)
fwrite(SACC[, !"after_replicate_draw"], file.path(OUT, "sample_accounting.csv"))
stopifnot(SACC[, sum(analysis_samples)] == nrow(MPs))

TD <- data.table(trait = names(TR), nutrient = TN[names(TR)], n_genes = lengths(TR),
                 genes = sapply(TR, paste, collapse = " "),
                 pct_detected = round(100 * colMeans(TA > 0), 1),
                 mean_abund = round(colMeans(TA), 3),
                 mean_share_pct = round(100 * colMeans(SH), 2))
fwrite(TD[order(nutrient, -mean_share_pct)], file.path(OUT, "trait_definitions.csv"))

ASG <- cbind(MPs[, .(samp_name, short_name, eventDate, lon, lat, depth, bin)],
             total_accessory_abund = round(rowSums(TA), 3), p_island_frac = round(isl, 3),
             PC1 = round(pc1, 2), PC2 = round(pcc$x[, 2], 2), PC3 = round(pcc$x[, 3], 2),
             round(as.data.table(100 * SH), 2))
fwrite(ASG, file.path(OUT, "bin_assignments.csv"))

# the composition itself: the 14 accessory trait SHARES that the clustering ran
# on, one row per sample, trait columns in the display order used everywhere else
SHR <- cbind(MPs[, .(samp_name, short_name, eventDate, lon, lat, depth,
                     norm_factor, bin, pc1 = round(pc1, 4))],
             as.data.table(round(SH[, ord, drop = FALSE], 6)))
stopifnot(nrow(SHR) == nrow(MPs), !anyDuplicated(SHR$samp_name),
          identical(names(SHR)[-(1:9)], ord),
          max(abs(rowSums(SHR[, ..ord]) - 1)) < 1e-5)
fwrite(SHR, file.path(OUT, "sample_trait_shares.csv"))

saveRDS(list(am = am, presA = presA, TA = TA, SH = SH, CL = CL, pcc = pcc, pc1 = pc1, isl = isl,
             VAR = VAR, MPs = MPs, CM = CM, UG = UG, VIR = VIR,
             TR = TR, TN = TN, TNLAB = TNLAB, NUT = NUT, ord = ord, K = K),
        file.path(OUT, "bins_core.rds"))

cat(sprintf("samples: %d (TARA libraries dropped on size fraction: %d; biological replicates dropped: %d)\n",
            nrow(MPs), n_tara_drop, n_rep_drop))
cat(sprintf("traits: %d accessory (%d genes)", length(TR), sum(lengths(TR))))
cat(sprintf("PC1-3 variance %%: %s\n", paste(VAR, collapse = " ")))
cat(sprintf("spearman(PC1, total accessory abundance) = %.3f\n", cor(pc1, rowSums(TA), method = "spearman")))
cat(sprintf("spearman(PC1, P-island completeness) = %.3f\n", cor(pc1, isl, method = "spearman")))
print(MPs[, .N, by = bin][order(bin)])

# 02_theta_stress.R
# Nutrient-stress angle (theta) for the same surface samples as the bins.
#
# Gene abundances are z-scored and ordinated on the medium- and high-severity
# stress genes. Each nutrient's reference direction is the circular mean of its
# genes' loading angles; a sample is assigned to the nearest reference, or
# called co-stressed when the two nearest references are within MIXED radians.
#
#   Rscript --vanilla 02_theta_stress.R
#
# Reads out/bins_core.rds; writes out/theta_classifications.csv,
# out/theta_gene_loadings.csv, out/theta_gene_definitions.csv,
# out/theta_genes_list.csv and out/theta_sample_gene_abundance.csv.

suppressPackageStartupMessages(library(data.table))

DATA <- "/Users/rmaher2/Library/CloudStorage/OneDrive-UCIrvine/Projects/Bio-GO-SHIP/nutrient_analysis"
OUT  <- "manuscript_code/out"

MIXED <- 0.35       # radians: co-stress when the two nearest references are this close
MINR  <- 0.1        # samples nearer the ordination origin than this are unassigned
SEV   <- c("medium", "high")

ad   <- function(a, b) { d <- abs(a - b) %% (2 * pi); pmin(d, 2 * pi - d) }
circ <- function(x) atan2(mean(sin(x)), mean(cos(x)))
deg  <- function(x) x * 180 / pi

B     <- readRDS(file.path(OUT, "bins_core.rds"))
am    <- B$am; MPs <- B$MPs
genes <- fread(file.path(DATA, "trait_analysis/pro_nutrient_genes_final.tsv"))[genus == "Prochlorococcus"]

## ---- 1  ordination of the stress genes --------------------------------------
mat <- scale(am)
mat <- mat[, apply(mat, 2, function(x) all(is.finite(x))), drop = FALSE]
sev <- unique(genes[, .(gene, nutrient, severity)])[gene %in% colnames(mat)][, .SD[1], by = gene]
mh  <- sev[severity %in% SEV, gene]
stopifnot(length(mh) > 0, all(mh %in% colnames(mat)))

pc <- prcomp(mat[, mh, drop = FALSE], center = TRUE, scale. = FALSE)
LD <- merge(data.table(gene = rownames(pc$rotation), PC1 = pc$rotation[, 1], PC2 = pc$rotation[, 2]),
            sev, by = "gene")
LD[, `:=`(theta = atan2(PC2, PC1), len = sqrt(PC1^2 + PC2^2))]

# reference direction per nutrient = circular mean of its genes' loading angles
REF <- sapply(c("P","N", "Fe"), function(n) circ(LD[nutrient == n, theta]))
stopifnot(!anyNA(REF))

## ---- 2  classification -------------------------------------------------------
S <- data.table(samp_name = rownames(pc$x), PC1 = pc$x[, 1], PC2 = pc$x[, 2])
S[, `:=`(theta = atan2(PC2, PC1), r = sqrt(PC1^2 + PC2^2))]
D <- sapply(names(REF), function(n) ad(S$theta, REF[n]))
o <- t(apply(D, 1, order))
S[, `:=`(top1 = names(REF)[o[, 1]], top2 = names(REF)[o[, 2]],
         d1 = D[cbind(seq_len(.N), o[, 1])], d2 = D[cbind(seq_len(.N), o[, 2])])]
# co-stress labels follow the cycle P -> N -> Fe -> P, independent of which is nearer
COSTRESS <- c("P/N" = "P/N", "N/P" = "P/N", "N/Fe" = "N/Fe", "Fe/N" = "N/Fe",
              "Fe/P" = "Fe/P", "P/Fe" = "Fe/P")
S[, class := fifelse(r < MINR, "unassigned",
                     fifelse(d2 - d1 < MIXED, unname(COSTRESS[paste0(top1, "/", top2)]), top1))]
S[, costress := grepl("/", class)]

S <- merge(S, MPs[, .(samp_name, short_name, lon, lat, depth, bin)], by = "samp_name")
stopifnot(nrow(S) == nrow(MPs), !anyNA(S$lon), !anyNA(S$lat))

## ---- 3  outputs ----------------------------------------------------------------
fwrite(S[, .(samp_name, short_name, lon, lat, depth, bin,
             PC1 = round(PC1, 3), PC2 = round(PC2, 3),
             theta_deg = round(deg(theta), 2), r = round(r, 3), class, costress,
             nearest = top1, second = top2,
             d1_deg = round(deg(d1), 2), d2_deg = round(deg(d2), 2),
             margin_deg = round(deg(d2 - d1), 2))], file.path(OUT, "theta_classifications.csv"))
fwrite(LD[order(nutrient, -len), .(gene, nutrient, severity, PC1 = round(PC1, 4), PC2 = round(PC2, 4),
                                   theta_deg = round(deg(theta), 2), loading_length = round(len, 4))],
       file.path(OUT, "theta_gene_loadings.csv"))

## ---- 4  source tables ------------------------------------------------------------
# (a) every gene in the Prochlorococcus panel with its stress type, flagged for
# whether it entered the ordination and why not when it did not. Genes carrying
# two CK clusters are collapsed to one row with both ids.
GD <- unique(genes[, .(gene, nutrient, severity)])[, .SD[1], by = gene]
GD <- merge(GD, genes[, .(ck_cluster = paste(sort(unique(ck_cluster)), collapse = ";"),
                          n_ck = uniqueN(ck_cluster)), by = gene], by = "gene")
GD[, in_theta := gene %chin% mh]
GD[, excluded_because := fifelse(in_theta, "",
     fifelse(!severity %chin% SEV, sprintf("%s severity", severity),
             "no usable coverage column"))]
GD <- merge(GD, LD[, .(gene, PC1 = round(PC1, 4), PC2 = round(PC2, 4),
                       theta_deg = round(deg(theta), 2),
                       loading_length = round(len, 4))], by = "gene", all.x = TRUE)
setorder(GD, nutrient, -in_theta, severity, gene)
stopifnot(nrow(GD) == uniqueN(genes$gene), GD[(in_theta), .N] == length(mh),
          GD[(in_theta), !anyNA(theta_deg)])
fwrite(GD[, .(gene, nutrient, severity, ck_cluster, n_ck, in_theta,
              excluded_because, PC1, PC2, theta_deg, loading_length)],
       file.path(OUT, "theta_gene_definitions.csv"))

# (b) the bare list of what went in: one row per gene, CK cluster and stress
# type only. Three genes carry two CK clusters, joined with a semicolon.
fwrite(GD[(in_theta), .(ck_cluster, gene, stress_type = nutrient)],
       file.path(OUT, "theta_genes_list.csv"))

# (c) the ordination's own input, one row per sample: brief metadata and the
# theta call, then one column per stress gene in COPIES PER GENOME (the
# SCCG-normalised values in am). The ordination z-scores these columns first;
# the unscaled values are the interpretable ones, so those are what is written.
GCOL <- GD[(in_theta), gene]                       # nutrient-grouped, as in (a)
MD   <- merge(S[, .(samp_name, theta_deg = round(deg(theta), 2), r = round(r, 3),
                    class, nearest = top1)],
              MPs[, .(samp_name, cruise = short_name, eventDate, lon, lat, depth, bin)],
              by = "samp_name")
setcolorder(MD, c("samp_name", "cruise", "eventDate", "lon", "lat", "depth",
                  "bin", "theta_deg", "r", "class", "nearest"))
SG <- cbind(MD, as.data.table(round(am[MD$samp_name, GCOL, drop = FALSE], 6)))
stopifnot(nrow(SG) == nrow(MPs), !anyDuplicated(SG$samp_name),
          identical(names(SG)[-(1:11)], GCOL))
fwrite(SG, file.path(OUT, "theta_sample_gene_abundance.csv"))
cat(sprintf("tables: %d genes in the panel (%d in theta) | %d samples x %d gene columns\n",
            nrow(GD), sum(GD$in_theta), nrow(SG), length(GCOL)))

cat(sprintf("%d samples x %d genes | ordination on %d %s-severity genes | PC1 %.1f%% PC2 %.1f%%\n",
            nrow(mat), ncol(mat), length(mh), paste(SEV, collapse = "+"),
            100 * summary(pc)$importance[2, 1], 100 * summary(pc)$importance[2, 2]))
cat("reference angles (deg):", paste(names(REF), round(deg(REF), 1), collapse = " | "), "\n")
print(S[, .N, by = class][order(-N)])
print(dcast(S[, .N, by = .(bin, class)], bin ~ class, value.var = "N", fill = 0))

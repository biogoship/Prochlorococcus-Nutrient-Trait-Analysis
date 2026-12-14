#!/usr/bin/env Rscript
#
# Cluster abundance from samtools-coverage files.
#
# USAGE
#   Rscript abundance_calculation_minimal.R <coverage_dir> <annotation_csv> <duplicates_tsv> <output_tsv> [min_coverage_pct=50]
#
# INPUTS
#   coverage_dir     Directory of *.coverage files (samtools coverage output; searched recursively).
#                    Column 1 = gene ID, column 6 = % bases covered, column 7 = mean depth.
#   annotation_csv   Annotation v3 CSV. Required columns: geneID, genus, clade,
#                    consensus_ck_cluster, pro_ck_sccg, syn_ck_sccg.
#   duplicates_tsv   Technical-replicate table. Required columns: samp_name, lib_id.
#                    Coverage files whose lib_id matches are pooled (mean depth summed per gene)
#                    under samp_name. Rows with samp_name "Undetermined" are ignored.
#   output_tsv       Path of the results file to write.
#   min_coverage_pct Optional. Genes with % bases covered below this are dropped (default 50).
#
# OUTPUT (output_tsv; one row per sample x genus x clade x cluster)
#   sample, genus, clade, consensus_ck_cluster,
#   abund       sum of gene mean depths in the cluster
#   norm_factor mean abund across the genus' single-copy core-gene (SCCG) clusters
#               (Prochlorococcus: pro_ck_sccg == "yes"; Synechococcus: syn_ck_sccg == "yes")
#   norm_abund  abund / norm_factor (NA if no norm_factor)

suppressPackageStartupMessages(library(dplyr))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("Usage: abundance_calculation_minimal.R <coverage_dir> <annotation_csv> <duplicates_tsv> <output_tsv> [min_coverage_pct]")
coverage_dir <- args[1]
annotation_csv <- args[2]
duplicates_tsv <- args[3]
output_tsv <- args[4]
min_cov_pct <- if (length(args) >= 5) as.numeric(args[5]) else 50

sccg_col <- c(Prochlorococcus = "pro_ck_sccg", Synechococcus = "syn_ck_sccg")

# Coverage file name -> library ID (strip barcodes and "_meta"/".coverage" suffixes).
lib_id <- function(x) {
  x <- sub("\\.coverage$", "", basename(x))
  x <- sub("-[ATGCatgc]{8}-[ATGCatgc]{8}$", "", x)
  sub("_meta$", "", x)
}

ann <- read.csv(annotation_csv, stringsAsFactors = FALSE)

dups <- read.delim(duplicates_tsv, stringsAsFactors = FALSE, check.names = FALSE)
dups <- dups[dups$samp_name != "Undetermined", ]
pool_map <- setNames(dups$samp_name, lib_id(paste0(dups$lib_id, ".coverage")))

files <- list.files(coverage_dir, pattern = "\\.coverage$", full.names = TRUE, recursive = TRUE)
if (length(files) == 0) stop("No .coverage files in ", coverage_dir)
files <- files[!duplicated(lib_id(files))]
sample_of <- ifelse(is.na(pool_map[lib_id(files)]), lib_id(files), pool_map[lib_id(files)])

results <- lapply(unique(sample_of), function(s) {
  cov <- bind_rows(lapply(files[sample_of == s], function(f) {
    d <- read.delim(f, comment.char = "", colClasses = c("character", rep("NULL", 4), "numeric", "numeric", "NULL", "NULL"))
    setNames(d[d[[2]] >= min_cov_pct, c(1, 3)], c("geneID", "meandepth"))
  }))
  df <- merge(summarize(group_by(cov, geneID), meandepth = sum(meandepth)), ann, by = "geneID")
  if (nrow(df) == 0) return(NULL)

  norm <- bind_rows(lapply(names(sccg_col), function(g) {
    sccg <- df[df$genus == g & df[[sccg_col[[g]]]] == "yes", ]
    data.frame(genus = g, norm_factor = if (nrow(sccg)) mean(tapply(sccg$meandepth, sccg$consensus_ck_cluster, sum)) else NA_real_)
  }))

  df %>%
    group_by(genus, clade, consensus_ck_cluster) %>%
    summarize(abund = sum(meandepth), .groups = "drop") %>%
    left_join(norm, by = "genus") %>%
    mutate(sample = s, norm_abund = ifelse(norm_factor > 0, abund / norm_factor, NA_real_)) %>%
    select(sample, genus, clade, consensus_ck_cluster, abund, norm_factor, norm_abund)
})

write.table(bind_rows(results), output_tsv, sep = "\t", row.names = FALSE, quote = FALSE)

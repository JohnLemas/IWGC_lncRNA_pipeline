#!/usr/bin/env Rscript
# parse_tpm_matrix.R
#
# Aggregates per-sample TPM values (read from each sample's StringTie -e quantification
# GTF) into a transcript x sample TPM matrix, restricted to the predicted lncRNA
# candidates, with summary columns (mean/max TPM, samples detected) and a per-tissue
# mean TPM table (grouped on metadata column 3). Plays the same role for TPM that
# parse_gffcompare_tracking.R plays for tissue/sample tracking.
#
# Metadata format (tab-separated, no header): col 1 = original sequencing facility
# read ID (unused - not the ID samples are renamed to), col 2 = sample_id (matches
# the renamed sample/folder names used throughout the rest of the pipeline),
# col 3 = tissue_type. Columns past 3 are ignored.
#
# Called as: singularity run rbio_tools.sif tpm -q <quant_dir> -c <candidates.gtf> \
#                -m <species_metadata.txt> -o <out_prefix>

# NOTE: rtracklayer is loaded FIRST on purpose. It pulls in IRanges/GenomicRanges,
# whose S4 generics (reduce, first, rename, slice, ...) mask their tidyverse namesakes
# if loaded later. Loading the tidyverse packages afterward, and namespacing purrr
# calls below, keeps purrr::reduce() from being hijacked.
suppressMessages({
  library(rtracklayer)
  library(optparse)
  library(dplyr)
  library(purrr)
  library(readr)
  library(tidyr)
  library(tibble)
})

option_list <- list(
  make_option(c("-q", "--quant_dir"), type = "character",
              help = "Directory containing <sample_id>/<sample_id>_quant.gtf subfolders (from stringtie -e)"),
  make_option(c("-c", "--candidates_gtf"), type = "character",
              help = "species_candidates.gtf from stringtie_merge.sb (defines which transcript_ids to keep)"),
  make_option(c("-m", "--metadata"), type = "character",
              help = "species_metadata.txt: col 1 = original sequencing ID (unused), col 2 = sample_id (matches renamed sample folders), col 3 = tissue_type"),
  make_option(c("-o", "--out_prefix"), type = "character",
              help = "Prefix for output files: <prefix>.matrix.tsv and, if tissue given, <prefix>.summary.tsv"),
  make_option("--allow_missing", action = "store_true", default = FALSE,
              help = "Only warn (instead of stopping) when candidate transcript_ids are absent from every quantification GTF; those rows are left NA rather than filled with 0.")
)
opt <- parse_args(OptionParser(option_list = option_list))

for (req in c("quant_dir", "candidates_gtf", "metadata", "out_prefix")) {
  if (is.null(opt[[req]])) stop("Missing required argument: --", req, call. = FALSE)
}

# ---- 1. transcript_ids to keep, from the lncRNA candidates GTF ----
gtf <- import(opt$candidates_gtf)
candidate_ids <- unique(na.omit(mcols(gtf)$transcript_id))
if (length(candidate_ids) == 0) {
  stop("No transcript_id values found in ", opt$candidates_gtf, " - check the file.", call. = FALSE)
}
cat("Loaded", length(candidate_ids), "candidate lncRNA transcript IDs from",
    basename(opt$candidates_gtf), "\n")

# ---- 2. sample IDs (+ tissue) from metadata ----
# Metadata format: col 1 = original sequencing facility read ID (unused - samples
# are renamed to column 2 at the start of the pipeline, so quant_dir subfolders
# are named after column 2, not column 1), col 2 = sample_id, col 3 = tissue type.
# Columns past 3 are ignored.
meta_lines <- read_lines(opt$metadata)
meta_lines <- meta_lines[nzchar(trimws(meta_lines))]
meta_split <- strsplit(meta_lines, "\t")

if (!all(lengths(meta_split) >= 3)) {
  stop("Expected at least 3 tab-separated columns in --metadata (orig_seq_id, ",
       "sample_id, tissue_type) - at least one line has fewer.", call. = FALSE)
}

sample_ids <- trimws(vapply(meta_split, `[`, character(1), 2))
tissue_map <- tibble(
  sample_id = sample_ids,
  tissue = trimws(vapply(meta_split, `[`, character(1), 3))
)

# ---- 3. read each sample's quantification GTF, keep only candidate transcripts ----
# NOTE: t_data.ctab (from -B) never has a TPM column - Ballgown tables only carry
# cov/FPKM. TPM only appears as a transcript-line attribute in StringTie's -o GTF
# output, so that's what we read here (produced alongside the ctab files by
# stringtie_quantify.sb at <quant_dir>/<sample_id>/<sample_id>_quant.gtf).
read_sample_tpm <- function(sample_id) {
  gtf_path <- file.path(opt$quant_dir, sample_id, paste0(sample_id, "_quant.gtf"))
  if (!file.exists(gtf_path)) {
    warning("No quantification GTF found for ", sample_id, " at ", gtf_path,
            ", skipping.", call. = FALSE)
    return(NULL)
  }
  gr <- import(gtf_path)
  if (!"TPM" %in% names(mcols(gr))) {
    warning("Quantification GTF for ", sample_id, " has no TPM attribute, skipping.",
            call. = FALSE)
    return(NULL)
  }
  as_tibble(as.data.frame(mcols(gr))) %>%
    filter(type == "transcript") %>%
    mutate(TPM = as.numeric(TPM)) %>%
    transmute(transcript_id = transcript_id, !!sample_id := TPM) %>%
    filter(transcript_id %in% candidate_ids) %>%
    distinct(transcript_id, .keep_all = TRUE)
}

sample_frames <- purrr::compact(purrr::map(sample_ids, read_sample_tpm))
if (length(sample_frames) == 0) {
  stop("No quantification GTFs were found - check --quant_dir and sample IDs in --metadata.",
       call. = FALSE)
}

# ---- 4. build the wide matrix: every candidate transcript_id x every sample found ----
wide <- purrr::reduce(sample_frames, dplyr::full_join, by = "transcript_id") %>%
  mutate(across(-transcript_id, ~ replace_na(.x, 0)))

# Guard: stringtie -e against the merged GTF reports EVERY transcript in that GTF
# (TPM 0 if unsupported), so a candidate ID that appears in no quant GTF at all is
# not "undetected" - it means --candidates_gtf and the GTF used for quantification
# come from different merges. Zero-filling these would silently report false zeros.
missing_ids <- setdiff(candidate_ids, wide$transcript_id)
if (length(missing_ids) > 0) {
  msg <- sprintf(
    paste0("%d of %d candidate transcript_ids (%.1f%%) are absent from every quantification GTF ",
           "(e.g. %s). --candidates_gtf and the GTF used for stringtie -e likely come from ",
           "different merges."),
    length(missing_ids), length(candidate_ids),
    100 * length(missing_ids) / length(candidate_ids),
    paste(head(sort(missing_ids), 5), collapse = ", "))
  if (isTRUE(opt$allow_missing)) {
    warning(msg, " Those rows are left NA.", call. = FALSE)
  } else {
    stop(msg, " Re-run with --allow_missing to override.", call. = FALSE)
  }
}
cat("Loaded quantification for", length(sample_frames), "of", length(sample_ids), "samples\n")

# right_join keeps every candidate; any ID missing from all quant GTFs stays NA
# (only reachable with --allow_missing) so mean/max/n_samples come out NA, not 0.
matrix <- wide %>%
  right_join(tibble(transcript_id = sort(candidate_ids)), by = "transcript_id")

sample_cols <- setdiff(names(matrix), "transcript_id")

matrix <- matrix %>%
  mutate(
    mean_TPM           = rowMeans(across(all_of(sample_cols))),
    max_TPM             = do.call(pmax, as.list(select(matrix, all_of(sample_cols)))),
    n_samples_detected = rowSums(across(all_of(sample_cols), ~ .x > 0))
  )

matrix_out <- paste0(opt$out_prefix, ".matrix.tsv")
write_tsv(matrix, matrix_out)
cat("Wrote per-sample TPM matrix:", matrix_out, "\n")

# ---- 5. per-tissue mean TPM, for joining into the final annotation table ----
present_samples <- intersect(sample_cols, tissue_map$sample_id)
tissues <- unique(tissue_map$tissue[tissue_map$sample_id %in% present_samples])

tissue_means <- purrr::map_dfc(tissues, function(t) {
  cols <- tissue_map$sample_id[tissue_map$tissue == t & tissue_map$sample_id %in% present_samples]
  tibble(!!paste0("mean_TPM_", t) := rowMeans(select(matrix, all_of(cols))))
})

summary <- bind_cols(
  select(matrix, transcript_id, mean_TPM, max_TPM, n_samples_detected),
  tissue_means
)

summary_out <- paste0(opt$out_prefix, ".summary.tsv")
write_tsv(summary, summary_out)
cat("Wrote per-tissue TPM summary:", summary_out, "\n")

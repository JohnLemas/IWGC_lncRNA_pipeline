#!/usr/bin/env Rscript
library(optparse)
library(seqinr)
library(LncFinder)
# ==========================================
# DEFINE EXPECTED COMMAND-LINE FLAGS
# ==========================================
option_list <- list(
  make_option(c("-i", "--fasta"), type = "character", default = NULL,
              help = "Path to the raw input candidate FASTA file", metavar = "character"),
  make_option(c("-o", "--out"), type = "character", default = NULL,
              help = "Path where the output results CSV should be saved", metavar = "character"),
  make_option(c("-p", "--cores"), type = "integer", default = 1,
              help = "Number of parallel CPU cores to use [default %default]", metavar = "integer"),
  make_option(c("-m", "--model"), type = "character", default = "wheat",
              help = paste0("Model: 'plant_ss' (retrained plant model with secondary structure; ",
                            "needs --model_dir or --model_url), 'wheat', 'human', 'mouse', or the ",
                            "path to a custom model .rds (then --freq is required) [default %default]"),
              metavar = "character"),
  make_option("--freq", type = "character", default = NULL,
              help = "Frequencies .rds matching a custom model (only with -m <path>)",
              metavar = "character"),
  make_option("--model_dir", type = "character", default = Sys.getenv("LNCFINDER_MODEL_DIR", ""),
              help = paste0("Directory holding Plant_model_SS_final.rds and frequencies_SS_final.rds ",
                            "for -m plant_ss [default: $LNCFINDER_MODEL_DIR]"),
              metavar = "character"),
  make_option("--model_url", type = "character", default = Sys.getenv("LNCFINDER_MODEL_URL", ""),
              help = paste0("Base URL to download the two plant_ss files from when they are missing ",
                            "from --model_dir (saved into --model_dir) [default: $LNCFINDER_MODEL_URL]"),
              metavar = "character")
)
opt <- parse_args(OptionParser(option_list = option_list))
if (is.null(opt$fasta) || is.null(opt$out)) {
  stop("CRITICAL ERROR: Both flags -i/--fasta and -o/--out must be provided.\n", call. = FALSE)
}

# ==========================================
# RESOLVE MODEL
# ==========================================
model_arg <- opt$model
model_key <- tolower(model_arg)

if (model_key %in% c("wheat", "human", "mouse")) {
  model_label <- model_key
  freq_file   <- model_key
  svm_mod     <- model_key

} else if (model_key == "plant_ss") {
  model_label <- "plant_ss"
  if (!nzchar(opt$model_dir))
    stop(paste0("CRITICAL ERROR: -m plant_ss needs --model_dir (a directory to read from, and to ",
                "download into if --model_url is given).\n"), call. = FALSE)
  if (!dir.exists(opt$model_dir)) dir.create(opt$model_dir, recursive = TRUE)
  need <- c("Plant_model_SS_final.rds", "frequencies_SS_final.rds")
  paths <- file.path(opt$model_dir, need)
  missing <- !file.exists(paths)
  if (any(missing)) {
    if (!nzchar(opt$model_url))
      stop(sprintf(paste0("CRITICAL ERROR: %s not found in %s and no --model_url given.\n"),
                   paste(need[missing], collapse = ", "), opt$model_dir), call. = FALSE)
    for (k in which(missing)) {
      url <- paste0(sub("/+$", "", opt$model_url), "/", need[k])
      cat(sprintf(">>> Downloading %s\n", url))
      ok <- tryCatch({
        download.file(url, paths[k], mode = "wb", quiet = TRUE)
        # confirm it is a readable RDS (guards against HTML error pages / LFS pointer files)
        invisible(readRDS(paths[k])); TRUE
      }, error = function(e) { message("    failed: ", conditionMessage(e)); FALSE },
         warning = function(w) { message("    failed: ", conditionMessage(w)); FALSE })
      if (!ok) {
        if (file.exists(paths[k])) file.remove(paths[k])
        stop(sprintf("CRITICAL ERROR: could not download a valid RDS from %s\n", url), call. = FALSE)
      }
    }
  }
  svm_mod   <- readRDS(paths[1])
  freq_file <- readRDS(paths[2])

} else {
  if (!file.exists(model_arg))
    stop(sprintf("CRITICAL ERROR: '%s' is not plant_ss/wheat/human/mouse or an existing .rds file.\n",
                 model_arg), call. = FALSE)
  if (is.null(opt$freq) || !file.exists(opt$freq))
    stop("CRITICAL ERROR: a custom model needs --freq pointing to its frequencies .rds.\n", call. = FALSE)
  model_label <- model_arg
  svm_mod     <- readRDS(model_arg)
  freq_file   <- readRDS(opt$freq)
}

# Ensure output directory exists
output_dir <- dirname(opt$out)
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# ==========================================
# STEP 1: LOAD & FILTER FASTA IN R
# ==========================================
cat(">>> [Step 1] Loading and filtering FASTA dataset in memory...\n")
raw_fasta <- read.fasta(opt$fasta, seqtype = "DNA", as.string = TRUE)

seq_lengths <- sapply(raw_fasta, nchar)
filtered_fasta <- raw_fasta[seq_lengths >= 200 & seq_lengths <= 5000]

cat(sprintf(">>> Filtered out %d outlier sequences. Processing %d valid candidates.\n",
            length(raw_fasta) - length(filtered_fasta), length(filtered_fasta)))

if (length(filtered_fasta) == 0) {
  stop("CRITICAL ERROR: No sequences survived the length filter (200-5000 nt).\n", call. = FALSE)
}

filtered_fasta_path <- file.path(output_dir, "filtered_candidates.fasta")
write.fasta(
  sequences = filtered_fasta,
  names     = names(filtered_fasta),
  file.out  = filtered_fasta_path
)

# ==========================================
# STEP 2: RUN NATIVE RNAFOLD VIA LNCFINDER
# ==========================================
cat(">>> [Step 2] Calling run_RNAfold() natively on filtered sequences...\n")

SS_Raw <- run_RNAfold(
  Sequences      = filtered_fasta,
  RNAfold.path   = "RNAfold",
  parallel.cores = opt$cores
)

# IMPORTANT: do NOT wrap this in as.data.frame() or combine pieces with c().
# run_RNAfold() returns a 3-row data.frame (sequence / structure / MFE) with one
# column per sequence; lnc_finder(format = "SS") expects exactly that structure.
cat(sprintf(">>> Successfully folded %d sequences with RNAfold.\n", ncol(SS_Raw)))

# ==========================================
# STEP 3: RUN LNCFINDER SVM PREDICTION
# ==========================================
cat(sprintf(">>> [Step 3] Running LncFinder SVM model using selected model profile: '%s'...\n", model_label))

results <- lnc_finder(
  Sequences        = SS_Raw,
  SS.features      = TRUE,
  format           = "SS",
  frequencies.file = freq_file,
  svm.model        = svm_mod,
  parallel.cores   = opt$cores
)

# ==========================================
# SAVE RESULTS
# ==========================================
results$Sequence_ID <- rownames(results)
results <- results[, c("Sequence_ID", setdiff(colnames(results), "Sequence_ID"))]
write.csv(results, opt$out, row.names = FALSE)
cat(">>> Success! Results saved to:\n\t", opt$out, "\n")
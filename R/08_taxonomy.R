# =============================================================================
# 08_taxonomy.R — taxonomy with PR2 v5.0.0 (dada2 naive Bayes classifier)
#
# Low-memory version for an 8 GB laptop:
#   - reference reduced to Eukaryota only, classified down to FAMILY
#     (the analysis groups ASVs at phylum/class/family level; species names
#      from ~130 bp V9 reads are not reliable anyway)
#   - ASVs classified in chunks of 500, each saved to disk (resumable)
# =============================================================================

library(here)
library(tidyverse)
library(dada2)
library(Biostrings)

rds_dir <- here("output", "rds")
ref_dir <- here("data", "reference")                        # not tracked by git
tax_dir <- file.path(rds_dir, "taxonomy_chunks_family")
dir.create(ref_dir, showWarnings = FALSE)
dir.create(tax_dir, showWarnings = FALSE)

# --- 1. Download PR2 v5.0.0 (dada2 format), once -------------------------------------
ref_file <- file.path(ref_dir, "pr2_version_5.0.0_SSU_dada2.fasta.gz")
if (!file.exists(ref_file)) {
  options(timeout = 3600)
  download.file("https://github.com/pr2database/pr2database/releases/download/v5.0.0/pr2_version_5.0.0_SSU_dada2.fasta.gz",
                ref_file, mode = "wb")
}
cat("PR2 file size:", round(file.size(ref_file) / 1e6, 1), "MB\n")

# --- 2. Build a smaller reference: Eukaryota only, down to family (once) -----------
small_ref <- file.path(ref_dir, "pr2_v5.0.0_dada2_euk_family.fasta.gz")

if (!file.exists(small_ref)) {
  ref  <- readDNAStringSet(ref_file)
  lev  <- str_split(names(ref), ";") %>% map(~ .x[.x != ""])       # taxonomy levels per sequence
  keep <- map_lgl(lev, ~ .x[1] == "Eukaryota")
  names(ref) <- map_chr(lev, ~ paste0(paste(head(.x, 7), collapse = ";"), ";"))  # down to family
  ref  <- ref[keep]
  writeXStringSet(ref, small_ref, compress = TRUE)
  cat("Reference sequences kept:", length(ref), "\n")
  rm(ref, lev, keep); invisible(gc())
}

pr2_levels <- c("Domain", "Supergroup", "Division", "Subdivision",
                "Class", "Order", "Family")                        # 7 levels, down to family

# --- 3. Safety check: stop before memory runs out --------------------------------------
n_fam <- n_distinct(fasta.index(small_ref)$desc)                  # reads headers only
cat("Distinct families in reference:", n_fam, "\n")
if (n_fam > 9000) stop("Too many families for this laptop's memory. Stopping safely.")

# --- 4. Classify ASVs in chunks of 500 --------------------------------------------------
seqtab.nochim <- readRDS(file.path(rds_dir, "seqtab_nochim.rds"))
seqs   <- getSequences(seqtab.nochim)
chunks <- split(seqs, ceiling(seq_along(seqs) / 500))
cat("ASVs to classify:", length(seqs), "in", length(chunks), "chunks\n")

set.seed(100)
for (k in seq_along(chunks)) {
  f <- file.path(tax_dir, sprintf("chunk_%02d.rds", k))
  if (file.exists(f)) next                                       # already done
  t0 <- Sys.time()
  tx <- assignTaxonomy(chunks[[k]], small_ref, taxLevels = pr2_levels,
                       minBoot = 50, multithread = TRUE)
  saveRDS(tx, f)
  message(sprintf("Chunk %d/%d done, %.1f min", k, length(chunks),
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  rm(tx); invisible(gc())
}

# --- 5. Combine the chunks ------------------------------------------------------------------
taxa <- do.call(rbind, map(file.path(tax_dir, sprintf("chunk_%02d.rds", seq_along(chunks))), readRDS))
stopifnot(identical(rownames(taxa), seqs))                        # same order as the ASV table
saveRDS(taxa, file.path(rds_dir, "taxa_pr2_family.rds"))

# --- 6. First look ----------------------------------------------------------------------------
tax_tbl <- as_tibble(taxa, rownames = "sequence") %>%
  mutate(reads = colSums(seqtab.nochim)[sequence])

# How deep did classification go? (share of ASVs named at each level)
tax_tbl %>%
  summarise(across(all_of(pr2_levels), ~ round(100 * mean(!is.na(.x)), 1))) %>%
  print()

# Main groups by reads
tax_tbl %>%
  group_by(Supergroup, Division) %>%
  summarise(ASVs = n(), reads = sum(reads), .groups = "drop") %>%
  arrange(desc(reads)) %>%
  print(n = 25)
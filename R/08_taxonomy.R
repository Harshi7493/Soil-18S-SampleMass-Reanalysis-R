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








# =============================================================================
# 08b_domain_check.R — confirm the Domain of each ASV (Eukaryota / Bacteria / Archaea)
# Full PR2 (all domains) but only down to Division: few labels, low memory.
# =============================================================================

library(here)
library(tidyverse)
library(dada2)
library(Biostrings)

rds_dir <- here("output", "rds")
ref_dir <- here("data", "reference")
dom_dir <- file.path(rds_dir, "taxonomy_chunks_domain")
dir.create(dom_dir, showWarnings = FALSE)

ref_file <- file.path(ref_dir, "pr2_version_5.0.0_SSU_dada2.fasta.gz")
dom_ref  <- file.path(ref_dir, "pr2_v5.0.0_dada2_all_division.fasta.gz")

# --- 1. Build the all-domain reference, down to Division (once) -------------------
if (!file.exists(dom_ref)) {
  ref <- readDNAStringSet(ref_file)
  lev <- str_split(names(ref), ";") %>% map(~ .x[.x != ""])
  print(table(map_chr(lev, 1)))                                   # sequences per Domain
  names(ref) <- map_chr(lev, ~ paste0(paste(head(.x, 3), collapse = ";"), ";"))
  writeXStringSet(ref, dom_ref, compress = TRUE)
  rm(ref, lev); invisible(gc())
}
cat("Distinct labels in reference:", n_distinct(fasta.index(dom_ref)$desc), "\n")

# --- 2. Classify in chunks of 500 --------------------------------------------------------
seqtab.nochim <- readRDS(file.path(rds_dir, "seqtab_nochim.rds"))
seqs   <- getSequences(seqtab.nochim)
chunks <- split(seqs, ceiling(seq_along(seqs) / 500))

set.seed(100)
for (k in seq_along(chunks)) {
  f <- file.path(dom_dir, sprintf("chunk_%02d.rds", k))
  if (file.exists(f)) next
  t0 <- Sys.time()
  tx <- assignTaxonomy(chunks[[k]], dom_ref, taxLevels = c("Domain", "Supergroup", "Division"),
                       minBoot = 50, multithread = TRUE)
  saveRDS(tx, f)
  message(sprintf("Chunk %d/%d done, %.1f min", k, length(chunks),
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  rm(tx); invisible(gc())
}

dom <- do.call(rbind, map(file.path(dom_dir, sprintf("chunk_%02d.rds", seq_along(chunks))), readRDS))
stopifnot(identical(rownames(dom), seqs))
saveRDS(dom, file.path(rds_dir, "taxa_pr2_domain.rds"))

# --- 3. Compare with the family-level result ------------------------------------------
taxa <- readRDS(file.path(rds_dir, "taxa_pr2_family.rds"))

check <- tibble(domain     = dom[, "Domain"],
                euk_named  = !is.na(taxa[, "Supergroup"]),        # named in Step 14?
                reads      = colSums(seqtab.nochim)) %>%
  group_by(domain, euk_named) %>%
  summarise(ASVs = n(), reads = sum(reads), .groups = "drop") %>%
  mutate(pct_reads = round(100 * reads / sum(reads), 1))

write_tsv(check, here("output", "tables", "08b_domain_check.tsv"))
print(check)

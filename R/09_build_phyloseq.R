# =============================================================================
# 09_build_phyloseq.R — final eukaryote ASV dataset as a phyloseq object
#
# Keep an ASV only if:
#   1. full-PR2 domain check (08b) says "Eukaryota"
#   2. family-level PR2 (08) assigns at least a Supergroup
#   3. it is not a land plant (Division Streptophyta), as in the paper
# =============================================================================

library(here)
library(tidyverse)
library(phyloseq)
library(Biostrings)

rds_dir <- here("output", "rds")
samples <- read_tsv(here("data", "metadata", "samples.tsv"), show_col_types = FALSE)

seqtab <- readRDS(file.path(rds_dir, "seqtab_nochim.rds"))
taxa   <- readRDS(file.path(rds_dir, "taxa_pr2_family.rds"))
dom    <- readRDS(file.path(rds_dir, "taxa_pr2_domain.rds"))
stopifnot(identical(colnames(seqtab), rownames(taxa)),
          identical(rownames(taxa), rownames(dom)))

# --- 1. Apply the filter rules and record how much each removes ----------------------
is_euk   <- dom[, "Domain"] %in% "Eukaryota"
is_named <- !is.na(taxa[, "Supergroup"])
is_plant <- taxa[, "Division"] %in% "Streptophyta"
keep     <- is_euk & is_named & !is_plant

reads <- colSums(seqtab)
filter_log <- tibble(
  step  = c("All ASVs (chimera-free)", "Domain = Eukaryota", "+ Supergroup assigned", "+ not Streptophyta (final)"),
  ASVs  = c(length(reads), sum(is_euk), sum(is_euk & is_named), sum(keep)),
  reads = c(sum(reads), sum(reads[is_euk]), sum(reads[is_euk & is_named]), sum(reads[keep]))
) %>% mutate(pct_reads = round(100 * reads / sum(seqtab), 1))
write_tsv(filter_log, here("output", "tables", "09_filter_log.tsv"))
print(filter_log)

# --- 2. Build the phyloseq object --------------------------------------------------------
sd <- samples %>% column_to_rownames("sample_alias") %>% as.data.frame()
stopifnot(all(rownames(seqtab) %in% rownames(sd)))

ps <- phyloseq(otu_table(seqtab[, keep], taxa_are_rows = FALSE),
               tax_table(taxa[keep, ]),
               sample_data(sd[rownames(seqtab), ]))

# Attach the sequences, named exactly like the taxa (the sequences themselves)
dna <- DNAStringSet(taxa_names(ps))
names(dna) <- taxa_names(ps)
ps <- merge_phyloseq(ps, dna)

taxa_names(ps) <- paste0("ASV", seq_len(ntaxa(ps)))          # short names; sequences kept in refseq          # short names; sequences kept in refseq
saveRDS(ps, file.path(rds_dir, "ps_euk.rds"))
print(ps)

# --- 3. Plain-text copies for GitHub ---------------------------------------------------------
write_tsv(as_tibble(as.data.frame(otu_table(ps)), rownames = "sample_alias"),
          here("output", "tables", "09_asv_counts_euk.tsv"))
write_tsv(as_tibble(as.data.frame(tax_table(ps)), rownames = "ASV") %>%
            mutate(sequence = as.character(refseq(ps))),
          here("output", "tables", "09_asv_taxonomy_euk.tsv"))

# --- 4. Quick look ------------------------------------------------------------------------------
cat("\nEukaryote reads per sample:\n"); print(summary(sample_sums(ps)))

as_tibble(as.data.frame(tax_table(ps))) %>%
  mutate(reads = taxa_sums(ps)) %>%
  group_by(Supergroup, Division) %>%
  summarise(ASVs = n(), reads = sum(reads), .groups = "drop") %>%
  arrange(desc(reads)) %>% print(n = 20)
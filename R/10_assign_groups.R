# =============================================================================
# 10_assign_groups.R — assign the paper's taxonomic/body-size groups
# Rules translated from the authors' script (docs/wp6a_sample_sizes_18s_analysis.R)
# Adaptation: Annelida genus from a separate annelid-only PR2 classification,
#             because the main taxonomy (08) stops at family.
# =============================================================================

library(here)
library(tidyverse)
library(phyloseq)
library(dada2)
library(Biostrings)

rds_dir <- here("output", "rds")
ref_dir <- here("data", "reference")
ps <- readRDS(file.path(rds_dir, "ps_euk.rds"))

# --- 1. Annelida: classify down to genus against an annelid-only reference -------------
ref_file <- file.path(ref_dir, "pr2_version_5.0.0_SSU_dada2.fasta.gz")
ann_ref  <- file.path(ref_dir, "pr2_v5.0.0_dada2_annelida.fasta.gz")

if (!file.exists(ann_ref)) {
  ref    <- readDNAStringSet(ref_file)
  is_ann <- str_split_fixed(names(ref), ";", 10)[, 5] == "Annelida"   # Class level
  stopifnot(sum(is_ann) > 0)
  writeXStringSet(ref[is_ann], ann_ref, compress = TRUE)
  cat("Annelida reference sequences:", sum(is_ann), "\n")
  rm(ref, is_ann); invisible(gc())
}

tax <- as.data.frame(tax_table(ps), stringsAsFactors = FALSE)
ann_asvs <- rownames(tax)[tax$Class %in% "Annelida"]
cat("Annelid ASVs to classify to genus:", length(ann_asvs), "\n")

set.seed(100)
ann_tax <- assignTaxonomy(as.character(refseq(ps)[ann_asvs]), ann_ref,
                          taxLevels = c("Domain", "Supergroup", "Division", "Subdivision",
                                        "Class", "Order", "Family", "Genus", "Species"),
                          minBoot = 50, multithread = TRUE)

ann_genus <- tibble(ASV = ann_asvs, Genus = ann_tax[, "Genus"],
                    reads = taxa_sums(ps)[ann_asvs])
print(ann_genus %>% group_by(Genus) %>% summarise(ASVs = n(), reads = sum(reads)) %>% arrange(desc(reads)))
write_tsv(ann_genus, here("output", "tables", "10_annelida_genus.tsv"))

tax$Genus <- NA_character_
tax[ann_asvs, "Genus"] <- ann_genus$Genus

# --- 2. Authors' grouping rules ----------------------------------------------------------
tx <- tax
tx[is.na(tx)] <- "unidentified"
tx[] <- lapply(tx, function(x) gsub("(_X+)", "", x))           # remove _X, _XX ...
tx$Group <- "unidentified"

# 1. Fungi
fungi_classes <- c("Ascomycota", "Basidiomycota", "Mucoromycota", "Chytridiomycota",
                   "Zoopagomycota", "Neocallimastigomycota", "Opisthosporidia")
fungi_idx <- tx$Class %in% fungi_classes | tx$Subdivision == "Fungi"
tx$Group[fungi_idx] <- paste0("Fungi_", tx$Class[fungi_idx])

# 2. Algae
algae_classes <- c("Chlorophyceae", "Trebouxiophyceae", "Bangiophyceae", "Rhodophyceae",
                   "Bacillariophyceae", "Xanthophyceae", "Chrysophyceae", "Mediophyceae",
                   "Dinophyceae", "Euglenida")
tx$Group[tx$Class %in% algae_classes] <- "Algae"

# 3-4. Bacteria, Archaea, Plants: already removed in 09_build_phyloseq.R

# 5. Metazoa (not Arthropoda): Class name
metazoa_classes <- c("Annelida", "Mollusca", "Nematoda", "Rotifera",
                     "Tardigrada", "Platyhelminthes", "Craniata")
idx <- tx$Class %in% metazoa_classes
tx$Group[idx] <- tx$Class[idx]

# 5.1 Annelida: Enchytraeus / Buchholzia -> Enchytraeidae; everything else -> Lumbricidae&others
annelida_idx <- tx$Class == "Annelida"
small_idx    <- annelida_idx & tx$Genus %in% c("Enchytraeus", "Buchholzia")
tx$Group[small_idx]                 <- "Annelida_Enchytraeidae"
tx$Group[annelida_idx & !small_idx] <- "Annelida_Lumbricidae&others"

# 6. Arthropoda: Family name
arth_idx <- tx$Class == "Arthropoda"
tx$Group[arth_idx] <- ifelse(tx$Family[arth_idx] %in% c("", "unidentified"),
                             "Arthropoda_unidentified",
                             paste0("Arthropoda_", tx$Family[arth_idx]))

# 7. Protists
protozoa_supergroups <- c("Amoebozoa", "TSAR", "Haptista", "Excavata")
protozoa_divisions   <- c("Rhizaria", "Alveolata", "Discoba", "Apusomonada", "Hemimastigophora")
protozoa_idx <- tx$Supergroup %in% protozoa_supergroups &
  !(tx$Division %in% c("Fungi", "Streptophyta", "Metazoa"))
oomycota_idx <- tx$Class == "Peronosporomycetes" |
  tx$Order %in% c("Peronosporomycetes", "Peronosporales", "Saprolegniales") |
  tx$Family %in% c("Peronosporales", "Saprolegniales")

idx <- protozoa_idx & tx$Division %in% protozoa_divisions
tx$Group[idx] <- paste0("Protists_", tx$Division[idx])                      # 7.1
tx$Group[tx$Supergroup == "Amoebozoa"] <- "Protists_Amoebozoa"              # 7.2
tx$Group[tx$Division == "Centroplasthelida"] <- "Protists_Haptista"         # 7.3
tx$Group[tx$Division == "Stramenopiles" & !(tx$Class %in% algae_classes) &
           !oomycota_idx] <- "Protists_Stramenopiles"                        # 7.4
tx$Group[tx$Division == "Stramenopiles" & oomycota_idx] <- "Protists_Oomycota"  # 7.5
left_idx <- protozoa_idx & tx$Group == "unidentified"                        # 7.6
tx$Group[left_idx & tx$Division != "unidentified"] <-
  paste0("Protists_Other_", tx$Division[left_idx & tx$Division != "unidentified"])
tx$Group[left_idx & tx$Division == "unidentified"] <- "Protists_unidentified"

# --- 3. Put the groups into the phyloseq object --------------------------------------------
tt <- as.matrix(cbind(as.data.frame(tax_table(ps)), Genus = tax$Genus, Group = tx$Group))
tax_table(ps) <- tax_table(tt)
saveRDS(ps, file.path(rds_dir, "ps_euk_groups.rds"))

# --- 4. body_size_info.csv from the authors' results file --------------------------------
authors <- read_csv(here("data", "metadata", "authors_richness_glm_results.csv"), show_col_types = FALSE)
body_size_info <- authors %>% select(Group, SizeRange_um, AvgSize_um, SizeRank, meta_grp, Notes)
write_csv(body_size_info, here("data", "metadata", "body_size_info.csv"))

# --- 5. Groups in the paper's 40 samples ----------------------------------------------------
ps40 <- prune_samples(sample_data(ps)$in_paper == TRUE, ps)
grp_summary <- tibble(Group = tx$Group, reads40 = taxa_sums(ps40)) %>%
  group_by(Group) %>%
  summarise(ASVs = sum(reads40 > 0), reads = sum(reads40), .groups = "drop") %>%
  left_join(select(body_size_info, Group, AvgSize_um, meta_grp), by = "Group") %>%
  arrange(meta_grp, desc(reads))
write_tsv(grp_summary, here("output", "tables", "10_group_summary.tsv"))
print(grp_summary, n = 50)
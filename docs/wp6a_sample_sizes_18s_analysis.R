# the code for "Sample size shapes metabarcoding-driven biodiversity assessments across body sizes in soil"
# WANG LU
# contact lu.wang@ufz.de if you have any questions

library(dada2)
library(phyloseq); packageVersion("phyloseq")
library(ggplot2); packageVersion("ggplot2")
library(tidyverse)
library(microbiome)
library(vegan)
library(ggeffects)
library(parameters)
library(sjPlot)
library(ComplexHeatmap)
library(DHARMa)


## EMP 18S primers
setwd("~/Documents/DataAnalysis/wp6a_sample_sizes_18s/output")

# 01 data input and clean ####
# metadata input
metadata <- read.table("metadata.txt",header = TRUE, sep = "\t")
head(metadata)

ps.metadata <-sample_data(metadata)
rownames(ps.metadata) <- metadata$sample.id
phyloseq::sample_names(ps.metadata)

# asv table input
asv <- read.csv("seqtab.nochim.18s.csv",row.names = 1, header = TRUE, check.names = FALSE)
head(asv)

ps.otu <- otu_table(asv, taxa_are_rows = FALSE)
phyloseq::sample_names(ps.otu)

# taxonomy table input
# PR2 database is being used
# taxa table clean
taxa.pr2 <- read.csv("taxa_pr2.csv", row.names = 1, header = TRUE, check.names = FALSE)
taxa.pr2[is.na(taxa.pr2)] <- "unidentified"

# remove _X and _XX
taxa.pr2[] <- lapply(taxa.pr2, function(x) gsub("(_X+)", "", x))
taxa.pr2$Group <- "unidentified"
# add a new column called Group to the tax table
# then this group is used for the further group analyses

# # 1. Fungi
# fungi_classes <- c("Ascomycota", "Basidiomycota", "Mucoromycota", "Chytridiomycota",
#                    "Zoopagomycota", "Neocallimastigomycota", "Opisthosporidia")
# fungi_idx <- taxa.pr2$Class %in% fungi_classes | taxa.pr2$Subdivision == "Fungi"
# taxa.pr2$Group[fungi_idx] <- paste0("Fungi_", taxa.pr2$Class[fungi_idx])
# 
# # 2. Algae
# algae_classes <- c("Chlorophyceae", "Trebouxiophyceae", "Bangiophyceae", "Rhodophyceae",
#                    "Bacillariophyceae", "Xanthophyceae", "Chrysophyceae", "Mediophyceae",
#                    "Dinophyceae", "Euglenida")
# taxa.pr2$Group[taxa.pr2$Class %in% algae_classes] <- "Algae"
# 
# # 3. Bacteria & Archaea
# taxa.pr2$Group[taxa.pr2$Domain == "Bacteria"] <- "Bacteria"
# taxa.pr2$Group[taxa.pr2$Domain == "Archaea"] <- "Archaea"
# 
# # 4. Plants
# taxa.pr2$Group[taxa.pr2$Class %in% c("Embryophyceae", "Embryophyceae:mito")] <- "Plants"
# 
# # 5. Metazoa (not Arthropoda) use Class names
# metazoa_classes <- c("Annelida", "Mollusca", "Nematoda", "Rotifera",
#                      "Tardigrada", "Platyhelminthes", "Craniata")
# taxa.pr2$Group[taxa.pr2$Class %in% metazoa_classes] <- taxa.pr2$Class[taxa.pr2$Class %in% metazoa_classes]
# 
# # 6. Arthropoda (add Family info)
# arthropoda_idx <- taxa.pr2$Class == "Arthropoda"
# taxa.pr2$Group[arthropoda_idx & taxa.pr2$Family != "" & !is.na(taxa.pr2$Family)] <-
#   paste0("Arthropoda_", taxa.pr2$Family[arthropoda_idx & taxa.pr2$Family != "" & !is.na(taxa.pr2$Family)])
# taxa.pr2$Group[arthropoda_idx & (taxa.pr2$Family == "" | is.na(taxa.pr2$Family))] <- "Arthropoda_unidentified"
# 
# # 7. Protozoa（based on Division）
# protozoa_supergroups <- c("Amoebozoa", "TSAR", "Haptista", "Excavata")
# protozoa_divisions <- c("Rhizaria", "Alveolata", "Discoba", "Amoebozoa", "Apusomonada", "Hemimastigophora")
# amoebozoa_subdivisions <- c("Discosea", "Evosea", "Tubulinea", "Centroplasthelida")
# 
# protozoa_idx <- taxa.pr2$Supergroup %in% protozoa_supergroups & !(taxa.pr2$Domain %in% c("Bacteria", "Archaea"))
# 
# # 7.1 
# taxa.pr2$Group[protozoa_idx & taxa.pr2$Division %in% protozoa_divisions] <-
#   paste0("Protozoa_", taxa.pr2$Division[protozoa_idx & taxa.pr2$Division %in% protozoa_divisions])
# # 7.2 
# taxa.pr2$Group[protozoa_idx & taxa.pr2$Division %in% amoebozoa_subdivisions] <- "Protozoa_Amoebozoa"
# # 7.3 
# taxa.pr2$Group[protozoa_idx & taxa.pr2$Division == "Stramenopiles" & !(taxa.pr2$Class %in% algae_classes)] <- "Protozoa_Stramenopiles"
# # 7.4 
# left_idx <- protozoa_idx & !(taxa.pr2$Division %in% c(protozoa_divisions, amoebozoa_subdivisions, "Stramenopiles"))
# taxa.pr2$Group[left_idx & taxa.pr2$Division != "unidentified" & taxa.pr2$Division != ""] <-
#   paste0("Protozoa_Other_", taxa.pr2$Division[left_idx & taxa.pr2$Division != "unidentified" & taxa.pr2$Division != ""])
# taxa.pr2$Group[left_idx & (taxa.pr2$Division == "unidentified" | taxa.pr2$Division == "")] <- "Protozoa_unidentified"

# 1. Fungi
fungi_classes <- c("Ascomycota", "Basidiomycota", "Mucoromycota", "Chytridiomycota",
                   "Zoopagomycota", "Neocallimastigomycota", "Opisthosporidia")
fungi_idx <- taxa.pr2$Class %in% fungi_classes | taxa.pr2$Subdivision == "Fungi"
taxa.pr2$Group[fungi_idx] <- paste0("Fungi_", taxa.pr2$Class[fungi_idx])

# 2. Algae
algae_classes <- c("Chlorophyceae", "Trebouxiophyceae", "Bangiophyceae", "Rhodophyceae",
                   "Bacillariophyceae", "Xanthophyceae", "Chrysophyceae", "Mediophyceae",
                   "Dinophyceae", "Euglenida")
taxa.pr2$Group[taxa.pr2$Class %in% algae_classes] <- "Algae"

# 3. Bacteria & Archaea
taxa.pr2$Group[taxa.pr2$Domain == "Bacteria"] <- "Bacteria"
taxa.pr2$Group[taxa.pr2$Domain == "Archaea"] <- "Archaea"

# 4. Plants
taxa.pr2$Group[taxa.pr2$Class %in% c("Embryophyceae", "Embryophyceae:mito")] <- "Plants"

# 5. Metazoa (not Arthropoda) use Class names
metazoa_classes <- c("Annelida", "Mollusca", "Nematoda", "Rotifera",
                     "Tardigrada", "Platyhelminthes", "Craniata")
taxa.pr2$Group[taxa.pr2$Class %in% metazoa_classes] <- taxa.pr2$Class[taxa.pr2$Class %in% metazoa_classes]

# 5.1 Annelida
annelida_idx <- taxa.pr2$Class == "Annelida"
# Enchytraeidae
small_genera <- c("Enchytraeus", "Buchholzia")
small_idx <- annelida_idx &
  !is.na(taxa.pr2$Genus) &
  taxa.pr2$Genus %in% small_genera

# Lumbricidae Eisenia + unidentified
large_idx <- annelida_idx & !small_idx

taxa.pr2$Group[small_idx] <- "Annelida_Enchytraeidae" 
taxa.pr2$Group[large_idx] <- "Annelida_Lumbricidae&others"   

taxa.pr2$Group[taxa.pr2$Group == "Annelida_unidentified"] <- "Annelida_Lumbricidae"

# 6. Arthropoda (add Family info)
arthropoda_idx <- taxa.pr2$Class == "Arthropoda"
taxa.pr2$Group[arthropoda_idx & taxa.pr2$Family != "" & !is.na(taxa.pr2$Family)] <-
  paste0("Arthropoda_", taxa.pr2$Family[arthropoda_idx & taxa.pr2$Family != "" & !is.na(taxa.pr2$Family)])
taxa.pr2$Group[arthropoda_idx & (taxa.pr2$Family == "" | is.na(taxa.pr2$Family))] <- "Arthropoda_unidentified"

# # 7. Protozoa（based on Division / Subdivision）
# protozoa_supergroups <- c("Amoebozoa", "TSAR", "Haptista", "Excavata")
# protozoa_divisions <- c("Rhizaria", "Alveolata", "Discoba", "Amoebozoa", "Apusomonada", "Hemimastigophora")
# amoebozoa_subdivisions <- c("Discosea", "Evosea", "Tubulinea", "Centroplasthelida")
# 
# # Define protozoa_idx (exclude Bacteria / Archaea / Fungi / Plants)
# protozoa_idx <- taxa.pr2$Supergroup %in% protozoa_supergroups & 
#   !(taxa.pr2$Division %in% c("Fungi", "Streptophyta", "Metazoa")) 
# 
# # Define Oomycota index
# oomycota_idx <- taxa.pr2$Class == "Peronosporomycetes" |
#   taxa.pr2$Order %in% c("Peronosporomycetes", "Peronosporales", "Saprolegniales") |
#   taxa.pr2$Family %in% c("Peronosporales", "Saprolegniales")
# 
# # 7.1 Assign protozoa groups by major Division
# taxa.pr2$Group[protozoa_idx & taxa.pr2$Division %in% protozoa_divisions] <-
#   paste0("Protists_", taxa.pr2$Division[protozoa_idx & taxa.pr2$Division %in% protozoa_divisions])
# 
# # 7.2 Collapse all Amoebozoa subdivisions into Protozoa_Amoebozoa
# taxa.pr2$Group[taxa.pr2$Division == "Amoebozoa" &
#                  (taxa.pr2$Subdivision %in% amoebozoa_subdivisions |
#                     taxa.pr2$Division == "Amoebozoa")] <- "Protists_Amoebozoa"
# 
# # 7.3 Assign Haptista → Centroplasthelida to Protozoa_Haptista
# taxa.pr2$Group[taxa.pr2$Division == "Centroplasthelida"] <- "Protists_Haptista"
# 
# # 7.4 Assign Stramenopiles that are not algae and not Oomycota to Protozoa_Stramenopiles
# taxa.pr2$Group[taxa.pr2$Division == "Stramenopiles" &
#                  !(taxa.pr2$Class %in% algae_classes) &
#                  !oomycota_idx] <- "Protists_Stramenopiles"
# 
# # 7.5 Assign Oomycota as a separate group
# taxa.pr2$Group[taxa.pr2$Division == "Stramenopiles" &
#                  oomycota_idx] <- "Protists_Oomycota"
# 
# # 7.6 Assign remaining protozoa not yet classified
# left_idx <- protozoa_idx & is.na(taxa.pr2$Group)
# 
# # Assign to Protozoa_Other_* when Division is known
# taxa.pr2$Group[left_idx & taxa.pr2$Division != "unidentified" & taxa.pr2$Division != ""] <-
#   paste0("Protists_Other_", taxa.pr2$Division[left_idx & taxa.pr2$Division != "unidentified" & taxa.pr2$Division != ""])
# 
# # Assign unidentified protozoa
# taxa.pr2$Group[left_idx & (taxa.pr2$Division == "unidentified" | taxa.pr2$Division == "")] <- "Protists_unidentified"

# 7. Protozoa（based on Division / Subdivision）
protozoa_supergroups <- c("Amoebozoa", "TSAR", "Haptista", "Excavata")
# 注意：在 PR2 中，Rhizaria, Alveolata 等属于 Division，但 Amoebozoa 是 Supergroup
protozoa_divisions <- c("Rhizaria", "Alveolata", "Discoba", "Apusomonada", "Hemimastigophora")

# Define protozoa_idx (exclude Bacteria / Archaea / Fungi / Plants / Metazoa)
protozoa_idx <- taxa.pr2$Supergroup %in% protozoa_supergroups & 
  !(taxa.pr2$Division %in% c("Fungi", "Streptophyta", "Metazoa")) 

# Define Oomycota index
oomycota_idx <- taxa.pr2$Class == "Peronosporomycetes" |
  taxa.pr2$Order %in% c("Peronosporomycetes", "Peronosporales", "Saprolegniales") |
  taxa.pr2$Family %in% c("Peronosporales", "Saprolegniales")

# 7.1 Assign TSAR and Excavata protozoa groups by major Division
taxa.pr2$Group[protozoa_idx & taxa.pr2$Division %in% protozoa_divisions] <-
  paste0("Protists_", taxa.pr2$Division[protozoa_idx & taxa.pr2$Division %in% protozoa_divisions])

# 7.2 Fix: Amoebozoa is a Supergroup, not a Division
taxa.pr2$Group[taxa.pr2$Supergroup == "Amoebozoa"] <- "Protists_Amoebozoa"

# 7.3 Assign Haptista -> Centroplasthelida to Protists_Haptista
taxa.pr2$Group[taxa.pr2$Division == "Centroplasthelida"] <- "Protists_Haptista"

# 7.4 Assign Stramenopiles that are not algae and not Oomycota
taxa.pr2$Group[taxa.pr2$Division == "Stramenopiles" &
                 !(taxa.pr2$Class %in% algae_classes) &
                 !oomycota_idx] <- "Protists_Stramenopiles"

# 7.5 Assign Oomycota as a specific Protist group
taxa.pr2$Group[taxa.pr2$Division == "Stramenopiles" &
                 oomycota_idx] <- "Protists_Oomycota"

# 7.6 Assign remaining protozoa not yet classified
# Fix: Use == "unidentified" instead of is.na()
left_idx <- protozoa_idx & (taxa.pr2$Group == "unidentified")

# Assign to Protists_Other_* when Division is known
taxa.pr2$Group[left_idx & taxa.pr2$Division != "unidentified" & taxa.pr2$Division != ""] <-
  paste0("Protists_Other_", taxa.pr2$Division[left_idx & taxa.pr2$Division != "unidentified" & taxa.pr2$Division != ""])

# Assign unidentified protozoa
taxa.pr2$Group[left_idx & (taxa.pr2$Division == "unidentified" | taxa.pr2$Division == "")] <- "Protists_unidentified"

taxa.pr2.mat <-as.matrix(taxa.pr2)
ps.taxa.pr2 <-phyloseq::tax_table(taxa.pr2.mat)

# check what they are
# unique(taxa.pr2$Domain)
# unique(taxa.pr2$Supergroup)
# unique(taxa.pr2$Division)
# unique(taxa.pr2$Subdivision)
# unique(taxa.pr2$Class)
# unique(taxa.pr2$Order)
unique(taxa.pr2$Family)
unique(taxa.pr2$Genus)

unique(taxa.pr2$Group)

# 02 make phyloseq object ####
ps.emp.pr2 <-phyloseq(ps.otu, ps.metadata, ps.taxa.pr2)
ps.emp.pr2

ps.emp@sam_data

# 03 subset samples ####
sort(sample_sums(ps.emp.pr2))

# only keep the samples needed
ps.emp.sub <- prune_samples(sample_data(ps.emp.pr2)$labels_new %in% c("T3_0.25g", "T3_0.5g", "T3_1g", "T3_2g", "T3_4g", 
                                                                    "T3_8g", "T3_16g", "T3_32g"), ps.emp.pr2)%>%filter_taxa(function(x) {sum(x > 0) > 0}, prune = TRUE)
ps.emp.sub

# > ps.emp.sub
# phyloseq-class experiment-level object
# otu_table()   OTU Table:         [ 2467 taxa and 40 samples ]
# sample_data() Sample Data:       [ 40 samples by 11 sample variables ]
# tax_table()   Taxonomy Table:    [ 2467 taxa by 10 taxonomic ranks ]

# 04 group richness analysis ##########
library(phyloseq)
library(dplyr)
library(microbiome)
library(ggplot2)
library(ggeffects)
library(parameters)
library(readr)
library(metafor)
library(patchwork)

analyze_group_richness <- function(physeq_obj, output_dir = "group_richness_output") {
  if (!dir.exists(output_dir)) {
    dir.create(output_dir)
  }
  
  body_size_info <- readr::read_csv("body_size_info.csv")
  
  groups <- unique(as.data.frame(tax_table(physeq_obj))$Group)
  results_list <- list()
  reads_list <- list()
  
  log_file <- file.path(output_dir, "analysis_log.txt")
  cat("Analysis started at ", Sys.time(), "\n", file = log_file)
  
  for (grp in groups) {
    cat("Analyzing group:", grp, "\n", file = log_file, append = TRUE)
    
    tax_table_df <- as.data.frame(tax_table(physeq_obj), stringsAsFactors = FALSE)
    grp_taxa <- rownames(tax_table_df[tax_table_df$Group == grp, ])
    
    if (length(grp_taxa) == 0) {
      cat("  Skipping group", grp, "- no matching taxa\n", file = log_file, append = TRUE)
      next
    }
    
    ps.grp <- prune_taxa(grp_taxa, physeq_obj) 
    ps.grp <- filter_taxa(ps.grp, function(x) sum(x > 0) > 0, prune = TRUE)
    sample_reads <- sample_sums(ps.grp)
    
    if (length(sample_reads) < 5) {
      cat("  Skipping group", grp, "- less than 5 samples\n", file = log_file, append = TRUE)
      next
    }
    
    # It checks if the group has enough samples (>5) and sufficient reads (>100) to be statistically valid.
    sorted_reads <- sort(sample_reads)
    if (sum(sorted_reads[1:5] < 100) == 5) {
      cat("  Skipping group", grp, "- first 5 samples <100 reads\n", file = log_file, append = TRUE)
      next
    }
    
    rarefy_depth <- min(sorted_reads[sorted_reads >= 100])
    if (is.infinite(rarefy_depth)) {
      cat("  Skipping group", grp, "- no samples >=100 reads\n", file = log_file, append = TRUE)
      next
    }
    
    cat("  Rarefying at depth:", rarefy_depth, "\n", file = log_file, append = TRUE)
    
    ps.grp.rar <- tryCatch(
      rarefy_even_depth(ps.grp, sample.size = rarefy_depth, rngseed = 1, verbose = FALSE),
      error = function(e) {
        cat("  Skipping group", grp, "- rarefaction error:", e$message, "\n",
            file = log_file, append = TRUE)
        return(NULL)
      }
    )
    if (is.null(ps.grp.rar)) next
    
    grp.alpha <- microbiome::alpha(ps.grp.rar, index = "all")
    sample_df <- data.frame(sample_data(ps.grp.rar), stringsAsFactors = FALSE, check.names = FALSE)
    grp.alpha.div <- cbind(sample_df, grp.alpha)
    
    if (!"soil_g" %in% colnames(grp.alpha.div)) {
      cat("  Skipping group", grp, "- soil_g not found in sample_data\n", file = log_file, append = TRUE)
      next
    }
    
    glm_model <- tryCatch(
      glm(observed ~ log2(soil_g), data = grp.alpha.div, family = poisson()),
      error = function(e) {
        cat("  Skipping group", grp, "- glm error:", e$message, "\n", file = log_file, append = TRUE)
        return(NULL)
      }
    )
    if (is.null(glm_model)) next
    
    model_summary <- model_parameters(glm_model)
    slope_row <- model_summary %>% filter(grepl("soil", Parameter, ignore.case = TRUE))
    
    if (nrow(slope_row) != 1) {
      cat("  Skipping group", grp, "- slope term missing or ambiguous\n", file = log_file, append = TRUE)
      next
    }
    
    slope <- slope_row$Coefficient
    std_error <- slope_row$SE
    ci_low <- slope_row$CI_low
    ci_high <- slope_row$CI_high
    p_value <- slope_row$p
    n_samples <- nrow(grp.alpha.div)
    
    results_list[[grp]] <- data.frame(
      Group = grp,
      Slope = slope,
      Std_Error = std_error,
      CI_low = ci_low,
      CI_high = ci_high,
      P_value = p_value
    )
    
    sample_reads_df <- data.frame(Sample = names(sample_reads),
                                  Reads = sample_reads, stringsAsFactors = FALSE) %>%
      left_join(
        data.frame(sample_data(physeq_obj),
                   Sample = rownames(sample_data(physeq_obj)),
                   stringsAsFactors = FALSE),
        by = "Sample"
      )
    reads_list[[grp]] <- sample_reads_df
    
    pred <- predict_response(glm_model, terms = c("soil_g [all]"))
    annotation_text <- paste0("Coefficient = ", round(slope, 3), "\n",
                              "p = ", signif(p_value, 3), "\n",
                              "N = ", n_samples)
    
    plot_glm <- plot(pred, show_data = TRUE, show_ci = TRUE) +
      scale_x_continuous(
        trans = "log2",
        breaks = c(0.25, 0.5, 1, 2, 4, 8, 16, 32),
        labels = c("0.25", "0.5", "1", "2", "4", "8", "16", "32")
      ) +
      labs(title = grp, y = "Observed ASVs", x = "Soil mass (g, log2 scale)") +
      theme_classic(base_size = 12) +
      theme(plot.title = element_text(size = 15, face = "bold", hjust = 0.5)) +
      annotate("text", x = Inf, y = Inf, label = annotation_text,
               hjust = 1.1, vjust = 1.1, size = 4, fontface = "bold")
    
    ggsave(file.path(output_dir, paste0("emp.richness.", grp, ".glm.pdf")),
           plot_glm, device = "pdf", width = 5, height = 5, units = "in", dpi = 600)
  }
  
  if (length(results_list) == 0) {
    cat("No valid groups found for analysis.\n", file = log_file, append = TRUE)
    return(NULL)
  }
  
  results_df <- bind_rows(results_list) %>%
    left_join(body_size_info, by = "Group") %>%
    filter(!Group %in% c("Algae", "Plants", "unidentified", "Arthropoda_unidentified")) %>%
    mutate(
      Significance = ifelse(P_value < 0.05, "Significant", "Not Significant"),
      SignifLabel = case_when(
        P_value < 0.001 ~ "***",
        P_value < 0.01 ~ "**",
        P_value < 0.05 ~ "*",
        TRUE ~ ""
      ),
      Group_clean2 = gsub("_", ": ", Group),   # change the text format
      Group_Label_raw = paste0(Group_clean2, "\n~", AvgSize_um, " µm")
    ) %>%
    arrange(SizeRank) %>%
    mutate(
      Group_Label = factor(Group_Label_raw, levels = rev(unique(Group_Label_raw))),
      meta_grp = factor(meta_grp, levels = c("micro", "meso", "macro")),
      y = as.numeric(Group_Label)
    )
  
  write_csv(results_df, file.path(output_dir, "richness_glm_results.csv"))
  reads_df <- bind_rows(reads_list, .id = "Group")
  write_csv(reads_df, file.path(output_dir, "pre_rarefaction_reads.csv"))
  
  # === Meta-regression ===
  # Run standard REML for all groups to obtain the initial estimates
  meta_mod <- rma(yi = Slope, sei = Std_Error, mods = ~ meta_grp, method = "REML", data = results_df)
  coef_df <- as.data.frame(coef(summary(meta_mod)))
  
  meta_summary <- data.frame(
    meta_grp = c("micro", "meso", "macro"),
    Estimate = c(
      coef_df["intrcpt", "estimate"],
      coef_df["meta_grpmeso", "estimate"] + coef_df["intrcpt", "estimate"],
      coef_df["meta_grpmacro", "estimate"] + coef_df["intrcpt", "estimate"]
    ),
    CI_low = c(
      coef_df["intrcpt", "ci.lb"],
      coef_df["meta_grpmeso", "ci.lb"] + coef_df["intrcpt", "estimate"],
      coef_df["meta_grpmacro", "ci.lb"] + coef_df["intrcpt", "estimate"]
    ),
    CI_high = c(
      coef_df["intrcpt", "ci.ub"],
      coef_df["meta_grpmeso", "ci.ub"] + coef_df["intrcpt", "estimate"],
      coef_df["meta_grpmacro", "ci.ub"] + coef_df["intrcpt", "estimate"]
    )
  )
  
  meta_summary <- meta_summary %>%
    mutate(
      SE = (CI_high - CI_low) / 3.92,  # approximate SE
      z = Estimate / SE,
      p = 2 * (1 - pnorm(abs(z))),
      label = case_when(
        p < 0.001 ~ "***",
        p < 0.01 ~ "**",
        p < 0.05 ~ "*",
        TRUE ~ ""
      )
    ) %>%
    # Apply surgical modification for the 'macro' group (Advisor's strategy)
    # Strip the CI, SE, and significance, leaving only the Estimate
    mutate(
      CI_low = ifelse(meta_grp == "macro", NA_real_, CI_low),
      CI_high = ifelse(meta_grp == "macro", NA_real_, CI_high),
      SE = ifelse(meta_grp == "macro", NA_real_, SE),
      p = ifelse(meta_grp == "macro", NA_real_, p),
      label = ifelse(meta_grp == "macro", "", label)
    )
  
  meta_vs0_df <- meta_summary %>%
    select(meta_grp, Estimate, SE, CI_low, CI_high, p, label) %>%
    mutate(
      Group = factor(meta_grp, levels = c("micro", "meso", "macro"),
                     labels = c("Small", "Intermediate", "Large")),
      P_value_vs_0 = signif(p, 4),
      Sig = label
    ) %>%
    select(Group, Estimate, SE, CI_low, CI_high, P_value_vs_0, Sig)
  
  readr::write_csv(meta_vs0_df, file.path(output_dir, "meta_group_vs0_summary.csv"))
  
  # Standard color map for the main plot
  color_map <- c("micro" = "#4f91c3", "meso" = "#9a80b9", "macro" = "#f4a736")
  
  # Modified color map for the meta plot (forces macro to be grey)
  color_map_meta <- c("micro" = "#4f91c3", "meso" = "#9a80b9", "macro" = "grey60")
  
  slope_plot_main <- ggplot(results_df, aes(x = Slope, y = Group_Label)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_point(aes(color = meta_grp), size = 3) +
    geom_errorbarh(aes(xmin = Slope - Std_Error, xmax = Slope + Std_Error, color = meta_grp), height = 0.2) +
    geom_text(aes(label = SignifLabel, color = meta_grp),
              hjust = -0.8, vjust = 0.3, size = 4.5, fontface = "bold") +
    scale_color_manual(values = color_map, guide = "none") +
    labs(x = "Slope (± SE)", y = "Taxonomic Groups",
         title = "Richness (q=0)") +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  
  meta_summary <- meta_summary %>%
    mutate(
      meta_grp = factor(meta_grp, levels = c("micro", "meso", "macro")),
      meta_label = case_when(
        meta_grp == "micro" ~ "Small",
        meta_grp == "meso" ~ "Intermediate",
        meta_grp == "macro" ~ "Large"
      )
    )
  
  x_min <- min(meta_summary$CI_low, na.rm = TRUE)
  x_max <- max(meta_summary$CI_high, na.rm = TRUE) + 0.05
  
  slope_plot_meta <- ggplot(meta_summary, aes(x = Estimate, y = meta_label, color = meta_grp)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
    geom_point(size = 3, na.rm = TRUE) +
    # na.rm = TRUE ensures ggplot silently ignores the NA values for the macro group's CI
    geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.2, na.rm = TRUE) + 
    scale_x_continuous(
      limits = c(x_min, x_max),
      expand = expansion(mult = c(0.1, 0.05)) 
    ) +
    scale_y_discrete(position = "right", limits = c("Large", "Intermediate", "Small")) +
    # Apply the modified color map here to make macro grey
    scale_color_manual(values = color_map_meta, guide = "none") + 
    labs(x = "Meta-estimate", y = NULL, title = "") +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.y = element_text(size = 12, face = "bold")
    ) +
    geom_text(aes(x = CI_high + 0.015, label = label),
              hjust = 0, size = 5, fontface = "bold", na.rm = TRUE) +
    geom_vline(xintercept = -Inf, color = "black", linewidth = 1)
  
  final_plot_richness <- slope_plot_main + slope_plot_meta + patchwork::plot_layout(widths = c(1.5, 1))
  ggsave(file.path(output_dir, "richness_slope_meta_combined.pdf"), final_plot_richness, width = 8, height = 6)
  
  print(summary(meta_mod))
  
  cat("Analysis completed at ", Sys.time(), "\n", file = log_file, append = TRUE)
  return(list(results = results_df, plot = final_plot_richness))
}

# run the analysis
rich <- analyze_group_richness(ps.emp.sub, output_dir = "taxa_richness.upd")






# 05 group simpson analysis ####
analyze_group_simpson <- function(physeq_obj, output_dir = "group_simpson_output") {
  if (!dir.exists(output_dir)) {
    dir.create(output_dir)
  }
  
  library(metafor)
  library(ggplot2)
  library(patchwork)
  library(parameters)
  library(microbiome)
  library(readr)
  library(dplyr)
  
  body_size_info <- read_csv("body_size_info.csv")
  
  groups <- unique(as.data.frame(tax_table(physeq_obj))$Group)
  results_list <- list()
  reads_list <- list()
  
  log_file <- file.path(output_dir, "analysis_log.txt")
  cat("Analysis started at ", Sys.time(), "\n", file = log_file)
  
  for (grp in groups) {
    cat("Analyzing group:", grp, "\n", file = log_file, append = TRUE)
    
    tax_table_df <- as.data.frame(tax_table(physeq_obj), stringsAsFactors = FALSE)
    grp_taxa <- rownames(tax_table_df[tax_table_df$Group == grp, ])
    
    if (length(grp_taxa) == 0) {
      cat("  Skipping group", grp, "- no matching taxa\n", file = log_file, append = TRUE)
      next
    }
    
    ps.grp <- prune_taxa(grp_taxa, physeq_obj)
    ps.grp <- filter_taxa(ps.grp, function(x) sum(x > 0) > 0, prune = TRUE)
    sample_reads <- sample_sums(ps.grp)
    
    if (length(sample_reads) < 5) {
      cat("  Skipping group", grp, "- less than 5 samples\n", file = log_file, append = TRUE)
      next
    }
    
    sorted_reads <- sort(sample_reads)
    if (sum(sorted_reads[1:5] < 100) == 5) {
      cat("  Skipping group", grp, "- first 5 samples <100 reads\n", file = log_file, append = TRUE)
      next
    }
    
    rarefy_depth <- min(sorted_reads[sorted_reads >= 100])
    if (is.infinite(rarefy_depth)) {
      cat("  Skipping group", grp, "- no samples >=100 reads\n", file = log_file, append = TRUE)
      next
    }
    
    cat("  Rarefying at depth:", rarefy_depth, "\n", file = log_file, append = TRUE)
    
    ps.grp.rar <- tryCatch(
      rarefy_even_depth(ps.grp, sample.size = rarefy_depth, rngseed = 1, verbose = FALSE),
      error = function(e) {
        cat("  Skipping group", grp, "- rarefaction error:", e$message, "\n",
            file = log_file, append = TRUE)
        return(NULL)
      }
    )
    if (is.null(ps.grp.rar)) next
    
    simpson.alpha <- microbiome::alpha(ps.grp.rar, index = "diversity_inverse_simpson")
    sample_df <- data.frame(sample_data(ps.grp.rar), stringsAsFactors = FALSE, check.names = FALSE)
    grp.alpha.div <- cbind(sample_df, simpson.alpha)
    
    if (!"soil_g" %in% colnames(grp.alpha.div)) {
      cat("  Skipping group", grp, "- soil_g not found in sample_data\n", file = log_file, append = TRUE)
      next
    }
    
    grp.alpha.div$soil_g <- as.numeric(grp.alpha.div$soil_g)
    
    glm_model <- tryCatch(
      glm(diversity_inverse_simpson ~ log2(soil_g), data = grp.alpha.div, family = Gamma(link="log")),
      error = function(e) {
        cat("  Skipping group", grp, "- glm error:", e$message, "\n", file = log_file, append = TRUE)
        return(NULL)
      }
    )
    if (is.null(glm_model)) next
    
    model_summary <- model_parameters(glm_model)
    slope_row <- model_summary %>% filter(grepl("soil", Parameter, ignore.case = TRUE))
    if (nrow(slope_row) != 1) {
      cat("  Skipping group", grp, "- slope term missing or ambiguous\n", file = log_file, append = TRUE)
      next
    }
    
    slope <- slope_row$Coefficient
    std_error <- slope_row$SE
    ci_low <- slope_row$CI_low
    ci_high <- slope_row$CI_high
    p_value <- slope_row$p
    n_samples <- nrow(grp.alpha.div)
    
    results_list[[grp]] <- data.frame(
      Group = grp,
      Slope = slope,
      Std_Error = std_error,
      CI_low = ci_low,
      CI_high = ci_high,
      P_value = p_value
    )
    
    sample_reads_df <- data.frame(Sample = names(sample_reads),
                                  Reads = sample_reads, stringsAsFactors = FALSE) %>%
      left_join(
        data.frame(sample_data(physeq_obj),
                   Sample = rownames(sample_data(physeq_obj)),
                   stringsAsFactors = FALSE),
        by = "Sample"
      )
    reads_list[[grp]] <- sample_reads_df
    
    pred <- predict_response(glm_model, terms = c("soil_g [all]"))
    annotation_text <- paste0("Coefficient = ", round(slope, 3), "\n",
                              "p = ", signif(p_value, 3), "\n",
                              "N = ", n_samples)
    
    plot_glm <- plot(pred, show_data = TRUE, show_ci = TRUE) +
      scale_x_continuous(
        trans = "log2",
        breaks = c(0.25, 0.5, 1, 2, 4, 8, 16, 32),
        labels = c("0.25", "0.5", "1", "2", "4", "8", "16", "32")
      ) +
      labs(title = grp, y = "Inverse Simpson (q=2)", x = "Soil mass (g, log2 scale)") +
      theme_classic(base_size = 12) +
      theme(plot.title = element_text(size = 15, face = "bold", hjust = 0.5)) +
      annotate("text", x = Inf, y = Inf, label = annotation_text,
               hjust = 1.1, vjust = 1.1, size = 4, fontface = "bold")
    
    ggsave(file.path(output_dir, paste0("emp.simpson.", grp, ".glm.pdf")),
           plot_glm, device = "pdf", width = 5, height = 5, units = "in", dpi = 600)
  }
  
  if (length(results_list) == 0) {
    cat("No valid groups found for analysis.\n", file = log_file, append = TRUE)
    return(NULL)
  }
  
  results_df <- bind_rows(results_list) %>%
    left_join(body_size_info, by = "Group") %>%
    filter(!Group %in% c("Algae", "Plants", "unidentified", "Arthropoda_unidentified")) %>%
    mutate(
      Significance = ifelse(P_value < 0.05, "Significant", "Not Significant"),
      SignifLabel = case_when(
        P_value < 0.001 ~ "***",
        P_value < 0.01 ~ "**",
        P_value < 0.05 ~ "*",
        TRUE ~ ""
      ),
      Group_clean2 = gsub("_", ": ", Group),
      Group_Label_raw = paste0(Group_clean2, "\n~", AvgSize_um, " µm")
    ) %>%
    arrange(SizeRank) %>%
    mutate(
      Group_Label = factor(Group_Label_raw, levels = rev(unique(Group_Label_raw))),
      meta_grp = factor(meta_grp, levels = c("micro", "meso", "macro"))
    )
  
  write_csv(results_df, file.path(output_dir, "simpson_glm_results.csv"))
  reads_df <- bind_rows(reads_list, .id = "Group")
  write_csv(reads_df, file.path(output_dir, "pre_rarefaction_reads.csv"))
  
  # === Meta-regression ===
  meta_mod <- rma(yi = Slope, sei = Std_Error, mods = ~ meta_grp, method = "REML", data = results_df)
  coef_df <- as.data.frame(coef(summary(meta_mod)))
  
  meta_summary <- data.frame(
    meta_grp = c("micro", "meso", "macro"),
    Estimate = c(
      coef_df["intrcpt", "estimate"],
      coef_df["meta_grpmeso", "estimate"] + coef_df["intrcpt", "estimate"],
      coef_df["meta_grpmacro", "estimate"] + coef_df["intrcpt", "estimate"]
    ),
    CI_low = c(
      coef_df["intrcpt", "ci.lb"],
      coef_df["meta_grpmeso", "ci.lb"] + coef_df["intrcpt", "estimate"],
      coef_df["meta_grpmacro", "ci.lb"] + coef_df["intrcpt", "estimate"]
    ),
    CI_high = c(
      coef_df["intrcpt", "ci.ub"],
      coef_df["meta_grpmeso", "ci.ub"] + coef_df["intrcpt", "estimate"],
      coef_df["meta_grpmacro", "ci.ub"] + coef_df["intrcpt", "estimate"]
    )
  )
  
  meta_summary <- meta_summary %>%
    mutate(
      SE = (CI_high - CI_low) / 3.92,  # approximate SE
      z = Estimate / SE,
      p = 2 * (1 - pnorm(abs(z))),
      label = case_when(
        p < 0.001 ~ "***",
        p < 0.01 ~ "**",
        p < 0.05 ~ "*",
        TRUE ~ ""
      )
    ) %>%
    # Override macro group values for grey-out strategy
    mutate(
      CI_low = ifelse(meta_grp == "macro", NA_real_, CI_low),
      CI_high = ifelse(meta_grp == "macro", NA_real_, CI_high),
      SE = ifelse(meta_grp == "macro", NA_real_, SE),
      p = ifelse(meta_grp == "macro", NA_real_, p),
      label = ifelse(meta_grp == "macro", "", label)
    )
  
  meta_vs0_df <- meta_summary %>%
    select(meta_grp, Estimate, SE, CI_low, CI_high, p, label) %>%
    mutate(
      Group = factor(meta_grp, levels = c("micro", "meso", "macro"),
                     labels = c("Small", "Intermediate", "Large")),
      P_value_vs_0 = signif(p, 4),
      Sig = label
    ) %>%
    select(Group, Estimate, SE, CI_low, CI_high, P_value_vs_0, Sig)
  
  write_csv(meta_vs0_df,
            file.path(output_dir, "simpson_meta_vs0_summary.csv"))
  
  color_map <- c("micro" = "#4f91c3", "meso" = "#9a80b9", "macro" = "#f4a736")
  color_map_meta <- c("micro" = "#4f91c3", "meso" = "#9a80b9", "macro" = "grey60")
  
  slope_plot_main <- ggplot(results_df, aes(x = Slope, y = Group_Label)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_point(aes(color = meta_grp), size = 3) +
    geom_errorbarh(aes(xmin = Slope - Std_Error, xmax = Slope + Std_Error, color = meta_grp), height = 0.2) +
    geom_text(aes(label = SignifLabel, color = meta_grp),
              hjust = -0.8, vjust = 0.3, size = 4.5, fontface = "bold") +
    scale_color_manual(values = color_map, guide = "none") +
    labs(x = "Slope (± SE)", y = "Taxonomic Groups",
         title = "Inverse Simpson (q=2)") +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  
  meta_summary <- meta_summary %>%
    mutate(
      meta_grp = factor(meta_grp, levels = c("micro", "meso", "macro")),
      meta_label = case_when(
        meta_grp == "micro" ~ "Small",
        meta_grp == "meso" ~ "Intermediate",
        meta_grp == "macro" ~ "Large"
      )
    )
  
  x_min <- min(meta_summary$CI_low, na.rm = TRUE)
  x_max <- max(meta_summary$CI_high, na.rm = TRUE) + 0.05
  
  slope_plot_meta <- ggplot(meta_summary, aes(x = Estimate, y = meta_label, color = meta_grp)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
    geom_point(size = 3, na.rm = TRUE) +
    geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.2, na.rm = TRUE) +
    scale_x_continuous(
      limits = c(x_min, x_max),
      expand = expansion(mult = c(0.1, 0.05)) 
    ) +
    scale_y_discrete(position = "right",
                     limits = c("Large", "Intermediate", "Small")) +
    scale_color_manual(values = color_map_meta, guide = "none") +
    labs(x = "Meta-estimate", y = NULL, title = "") +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.y = element_text(size = 12, face = "bold")
    ) +
    geom_text(aes(x = CI_high + 0.015, label = label),
              hjust = 0, size = 5, fontface = "bold", na.rm = TRUE) +
    geom_vline(xintercept = -Inf, color = "black", linewidth = 1)
  
  final_plot_simpson <- slope_plot_main + slope_plot_meta +
    patchwork::plot_layout(widths = c(1.5, 1))
  
  ggsave(file.path(output_dir, "simpson_slope_meta_combined.pdf"),
         final_plot_simpson, width = 8, height = 6)
  
  print(summary(meta_mod))
  
  cat("Analysis completed at ", Sys.time(), "\n", file = log_file, append = TRUE)
  return(list(results = results_df, plot = final_plot_simpson))
}


simp <- analyze_group_simpson(ps.emp.sub, output_dir = "taxa_simpson.upd")


# make combined figure
p_rich <- rich$plot
p_simp <- simp$plot


library(cowplot)

final_grid <- plot_grid(p_rich, p_simp, 
                        labels = c("A", "B"), 
                        label_size = 18,
                        ncol = 1)
print(final_grid)
ggsave("Combined_Richness_Simpson_190mm.pdf", final_grid, 
       width = 190, height = 260, units = "mm", dpi = 600)




# 06 group shannon exp analysis #####
analyze_group_exp_shannon <- function(physeq_obj, output_dir = "group_exp_shannon_output") {
  if (!dir.exists(output_dir)) {
    dir.create(output_dir)
  }
  
  body_size_info <- read_csv("body_size_info.csv")
  
  groups <- unique(as.data.frame(tax_table(physeq_obj))$Group)
  results_list <- list()
  reads_list <- list()
  log_file <- file.path(output_dir, "analysis_log.txt")
  cat("Analysis started at ", Sys.time(), "\n", file = log_file)
  
  for (grp in groups) {
    cat("Analyzing group:", grp, "\n", file = log_file, append = TRUE)
    
    tax_table_df <- as.data.frame(tax_table(physeq_obj), stringsAsFactors = FALSE)
    grp_taxa <- rownames(tax_table_df[tax_table_df$Group == grp, ])
    if (length(grp_taxa) == 0) {
      cat("  Skipping group", grp, "- no matching taxa\n", file = log_file, append = TRUE)
      next
    }
    
    ps.grp <- prune_taxa(grp_taxa, physeq_obj)
    ps.grp <- filter_taxa(ps.grp, function(x) sum(x > 0) > 0, prune = TRUE)
    sample_reads <- sample_sums(ps.grp)
    if (length(sample_reads) < 5) {
      cat("  Skipping group", grp, "- less than 5 samples\n", file = log_file, append = TRUE)
      next
    }
    
    sorted_reads <- sort(sample_reads)
    if (sum(sorted_reads[1:5] < 100) == 5) {
      cat("  Skipping group", grp, "- first 5 samples <100 reads\n", file = log_file, append = TRUE)
      next
    }
    
    rarefy_depth <- min(sorted_reads[sorted_reads >= 100])
    if (is.infinite(rarefy_depth)) {
      cat("  Skipping group", grp, "- no samples >=100 reads\n", file = log_file, append = TRUE)
      next
    }
    
    cat("  Rarefying at depth:", rarefy_depth, "\n", file = log_file, append = TRUE)
    
    ps.grp.rar <- tryCatch(
      rarefy_even_depth(ps.grp, sample.size = rarefy_depth, rngseed = 1, verbose = FALSE),
      error = function(e) {
        cat("  Skipping group", grp, "- rarefaction error:", e$message, "\n",
            file = log_file, append = TRUE)
        return(NULL)
      }
    )
    if (is.null(ps.grp.rar)) next
    
    shannon.alpha <- microbiome::alpha(ps.grp.rar, index = "diversity_shannon")
    sample_df <- data.frame(sample_data(ps.grp.rar), stringsAsFactors = FALSE, check.names = FALSE)
    grp.alpha.div <- cbind(sample_df, shannon.alpha)
    
    if (!"soil_g" %in% colnames(grp.alpha.div)) {
      cat("  Skipping group", grp, "- soil_g not found in sample_data\n", file = log_file, append = TRUE)
      next
    }
    
    grp.alpha.div$soil_g <- as.numeric(grp.alpha.div$soil_g)
    grp.alpha.div$exp_shannon <- exp(grp.alpha.div$diversity_shannon)
    
    glm_model <- tryCatch(
      glm(exp_shannon ~ log2(soil_g), data = grp.alpha.div, family = Gamma(link="log")),
      error = function(e) {
        cat("  Skipping group", grp, "- glm error:", e$message, "\n", file = log_file, append = TRUE)
        return(NULL)
      }
    )
    if (is.null(glm_model)) next
    
    model_summary <- model_parameters(glm_model)
    slope_row <- model_summary %>% filter(grepl("soil", Parameter, ignore.case = TRUE))
    if (nrow(slope_row) != 1) {
      cat("  Skipping group", grp, "- slope term missing or ambiguous\n", file = log_file, append = TRUE)
      next
    }
    
    slope <- slope_row$Coefficient
    std_error <- slope_row$SE
    ci_low <- slope_row$CI_low
    ci_high <- slope_row$CI_high
    p_value <- slope_row$p
    n_samples <- nrow(grp.alpha.div)
    
    results_list[[grp]] <- data.frame(
      Group = grp,
      Slope = slope,
      Std_Error = std_error,
      CI_low = ci_low,
      CI_high = ci_high,
      P_value = p_value
    )
    
    sample_reads_df <- data.frame(Sample = names(sample_reads),
                                  Reads = sample_reads, stringsAsFactors = FALSE) %>%
      left_join(
        data.frame(sample_data(physeq_obj),
                   Sample = rownames(sample_data(physeq_obj)),
                   stringsAsFactors = FALSE),
        by = "Sample"
      )
    reads_list[[grp]] <- sample_reads_df
    
    pred <- predict_response(glm_model, terms = c("soil_g [all]"))
    annotation_text <- paste0("Coefficient = ", round(slope, 3), "\n",
                              "p = ", signif(p_value, 3), "\n",
                              "N = ", n_samples)
    
    plot_glm <- plot(pred, show_data = TRUE, show_ci = TRUE) +
      scale_x_continuous(
        trans = "log2",
        breaks = c(0.25, 0.5, 1, 2, 4, 8, 16, 32),
        labels = c("0.25", "0.5", "1", "2", "4", "8", "16", "32")
      ) +
      labs(title = grp, y = "exp(Shannon Diversity)", x = "Soil mass (g, log2 scale)") +
      theme_classic(base_size = 12) +
      theme(plot.title = element_text(size = 15, face = "bold", hjust = 0.5)) +
      annotate("text", x = Inf, y = Inf, label = annotation_text,
               hjust = 1.1, vjust = 1.1, size = 4, fontface = "bold")
    
    ggsave(file.path(output_dir, paste0("exp.shannon.", grp, ".glm.pdf")),
           plot_glm, device = "pdf", width = 5, height = 5, units = "in", dpi = 600)
    
  }
  
  if (length(results_list) == 0) {
    cat("No valid groups found for analysis.\n", file = log_file, append = TRUE)
    return(NULL)
  }
  
  results_df <- bind_rows(results_list) %>%
    left_join(body_size_info, by = "Group") %>%
    filter(!Group %in% c("Algae", "Plants", "unidentified", "Arthropoda_unidentified")) %>%
    mutate(
      Significance = ifelse(P_value < 0.05, "Significant", "Not Significant"),
      SignifLabel = case_when(
        P_value < 0.001 ~ "***",
        P_value < 0.01 ~ "**",
        P_value < 0.05 ~ "*",
        TRUE ~ ""
      ),
      Group_clean2 = gsub("_", ": ", Group),
      Group_Label_raw = paste0(Group_clean2, "\n~", AvgSize_um, " µm")
    ) %>%
    arrange(SizeRank) %>%
    mutate(
      Group_Label = factor(Group_Label_raw, levels = rev(unique(Group_Label_raw))),
      meta_grp = factor(meta_grp, levels = c("micro", "meso", "macro"))
    )
  
  write_csv(results_df, file.path(output_dir, "exp_shannon_glm_results.csv"))
  reads_df <- bind_rows(reads_list, .id = "Group")
  write_csv(reads_df, file.path(output_dir, "pre_rarefaction_reads.csv"))
  
  # === Meta-regression ===
  meta_mod <- rma(yi = Slope, sei = Std_Error, mods = ~ meta_grp, method = "REML", data = results_df)
  coef_df <- as.data.frame(coef(summary(meta_mod)))
  
  meta_summary <- data.frame(
    meta_grp = c("micro", "meso", "macro"),
    Estimate = c(
      coef_df["intrcpt", "estimate"],
      coef_df["meta_grpmeso", "estimate"] + coef_df["intrcpt", "estimate"],
      coef_df["meta_grpmacro", "estimate"] + coef_df["intrcpt", "estimate"]
    ),
    CI_low = c(
      coef_df["intrcpt", "ci.lb"],
      coef_df["meta_grpmeso", "ci.lb"] + coef_df["intrcpt", "estimate"],
      coef_df["meta_grpmacro", "ci.lb"] + coef_df["intrcpt", "estimate"]
    ),
    CI_high = c(
      coef_df["intrcpt", "ci.ub"],
      coef_df["meta_grpmeso", "ci.ub"] + coef_df["intrcpt", "estimate"],
      coef_df["meta_grpmacro", "ci.ub"] + coef_df["intrcpt", "estimate"]
    )
  ) %>%
    mutate(
      SE = (CI_high - CI_low) / 3.92,
      z = Estimate / SE,
      p = 2 * (1 - pnorm(abs(z))),
      label = case_when(
        p < 0.001 ~ "***",
        p < 0.01 ~ "**",
        p < 0.05 ~ "*",
        TRUE ~ ""
      )
    ) %>%
    # Override macro group values for grey-out strategy
    mutate(
      CI_low = ifelse(meta_grp == "macro", NA_real_, CI_low),
      CI_high = ifelse(meta_grp == "macro", NA_real_, CI_high),
      SE = ifelse(meta_grp == "macro", NA_real_, SE),
      p = ifelse(meta_grp == "macro", NA_real_, p),
      label = ifelse(meta_grp == "macro", "", label)
    )
  
  meta_vs0_df <- meta_summary %>%
    select(meta_grp, Estimate, SE, CI_low, CI_high, p, label) %>%
    mutate(
      Group = factor(meta_grp, levels = c("micro", "meso", "macro"),
                     labels = c("Small", "Intermediate", "Large")),
      P_value_vs_0 = signif(p, 4),
      Sig = label
    ) %>%
    select(Group, Estimate, SE, CI_low, CI_high, P_value_vs_0, Sig)
  
  write_csv(meta_vs0_df,
            file.path(output_dir, "exp_shannon_meta_vs0_summary.csv"))
  
  color_map <- c("micro" = "#4f91c3", "meso" = "#9a80b9", "macro" = "#f4a736")
  color_map_meta <- c("micro" = "#4f91c3", "meso" = "#9a80b9", "macro" = "grey60")
  
  slope_plot_main <- ggplot(results_df, aes(x = Slope, y = Group_Label)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_point(aes(color = meta_grp), size = 3) +
    geom_errorbarh(aes(xmin = Slope - Std_Error, xmax = Slope + Std_Error, color = meta_grp), height = 0.2) +
    geom_text(aes(label = SignifLabel, color = meta_grp),
              hjust = -0.8, vjust = 0.3, size = 4.5, fontface = "bold") +
    scale_color_manual(values = color_map, guide = "none") +
    labs(x = "Slope (± SE)", y = "Taxonomic Groups",
         title = "Exponential Shannon (q = 1)") +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  
  meta_summary <- meta_summary %>%
    mutate(
      meta_grp = factor(meta_grp, levels = c("micro", "meso", "macro")),
      meta_label = case_when(
        meta_grp == "micro" ~ "Small",
        meta_grp == "meso" ~ "Intermediate",
        meta_grp == "macro" ~ "Large"
      )
    )
  
  x_min <- min(meta_summary$CI_low, na.rm = TRUE)
  x_max <- max(meta_summary$CI_high, na.rm = TRUE) + 0.05
  
  slope_plot_meta <- ggplot(meta_summary, aes(x = Estimate, y = meta_label, color = meta_grp)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
    geom_point(size = 3, na.rm = TRUE) +
    geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.2, na.rm = TRUE) +
    scale_x_continuous(
      limits = c(x_min, x_max),
      expand = expansion(mult = c(0.1, 0.05))
    ) +
    scale_y_discrete(position = "right",
                     limits = c("Large", "Intermediate", "Small")) +
    scale_color_manual(values = color_map_meta, guide = "none") +
    labs(x = "Meta-estimate", y = NULL, title = "") +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.y = element_text(size = 12, face = "bold")
    ) +
    geom_text(aes(x = CI_high + 0.015, label = label),
              hjust = 0, size = 5, fontface = "bold", na.rm = TRUE) +
    geom_vline(xintercept = -Inf, color = "black", linewidth = 1)
  
  final_plot <- slope_plot_main + slope_plot_meta +
    patchwork::plot_layout(widths = c(1.5, 1))
  
  ggsave(file.path(output_dir, "exp_shannon_slope_meta_combined.pdf"),
         final_plot, width = 190, height = 140, units = "mm", dpi = 600)
  
  print(summary(meta_mod))
  
  cat("Analysis completed at ", Sys.time(), "\n", file = log_file, append = TRUE)
  return(list(results = results_df, plot = final_plot))
}

shan <- analyze_group_exp_shannon(ps.emp.sub, output_dir = "taxa_exp_shannon.upd")


# 07 group dispersion analysis #####
analyze_group_dispersion <- function(physeq_obj, output_dir = "group_dispersion_output") {
  if (!dir.exists(output_dir)) {
    dir.create(output_dir)
  }
  
  library(tidyverse)
  library(vegan)
  library(metafor)
  library(patchwork)
  
  body_size_info <- read_csv("body_size_info.csv")
  groups <- unique(as.data.frame(tax_table(physeq_obj))$Group)
  results_list <- list()
  disp_df_list <- list()
  
  log_file <- file.path(output_dir, "analysis_log.txt")
  cat("Analysis started at ", Sys.time(), "\n", file = log_file)
  
  for (grp in groups) {
    cat("Analyzing group:", grp, "\n", file = log_file, append = TRUE)
    
    tax_table_df <- as.data.frame(tax_table(physeq_obj), stringsAsFactors = FALSE)
    grp_taxa <- rownames(tax_table_df[tax_table_df$Group == grp, ])
    if (length(grp_taxa) == 0) {
      cat("  Skipping group", grp, "- no matching taxa\n", file = log_file, append = TRUE)
      next
    }
    
    ps.grp <- prune_taxa(grp_taxa, physeq_obj)
    ps.grp <- filter_taxa(ps.grp, function(x) sum(x > 0) > 0, prune = TRUE)
    sample_reads <- sample_sums(ps.grp)
    if (length(sample_reads) < 5) {
      cat("  Skipping group", grp, "- less than 5 samples\n", file = log_file, append = TRUE)
      next
    }
    
    sorted_reads <- sort(sample_reads)
    if (sum(sorted_reads[1:5] < 100) == 5) {
      cat("  Skipping group", grp, "- first 5 samples <100 reads\n", file = log_file, append = TRUE)
      next
    }
    
    rarefy_depth <- min(sorted_reads[sorted_reads >= 100])
    if (is.infinite(rarefy_depth)) {
      cat("  Skipping group", grp, "- no samples >=100 reads\n", file = log_file, append = TRUE)
      next
    }
    
    cat("  Rarefying at depth:", rarefy_depth, "\n", file = log_file, append = TRUE)
    ps.grp.rar <- rarefy_even_depth(ps.grp, sample.size = rarefy_depth, rngseed = 1, verbose = FALSE)
    
    dist.grp <- phyloseq::distance(ps.grp.rar, method = "bray")
    sample_df <- data.frame(sample_data(ps.grp.rar), stringsAsFactors = FALSE, check.names = FALSE)
    
    if (!"soil_g" %in% colnames(sample_df) || any(is.na(sample_df$soil_g))) {
      cat("  Skipping group", grp, "- soil_g missing or contains NA\n", file = log_file, append = TRUE)
      next
    }
    
    sample_df$soil_g <- as.numeric(sample_df$soil_g)
    
    disp.grp <- betadisper(dist.grp, sample_df$soil_g)
    disp.df <- data.frame(
      Dispersion = disp.grp$distances,
      soil_g = sample_df$soil_g,
      Group = grp
    )
    disp_df_list[[grp]] <- disp.df
    
    lm_model <- tryCatch(
      lm(Dispersion ~ log2(soil_g), data = disp.df),
      error = function(e) {
        cat("  Skipping group", grp, "- lm error:", e$message, "\n", file = log_file, append = TRUE)
        return(NULL)
      }
    )
    if (is.null(lm_model)) next
    
    pred <- predict_response(lm_model, terms = c("soil_g [all]"))
    annotation_text <- paste0("Coefficient = ", round(coef(lm_model)[2], 3), "\n",
                              "p = ", signif(summary(lm_model)$coefficients[2, 4], 3), "\n",
                              "N = ", nrow(disp.df))
    
    plot_glm <- plot(pred, show_data = TRUE, show_ci = TRUE) +
      scale_x_continuous(
        trans = "log2",
        breaks = c(0.25, 0.5, 1, 2, 4, 8, 16, 32),
        labels = c("0.25", "0.5", "1", "2", "4", "8", "16", "32")
      ) +
      labs(title = grp,
           y = "Dispersion (Bray–Curtis distance to centroid)",
           x = "Soil mass (g, log2 scale)") +
      theme_classic(base_size = 12) +
      theme(plot.title = element_text(size = 15, face = "bold", hjust = 0.5)) +
      annotate("text", x = Inf, y = Inf, label = annotation_text,
               hjust = 1.1, vjust = 1.1, size = 4, fontface = "bold")
    
    ggsave(file.path(output_dir, paste0("dispersion.", grp, ".lm.pdf")),
           plot_glm, device = "pdf", width = 5, height = 5, units = "in", dpi = 600)
    
    model_summary <- model_parameters(lm_model)
    slope_row <- model_summary %>% filter(grepl("soil", Parameter, ignore.case = TRUE))
    if (nrow(slope_row) != 1) {
      cat("  Skipping group", grp, "- slope term missing or ambiguous\n", file = log_file, append = TRUE)
      next
    }
    
    results_list[[grp]] <- data.frame(
      Group = grp,
      Slope = slope_row$Coefficient,
      Std_Error = slope_row$SE,
      CI_low = slope_row$CI_low,
      CI_high = slope_row$CI_high,
      P_value = slope_row$p
    )
  }
  
  if (length(results_list) == 0) {
    cat("No valid groups found for analysis.\n", file = log_file, append = TRUE)
    return(NULL)
  }
  
  results_df <- bind_rows(results_list) %>%
    left_join(body_size_info, by = "Group") %>%
    filter(!Group %in% c("Algae", "Plants", "unidentified", "Arthropoda_unidentified")) %>%
    mutate(
      Significance = ifelse(P_value < 0.05, "Significant", "Not Significant"),
      SignifLabel = case_when(
        P_value < 0.001 ~ "***",
        P_value < 0.01 ~ "**",
        P_value < 0.05 ~ "*",
        TRUE ~ ""
      ),
      Group_clean2 = gsub("_", ": ", Group),
      Group_Label_raw = paste0(Group_clean2, "\n~", AvgSize_um, " µm")
    ) %>%
    arrange(SizeRank) %>%
    mutate(
      Group_Label = factor(Group_Label_raw, levels = rev(unique(Group_Label_raw))),
      meta_grp = factor(meta_grp, levels = c("micro", "meso", "macro")),
      y = as.numeric(Group_Label)
    )
  
  write_csv(results_df, file.path(output_dir, "dispersion_glm_results.csv"))
  
  # === Meta-analysis ===
  meta_mod <- rma(yi = Slope, sei = Std_Error, mods = ~ meta_grp,
                  method = "REML", data = results_df)
  coef_df <- as.data.frame(coef(summary(meta_mod)))
  
  meta_summary <- data.frame(
    meta_grp = c("micro", "meso", "macro"),
    Estimate = c(
      coef_df["intrcpt", "estimate"],
      coef_df["meta_grpmeso", "estimate"] + coef_df["intrcpt", "estimate"],
      coef_df["meta_grpmacro", "estimate"] + coef_df["intrcpt", "estimate"]
    ),
    CI_low = c(
      coef_df["intrcpt", "ci.lb"],
      coef_df["meta_grpmeso", "ci.lb"] + coef_df["intrcpt", "estimate"],
      coef_df["meta_grpmacro", "ci.lb"] + coef_df["intrcpt", "estimate"]
    ),
    CI_high = c(
      coef_df["intrcpt", "ci.ub"],
      coef_df["meta_grpmeso", "ci.ub"] + coef_df["intrcpt", "estimate"],
      coef_df["meta_grpmacro", "ci.ub"] + coef_df["intrcpt", "estimate"]
    )
  ) %>%
    mutate(
      SE = (CI_high - CI_low) / 3.92,
      z = Estimate / SE,
      p = 2 * (1 - pnorm(abs(z))),
      label = case_when(
        p < 0.001 ~ "***",
        p < 0.01 ~ "**",
        p < 0.05 ~ "*",
        TRUE ~ ""
      )
    ) %>%
    # Override macro group values for grey-out strategy
    mutate(
      CI_low = ifelse(meta_grp == "macro", NA_real_, CI_low),
      CI_high = ifelse(meta_grp == "macro", NA_real_, CI_high),
      SE = ifelse(meta_grp == "macro", NA_real_, SE),
      p = ifelse(meta_grp == "macro", NA_real_, p),
      label = ifelse(meta_grp == "macro", "", label)
    )
  
  meta_vs0_df <- meta_summary %>%
    transmute(
      meta_grp,
      Estimate, SE, CI_low, CI_high,
      P_value_vs_0 = signif(p, 4),
      Sig = label,
      Group = factor(meta_grp, levels = c("micro", "meso", "macro"),
                     labels = c("Small", "Intermediate", "Large"))
    ) %>%
    select(Group, Estimate, SE, CI_low, CI_high, P_value_vs_0, Sig)
  
  write_csv(meta_vs0_df,
            file.path(output_dir, "dispersion_meta_vs0_summary.csv"))
  
  color_map <- c("micro" = "#4f91c3", "meso" = "#9a80b9", "macro" = "#f4a736")
  color_map_meta <- c("micro" = "#4f91c3", "meso" = "#9a80b9", "macro" = "grey60")
  
  slope_plot_main <- ggplot(results_df, aes(x = Slope, y = Group_Label)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_point(aes(color = meta_grp), size = 3) +
    geom_errorbarh(aes(xmin = Slope - Std_Error, xmax = Slope + Std_Error,
                       color = meta_grp), height = 0.2) +
    geom_text(aes(label = SignifLabel, color = meta_grp),
              hjust = -0.8, vjust = 0.3, size = 4.5, fontface = "bold") +
    scale_color_manual(values = color_map, guide = "none") +
    labs(x = "Slope (± SE)", y = "Taxonomic Groups",
         title = "Dispersion") +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  
  meta_summary <- meta_summary %>%
    mutate(
      meta_grp = factor(meta_grp, levels = c("micro", "meso", "macro")),
      meta_label = case_when(
        meta_grp == "micro" ~ "Small",
        meta_grp == "meso" ~ "Intermediate",
        meta_grp == "macro" ~ "Large"
      )
    )
  
  x_min <- min(meta_summary$CI_low, na.rm = TRUE)
  x_max <- max(meta_summary$CI_high, na.rm = TRUE) + 0.05
  
  slope_plot_meta <- ggplot(meta_summary, aes(x = Estimate, y = meta_label, color = meta_grp)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
    geom_point(size = 3, na.rm = TRUE) +
    geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.2, na.rm = TRUE) +
    scale_x_continuous(
      limits = c(x_min, x_max),
      expand = expansion(mult = c(0.1, 0.05)),
      labels = scales::number_format(accuracy = 0.01)
    ) +
    scale_y_discrete(position = "right",
                     limits = c("Large", "Intermediate", "Small")) +
    scale_color_manual(values = color_map_meta, guide = "none") +
    labs(x = "Meta-estimate", y = NULL, title = "") +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.y = element_text(size = 12, face = "bold")
    ) +
    geom_text(aes(x = CI_high + 0.015, label = label),
              hjust = 0, size = 5, fontface = "bold", na.rm = TRUE) +
    geom_vline(xintercept = -Inf, color = "black", linewidth = 1)
  
  final_plot <- slope_plot_main + slope_plot_meta +
    plot_layout(widths = c(1.5, 1))
  
  ggsave(file.path(output_dir, "dispersion_slope_meta_combined.pdf"),
         final_plot, width = 190, height = 140, units = "mm", dpi = 600)
  
  print(summary(meta_mod))
  
  cat("Analysis completed at ", Sys.time(), "\n", file = log_file, append = TRUE)
  return(list(results = results_df, plot = final_plot))
}

disp <- analyze_group_dispersion(ps.emp.sub, output_dir = "taxa_dispersion.upd")


#08 group correlation ~ soil mass analysis #####
# split the ps obj to multiple sub ps objs
split_rarefy_by_group_then_soil <- function(physeq_obj, min_reads = 100, output_dir = "group_soil_output") {
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  
  tax_tab <- as.data.frame(tax_table(physeq_obj), stringsAsFactors = FALSE)
  group_levels <- unique(tax_tab$Group)
  
  ps_final_list <- list()
  log_messages <- c()
  stats_list <- list()  
  
  for (grp in group_levels) {
    cat("Processing group:", grp, "\n")
    
    grp_taxa <- rownames(tax_tab[tax_tab$Group == grp, ])
    if (length(grp_taxa) == 0) next
    
    ps_grp <- prune_taxa(grp_taxa, physeq_obj)
    ps_grp <- filter_taxa(ps_grp, function(x) sum(x > 0) > 0, prune = TRUE)
    
    if (nsamples(ps_grp) < 5) {
      log_messages <- c(log_messages, paste("Skipping group", grp, "- less than 5 samples"))
      next
    }
    
    sample_reads <- sample_sums(ps_grp)
    sorted_reads <- sort(sample_reads)
    
    if (sum(sorted_reads[1:5] < min_reads) == 5) {
      log_messages <- c(log_messages, paste("Skipping group", grp, "- first 5 samples < 100 reads"))
      next
    }
    
    rarefy_depth <- min(sorted_reads[sorted_reads >= min_reads])
    if (is.infinite(rarefy_depth)) {
      log_messages <- c(log_messages, paste("Skipping group", grp, "- no samples >= 100 reads"))
      next
    }
    
    ps_grp_rar <- rarefy_even_depth(ps_grp, sample.size = rarefy_depth, rngseed = 1, verbose = FALSE)
    
    ps_grp_rar <- prune_samples(sample_sums(ps_grp_rar) > 0, ps_grp_rar)
    ps_grp_rar <- prune_taxa(taxa_sums(ps_grp_rar) > 0, ps_grp_rar)
    
    log_messages <- c(log_messages, paste("Rarefied group", grp, "at depth", rarefy_depth, "-", nsamples(ps_grp_rar), "samples"))
    
    soil_levels <- sort(unique(as.character(sample_data(ps_grp_rar)$soil_g)))
    
    for (soil in soil_levels) {
      soil_chr <- as.character(soil)
      soil_samples <- rownames(sample_data(ps_grp_rar))[sample_data(ps_grp_rar)$soil_g == soil]
      ps_sub <- prune_samples(soil_samples, ps_grp_rar)
      ps_sub <- prune_taxa(taxa_sums(ps_sub) > 0, ps_sub)
      
      if (nsamples(ps_sub) == 0) {
        log_messages <- c(log_messages, paste("No samples for", grp, "at soil_g =", soil_chr))
        next
      }
      
      name <- paste0("ps.", grp, ".", soil_chr)
      ps_final_list[[name]] <- ps_sub
      log_messages <- c(log_messages, paste("Saved", name, "-", nsamples(ps_sub), "samples"))
      
      stats_list[[name]] <- data.frame(
        Group = grp,
        Soil_mass = soil_chr,
        Sample_n = nsamples(ps_sub),
        Taxa_n = ntaxa(ps_sub),
        Rarefied_depth = rarefy_depth,
        stringsAsFactors = FALSE
      )
    }
  }
  
  
  writeLines(log_messages, file.path(output_dir, "group_soil_split_log.txt"))
  
  stats_df <- bind_rows(stats_list)
  write.csv(stats_df, file.path(output_dir, "group_soil_subset_stats.csv"), row.names = FALSE)
  
  return(ps_final_list)
}
ps_split_list <- split_rarefy_by_group_then_soil(ps.emp.sub, output_dir = "taxa_correlation/split_taxa")
# mantel tests calculation
run_all_mantel_tests <- function(ps_list, output_file = "taxa_correlation/all_mantel_results.csv", log_file = "taxa_correlation/mantel_debug_log.txt") {
  library(vegan)
  library(phyloseq)
  library(dplyr)
  library(stringr)
  
  all_names <- names(ps_list)
  all_entries <- stringr::str_match(all_names, "^ps\\.([^.]+(?:_[^.]+)*)\\.(\\d+\\.?\\d*)$")
  all_df <- data.frame(
    Name = all_names,
    Group = all_entries[, 2],
    Soil = all_entries[, 3],
    stringsAsFactors = FALSE
  ) %>%
    filter(!is.na(Group) & !is.na(Soil)) %>%
    filter(!grepl("unidentified", Group, ignore.case = TRUE),
           !Group %in% c("Algae", "Plants"))
  
  all_df$Soil <- as.numeric(all_df$Soil)
  all_groups <- unique(all_df$Group)
  all_soils <- unique(all_df$Soil)
  
  results <- list()
  log_messages <- c()
  
  for (base_group in all_groups) {
    for (soil in all_soils) {
      base_name <- paste0("ps.", base_group, ".", soil)
      if (!base_name %in% names(ps_list)) {
        log_messages <- c(log_messages, paste("Skip:", base_name, "not found"))
        next
      }
      ps_base <- ps_list[[base_name]]
      
      for (comp_group in setdiff(all_groups, base_group)) {
        comp_name <- paste0("ps.", comp_group, ".", soil)
        if (!comp_name %in% names(ps_list)) {
          log_messages <- c(log_messages, paste("Skip:", comp_name, "not found"))
          next
        }
        ps_comp <- ps_list[[comp_name]]
        
        common_samples <- intersect(sample_names(ps_base), sample_names(ps_comp))
        if (length(common_samples) < 5) {
          log_messages <- c(log_messages, paste("Skip:", base_group, "vs", comp_group, "at", soil, "- <5 common samples"))
          next
        }
        
        # 2.
        otu1 <- as(otu_table(ps_base), "matrix")
        otu2 <- as(otu_table(ps_comp), "matrix")
        if (taxa_are_rows(ps_base)) otu1 <- t(otu1)
        if (taxa_are_rows(ps_comp)) otu2 <- t(otu2)
        
        # 3. 
        otu1_common <- otu1[common_samples, , drop = FALSE]
        otu2_common <- otu2[common_samples, , drop = FALSE]
        
        # 4.
        keep_samples <- common_samples[
          rowSums(otu1_common) > 0 & rowSums(otu2_common) > 0
        ]
        if (length(keep_samples) < 5) {
          log_messages <- c(log_messages, paste("Skip:", base_group, "vs", comp_group, "at", soil, "- final common samples too few:", length(keep_samples)))
          next
        }
        
        # 5.
        otu1_final <- otu1[keep_samples, , drop = FALSE]
        otu2_final <- otu2[keep_samples, , drop = FALSE]
        
        # 6. Mantel test
        tryCatch({
          dist1 <- vegdist(otu1_final, method = "bray")
          dist2 <- vegdist(otu2_final, method = "bray")
          mantel_res <- mantel(dist1, dist2, permutations = 999)
          
          results[[paste(base_group, comp_group, soil, sep = "_")]] <- data.frame(
            Base_Group = base_group,
            Compare_Group = comp_group,
            Soil_Mass = soil,
            Mantel_r = mantel_res$statistic,
            P_value = mantel_res$signif,
            N = length(keep_samples)
          )
          log_messages <- c(log_messages, paste("Success:", base_group, "vs", comp_group, "at", soil, "- N =", length(keep_samples)))
        }, error = function(e) {
          log_messages <- c(log_messages, paste("ERROR:", base_group, "vs", comp_group, "at", soil, "-", e$message))
        })
      }
    }
  }
  
  writeLines(log_messages, log_file)
  result_df <- bind_rows(results)
  write.csv(result_df, output_file, row.names = FALSE)
  return(result_df)
}
# run the mantel tests
mantel_all_df <- run_all_mantel_tests(ps_split_list)

# add correction to mantel tests

library(dplyr)
library(stringr)

mantel_df <- read.csv("taxa_correlation/all_mantel_results.csv")

mantel_df_clean <- mantel_df %>%
  rowwise() %>%
  mutate(pair = paste(sort(c(trimws(Base_Group), trimws(Compare_Group))), collapse = " vs ")) %>%
  ungroup() %>%
  distinct(pair, Soil_Mass, .keep_all = TRUE)

#Benjamini-Hochberg (FDR) 
mantel_df_clean <- mantel_df_clean %>%
  mutate(P_adj = p.adjust(P_value, method = "BH"))

mantel_sig_fdr <- mantel_df_clean %>%
  filter(P_adj <= 0.05) %>%
  arrange(pair, Soil_Mass)

cat("Number of significant correlations after FDR correction:", nrow(mantel_sig_fdr), "\n")
print(mantel_sig_fdr %>% select(pair, Soil_Mass, Mantel_r, P_value, P_adj))

write.csv(mantel_df_clean, "taxa_correlation/mantel_ALL_FDR_corrected.csv", row.names = FALSE)
write.csv(mantel_sig_fdr, "taxa_correlation/mantel_significant_FDR_by_soilmass.csv", row.names = FALSE)


# # see what group pairs are significant and extract them as the table in the manuscript
# mantel_df <- read.csv("taxa_correlation/all_mantel_results.csv")
# mantel_sig <- mantel_df[mantel_df$P_value <= 0.05, ]
# # Generate unique group pairs (order-independent)
# mantel_sig <- mantel_sig %>%
#   mutate(pair = apply(select(., Base_Group, Compare_Group), 1,
#                       function(x) paste(sort(trimws(x)), collapse = " vs ")))
# # Remove fully duplicated rows
# mantel_sig_unique <- mantel_sig %>%
#   distinct(pair, Soil_Mass, .keep_all = TRUE)
# # Sort by pair and soil mass
# mantel_sig_unique <- mantel_sig_unique %>%
#   arrange(pair, Soil_Mass)
# # View selected output
# mantel_sig_unique %>%
#   select(pair, Soil_Mass, Mantel_r, P_value)
# 
# write.csv(mantel_sig_unique, "mantel_significant_by_soilmass.csv", row.names = FALSE)

# the following analyses won't be needed as only few pairs are significant 
# thus can't do meaningful stats

# correlation plot
# library(tidyverse)
# library(corrplot)
# library(readr)
# 
# mantel_df <- read.csv("taxa_correlation/all_mantel_results.csv")
# size_info <- read.csv("body_size_info.csv") 
# 
# trend_df <- mantel_df %>%
#   mutate(log2_Soil_Mass = log2(Soil_Mass)) %>% 
#   group_by(Base_Group, Compare_Group) %>%
#   summarise(
#     cor_test = list(cor.test(log2_Soil_Mass, Mantel_r, method = "pearson")),
#     .groups = "drop"
#   ) %>%
#   mutate(
#     cor_coef = map_dbl(cor_test, ~ .x$estimate),
#     p_val    = map_dbl(cor_test, ~ .x$p.value)
#   ) %>%
#   select(-cor_test)
# 
# trend_df <- trend_df %>%
#   left_join(size_info %>% select(Group, SizeRank_base = SizeRank), by = c("Base_Group" = "Group")) %>%
#   left_join(size_info %>% select(Group, SizeRank_compare = SizeRank), by = c("Compare_Group" = "Group"))
# 
# ordered_groups <- trend_df %>%
#   select(Base_Group, SizeRank_base) %>%
#   distinct() %>%
#   bind_rows(trend_df %>% select(Base_Group = Compare_Group, SizeRank_base = SizeRank_compare) %>% distinct()) %>%
#   distinct() %>%
#   arrange(SizeRank_base) %>%
#   pull(Base_Group)
# 
# sig_df_unique <- trend_df %>%
#   mutate(
#     Group_A = pmin(Base_Group, Compare_Group),
#     Group_B = pmax(Base_Group, Compare_Group)
#   ) %>%
#   distinct(Group_A, Group_B, .keep_all = TRUE)
# 
# make_symmetric_matrix <- function(df, value_col, ordered_groups) {
#   mat_wide <- df %>%
#     select(Group_A, Group_B, !!sym(value_col)) %>%
#     pivot_wider(names_from = Group_B, values_from = !!sym(value_col)) %>%
#     column_to_rownames("Group_A") %>%
#     as.matrix()
# 
#   mat_sym <- matrix(NA, nrow = length(ordered_groups), ncol = length(ordered_groups),
#                     dimnames = list(ordered_groups, ordered_groups))
#   for (i in 1:nrow(mat_wide)) {
#     for (j in 1:ncol(mat_wide)) {
#       g1 <- rownames(mat_wide)[i]
#       g2 <- colnames(mat_wide)[j]
#       if (!is.na(mat_wide[i, j])) {
#         mat_sym[g1, g2] <- mat_wide[i, j]
#         mat_sym[g2, g1] <- mat_wide[i, j]
#       }
#     }
#   }
#   return(mat_sym)
# }
# 
# 
# cor_mat <- make_symmetric_matrix(sig_df_unique, "cor_coef", ordered_groups)
# p_mat   <- make_symmetric_matrix(sig_df_unique, "p_val", ordered_groups)
# pdf("taxa_correlation/correlogram.pearson.pdf", width = 8, height = 8)
# 
# corrplot(cor_mat,
#          method = "color",
#          type = "lower",
#          tl.col = "black",
#          tl.cex = 0.8,
#          number.cex = 0.7,
#          addCoef.col = "black",
#          col = colorRampPalette(c("#383788", "white", "#FFDD71"))(200),
#          diag = FALSE,
#          cl.ratio = 0.2,
#          p.mat = p_mat,   
#          sig.level = c(0.001, 0.01, 0.05),      
#          insig = "label_sig",                    
#          pch.cex = 1.2,
#          pch.col = "black")
# dev.off()
# 
# pdf("taxa_correlation/relation.pdf", width = 15 , height = 15)
# mantel_df %>%
#   mutate(pair = paste(Base_Group, Compare_Group, sep = " vs ")) %>%
#   ggplot(aes(x = log2(Soil_Mass), y = Mantel_r)) +
#   geom_point(alpha = 0.7) +
#   geom_smooth(method = "lm", se = TRUE, color = "red") +
#   facet_grid(Base_Group ~ Compare_Group) +
#   theme_bw(base_size = 12)
# dev.off()


#09 iNEXT saturation ###########
library(phyloseq)
library(iNEXT)
library(dplyr)
library(readr)
library(ggplot2)

generate_inext_semilog_with_glm <- function(physeq_obj, 
                                            glm_richness_file = "taxa_richness.upd/richness_glm_results.csv",
                                            glm_shannon_file = "taxa_exp_shannon.upd/exp_shannon_glm_results.csv",
                                            glm_simpson_file = "taxa_simpson.upd/simpson_glm_results.csv",
                                            output_dir = "taxa.inext.semilog") {
  
  if (!dir.exists(output_dir)) dir.create(output_dir)
  plot_dir <- file.path(output_dir, "inext_classic_plots")
  if (!dir.exists(plot_dir)) dir.create(plot_dir)
  
  log_file <- file.path(output_dir, "inext_semilog_log.txt")
  cat("iNEXT Semi-Log Interpolation Analysis (GLM Guided) started\n", file = log_file)
  
  # 1. Attempt to load GLM results to act as "gatekeepers"
  glm_results <- list()
  if (file.exists(glm_richness_file)) glm_results[["q0"]] <- read_csv(glm_richness_file, show_col_types = FALSE)
  if (file.exists(glm_shannon_file))  glm_results[["q1"]] <- read_csv(glm_shannon_file, show_col_types = FALSE)
  if (file.exists(glm_simpson_file))  glm_results[["q2"]] <- read_csv(glm_simpson_file, show_col_types = FALSE)
  
  body_size_info <- tryCatch(read_csv("body_size_info.csv", show_col_types = FALSE), error = function(e) NULL)
  
  all_groups <- unique(as.data.frame(tax_table(physeq_obj))$Group)
  exclude_list <- c("Algae", "Plants", "unidentified", "Arthropoda_unidentified")
  groups_to_run <- setdiff(all_groups, exclude_list)
  
  results_list <- list()
  
  # Helper function to check for significant mass effect
  check_mass_effect <- function(grp, q_level) {
    if (is.null(glm_results[[q_level]])) return(TRUE) # Default to TRUE if GLM file is missing
    res <- glm_results[[q_level]] %>% filter(Group == grp)
    if (nrow(res) == 0) return(FALSE)
    # Strict GLM criteria: significant (P < 0.05) and positive slope (Slope > 0)
    if (res$P_value < 0.05 && res$Slope > 0) return(TRUE)
    return(FALSE)
  }
  
  for (grp in groups_to_run) {
    tax_df <- as.data.frame(tax_table(physeq_obj))
    grp_taxa <- rownames(tax_df[tax_df$Group == grp, ])
    if (length(grp_taxa) == 0) next
    
    ps.grp <- prune_taxa(grp_taxa, physeq_obj)
    ps.grp <- filter_taxa(ps.grp, function(x) sum(x > 0) > 0, prune = TRUE)
    
    # Define Core/Marginal status
    sample_reads <- sample_sums(ps.grp)
    is_core <- TRUE
    if (length(sample_reads) < 5) is_core <- FALSE
    sorted_reads <- sort(sample_reads)
    if (sum(sorted_reads[1:5] < 100) == 5) is_core <- FALSE
    status_tag <- ifelse(is_core, "Core", "Marginal")
    
    cat("  Running:", grp, "[", status_tag, "]\n", file = log_file, append = TRUE)
    
    sample_df <- data.frame(sample_data(ps.grp), check.names = FALSE)
    sample_df$soil_g <- as.numeric(sample_df$soil_g)
    
    max_mass <- max(sample_df$soil_g, na.rm = TRUE)
    max_samples <- rownames(sample_df[sample_df$soil_g == max_mass, ])
    
    otu_mat <- as(otu_table(ps.grp), "matrix")
    if (!taxa_are_rows(ps.grp)) otu_mat <- t(otu_mat)
    
    # --- Phase 1: Generate classic iNEXT plots using pooled samples ---
    pool_vec <- rowSums(otu_mat)
    pool_vec <- pool_vec[pool_vec > 0]
    
    if (length(pool_vec) >= 2) {
      inext_for_plot <- tryCatch(
        iNEXT(list(sp = pool_vec), q = c(0, 1, 2), datatype = "abundance", nboot = 100),
        error = function(e) NULL
      )
      
      if (!is.null(inext_for_plot)) {
        p_inext <- ggiNEXT(inext_for_plot, type = 1, facet.var = "Order.q") + 
          theme_bw(base_size = 12) +
          labs(title = paste("iNEXT Classic Accumulation:", grp)) +
          theme(legend.position = "none")
        
        ggsave(file.path(plot_dir, paste0(grp, "_iNEXT_classic.pdf")), plot = p_inext, width = 9, height = 4)
      }
    }
    
    if (length(max_samples) == 0) next
    
    # --- Phase 2: Execute Semi-log Interpolation & Asymptote Calculation ---
    
    # 2.1 Fetch GLM outcomes
    has_effect_q0 <- check_mass_effect(grp, "q0")
    has_effect_q1 <- check_mass_effect(grp, "q1")
    has_effect_q2 <- check_mass_effect(grp, "q2")
    
    # 2.2 Calculate 32g iNEXT ceiling unconditionally for all groups
    asy_q0_list <- c(); asy_q1_list <- c(); asy_q2_list <- c()
    se_q0_list <- c(); se_q1_list <- c(); se_q2_list <- c()
    
    for (s in max_samples) {
      vec <- otu_mat[, s]
      vec <- vec[vec > 0]
      if (length(vec) < 2) next 
      
      tmp_res <- tryCatch(
        iNEXT(list(sp = vec), q = c(0, 1, 2), datatype = "abundance", nboot = 100), 
        error = function(e) return(NULL)
      )
      
      if (!is.null(tmp_res)) {
        asy_table <- tmp_res$AsyEst
        asy_q0_list <- c(asy_q0_list, asy_table$Estimator[asy_table$Diversity == "Species richness"])
        asy_q1_list <- c(asy_q1_list, asy_table$Estimator[asy_table$Diversity == "Shannon diversity"])
        asy_q2_list <- c(asy_q2_list, asy_table$Estimator[asy_table$Diversity == "Simpson diversity"])
        se_q0_list <- c(se_q0_list, asy_table$s.e.[asy_table$Diversity == "Species richness"])
        se_q1_list <- c(se_q1_list, asy_table$s.e.[asy_table$Diversity == "Shannon diversity"])
        se_q2_list <- c(se_q2_list, asy_table$s.e.[asy_table$Diversity == "Simpson diversity"])
      }
    }
    
    # 2.3 Calculate empirical diversities
    calc_hill <- function(vec, q) {
      vec <- vec[vec > 0]
      if (length(vec) == 0) return(0)
      if (q == 0) return(length(vec))
      p <- vec / sum(vec)
      if (q == 1) return(exp(-sum(p * log(p))))
      if (q == 2) return(1 / sum(p^2))
    }
    
    sample_df$obs_q0 <- apply(otu_mat, 2, calc_hill, q = 0)
    sample_df$obs_q1 <- apply(otu_mat, 2, calc_hill, q = 1)
    sample_df$obs_q2 <- apply(otu_mat, 2, calc_hill, q = 2)
    
    mass_summary <- sample_df %>%
      filter(!is.na(soil_g)) %>%
      group_by(soil_g) %>%
      summarize(
        mean_q0 = mean(obs_q0), mean_q1 = mean(obs_q1), mean_q2 = mean(obs_q2), .groups = "drop"
      ) %>%
      arrange(soil_g)
    
    # 2.4 Semi-log interpolation function (Now preserves Asymptote when GLM fails)
    get_rec_mass_log <- function(has_effect, mass_df, metric_col, asy_list, se_list) {
      if (length(asy_list) == 0) return(list(mean = Inf, lower = Inf, upper = Inf, asy_mean = NA, asy_se = NA))
      
      asy_mean <- mean(asy_list)
      asy_se <- mean(se_list)
      
      # If no mass effect, return valid Asymptote but Inf mass
      if (!has_effect) return(list(mean = Inf, lower = Inf, upper = Inf, asy_mean = asy_mean, asy_se = asy_se))
      
      obs_means <- mass_df[[metric_col]]
      masses <- mass_df$soil_g
      
      if (max(obs_means, na.rm = TRUE) < (asy_mean * 0.95)) {
        return(list(mean = Inf, lower = Inf, upper = Inf, asy_mean = asy_mean, asy_se = asy_se)) 
      }
      
      log_masses <- log(masses)
      calc_interp <- function(target) {
        tryCatch(exp(approx(x = obs_means, y = log_masses, xout = target)$y), error = function(e) NA)
      }
      
      mass_mean  <- calc_interp(asy_mean * 0.95)
      mass_lower <- calc_interp((asy_mean - asy_se) * 0.95)
      mass_upper <- calc_interp((asy_mean + asy_se) * 0.95)
      
      if (is.na(mass_mean)) mass_mean <- min(masses[obs_means >= (asy_mean * 0.95)])
      if (is.na(mass_lower)) mass_lower <- mass_mean
      if (is.na(mass_upper)) mass_upper <- mass_mean
      
      return(list(mean = mass_mean, lower = mass_lower, upper = mass_upper, asy_mean = asy_mean, asy_se = asy_se))
    }
    
    rec_q0 <- get_rec_mass_log(has_effect_q0, mass_summary, "mean_q0", asy_q0_list, se_q0_list)
    rec_q1 <- get_rec_mass_log(has_effect_q1, mass_summary, "mean_q1", asy_q1_list, se_q1_list)
    rec_q2 <- get_rec_mass_log(has_effect_q2, mass_summary, "mean_q2", asy_q2_list, se_q2_list)
    
    # 2.5 Format Output
    format_asy_str <- function(rec) {
      if (is.na(rec$asy_mean)) return("N/A")
      sprintf("%.1f ± %.1f", rec$asy_mean, rec$asy_se)
    }
    
    format_mass_str <- function(rec, has_effect) {
      if (!has_effect) return("No mass effect")
      if (is.infinite(rec$mean)) return("> 32 g")
      sprintf("%.2f g [%.2f - %.2f]", rec$mean, min(rec$lower, rec$upper), max(rec$lower, rec$upper))
    }
    
    results_list[[grp]] <- data.frame(
      Group = grp,
      Data_Quality = status_tag,
      Is_Core = is_core,
      Asy_Richness_SE = format_asy_str(rec_q0),
      Rec_Mass_Richness = format_mass_str(rec_q0, has_effect_q0), 
      Asy_Shannon_SE = format_asy_str(rec_q1),
      Rec_Mass_Shannon = format_mass_str(rec_q1, has_effect_q1), 
      Asy_Simpson_SE = format_asy_str(rec_q2),
      Rec_Mass_Simpson = format_mass_str(rec_q2, has_effect_q2)
    )
  }
  
  if (length(results_list) == 0) stop("No data generated.")
  
  # --- Phase 3: Final Sorting and Merging ---
  final_master_table <- bind_rows(results_list)
  
  if (!is.null(body_size_info)) {
    final_master_table <- final_master_table %>% 
      left_join(body_size_info, by = "Group") %>%
      arrange(desc(Is_Core), SizeRank) %>%
      select(Group, Data_Quality, SizeRank, meta_grp, Asy_Richness_SE, Rec_Mass_Richness, Asy_Shannon_SE, Rec_Mass_Shannon, Asy_Simpson_SE, Rec_Mass_Simpson)
  } else {
    final_master_table <- final_master_table %>% 
      arrange(desc(Is_Core), Group) %>%
      select(-Is_Core)
  }
  
  write_csv(final_master_table, file.path(output_dir, "Master_Summary_Table_iNEXT_GLM_Guided.csv"))
  cat("Success! Master table and classic iNEXT plots exported to:", output_dir, "\n")
  return(final_master_table)
}

master_results <- generate_inext_semilog_with_glm(ps.emp.sub)


# DISREGARD: saturation mass calculation #####
analyze_group_saturation_summary <- function(
    physeq_obj,
    output_dir = "saturation_summary_only",
    calc_90 = TRUE,
    calc_95 = TRUE
){
  if (!dir.exists(output_dir)) dir.create(output_dir)
  
  log_file <- file.path(output_dir, "saturation_log.txt")
  cat("Saturation summary started at ", Sys.time(), "\n", file = log_file)
  
  if (!file.exists("body_size_info.csv")) {
    stop("body_size_info.csv not found in working directory!")
  }
  body_info <- readr::read_csv("body_size_info.csv")
  
  # === Get all groups ===
  groups <- unique(as.data.frame(tax_table(physeq_obj))$Group)
  
  results_list <- list()
  
  for (grp in groups) {
    cat("Analyzing group:", grp, "\n", file = log_file, append = TRUE)
    
    tax_df <- as.data.frame(tax_table(physeq_obj))
    grp_taxa <- rownames(tax_df[tax_df$Group == grp, ])
    
    if (length(grp_taxa) == 0) {
      cat("  No taxa found → skip\n", file = log_file, append = TRUE)
      next
    }
    
    ps.grp <- prune_taxa(grp_taxa, physeq_obj)
    ps.grp <- filter_taxa(ps.grp, function(x) sum(x > 0) > 0, prune = TRUE)
    
    sample_reads <- sample_sums(ps.grp)
    sorted_reads <- sort(sample_reads)
    
    if (length(sample_reads) < 5) {
      cat("  <5 samples → skip\n", file = log_file, append = TRUE)
      next
    }
    if (sum(sorted_reads[1:5] < 100) == 5) {
      cat("  First 5 samples <100 reads → skip\n", file = log_file, append = TRUE)
      next
    }
    
    rare_depth <- min(sorted_reads[sorted_reads >= 100])
    if (is.infinite(rare_depth)) {
      cat("  No sample >=100 reads → skip\n", file = log_file, append = TRUE)
      next
    }
    
    ps.rar <- tryCatch(
      suppressMessages(
        rarefy_even_depth(ps.grp, sample.size = rare_depth, rngseed = 1, verbose = FALSE)
      ),
      error = function(e){
        cat("  Rarefaction error: ", e$message, "\n", file = log_file, append = TRUE)
        return(NULL)
      }
    )
    if (is.null(ps.rar)) next
    
    alpha_df <- suppressMessages(microbiome::alpha(ps.rar, index = "all"))
    sample_df <- data.frame(sample_data(ps.rar))
    dat <- cbind(sample_df, alpha_df)
    
    if (!"soil_g" %in% colnames(dat)) {
      cat("  soil_g missing → skip\n", file = log_file, append = TRUE)
      next
    }
    
    dat$soil_g <- suppressWarnings(as.numeric(dat$soil_g))
    dat <- dat[!is.na(dat$soil_g), ]
    
    if (nrow(dat) < 4) {
      cat("  <4 valid samples → skip\n", file = log_file, append = TRUE)
      next
    }
    
    fit_model <- tryCatch(
      nls(
        observed ~ a * soil_g / (b + soil_g),
        data = dat,
        start = list(a = max(dat$observed), b = median(dat$soil_g))
      ),
      error = function(e){
        cat("  Model fitting failed: ", e$message, "\n", file = log_file, append = TRUE)
        return(NULL)
      }
    )
    
    if (is.null(fit_model)) {
      # Save non-converged record
      results_list[[grp]] <- data.frame(
        Group = grp,
        Converged = FALSE
      )
      next
    }
    
    coef_vals <- coef(fit_model)
    a <- coef_vals["a"]
    b <- coef_vals["b"]
    
    summ <- summary(fit_model)
    
    # parameter significance
    pa <- summ$parameters["a","Pr(>|t|)"]
    pb <- summ$parameters["b","Pr(>|t|)"]
    
    # residual-based goodness of fit
    rss <- sum(residuals(fit_model)^2)
    tss <- sum((dat$observed - mean(dat$observed))^2)
    pseudo_r2 <- 1 - rss/tss
    
    # AIC
    aic_val <- AIC(fit_model)
    
    # saturation soil mass
    Mass_90 <- if (calc_90) 9 * b else NA
    Mass_95 <- if (calc_95) 19 * b else NA
    
    results_list[[grp]] <- data.frame(
      Group = grp,
      Converged = TRUE,
      a_saturation = a,
      b_half = b,
      pa = pa,
      pb = pb,
      RSS = rss,
      AIC = aic_val,
      Pseudo_R2 = pseudo_r2,
      Mass_90 = Mass_90,
      Mass_95 = Mass_95,
      N = nrow(dat)
    )
  }
  
  summary_df <- bind_rows(results_list)
  
  summary_df2 <- summary_df %>%
    left_join(body_info, by = "Group") %>%
    arrange(SizeRank) %>%
    mutate(
      meta_grp = factor(meta_grp, levels = c("micro", "meso", "macro")),
      Group = factor(Group, levels = unique(Group))  # ordered factor
    )
  
  out_csv <- file.path(output_dir, "saturation_summary.csv")
  write_csv(summary_df2, out_csv)
  
  cat("Summary saved to ", out_csv, "\n", file = log_file, append = TRUE)
  cat("Saturation summary completed at ", Sys.time(), "\n", file = log_file, append = TRUE)
  
  return(summary_df2)
}

sat <- analyze_group_saturation_summary( ps.emp.sub, output_dir = "taxa_saturation_summary")


plot_group_saturation_curves <- function(
    physeq_obj,
    summary_csv = "taxa_saturation_summary/saturation_summary.csv",
    output_dir = "saturation_plots"
){
  if (!dir.exists(output_dir)) dir.create(output_dir)
  
  sat <- read.csv(summary_csv)
  
  for (i in 1:nrow(sat)) {
    
    grp <- sat$Group[i]
    a  <- sat$a_saturation[i]
    b  <- sat$b_half[i]
    
    cat("Plotting:", grp, "\n")
    
    # Subset taxa
    tax_df <- as.data.frame(tax_table(physeq_obj))
    grp_taxa <- rownames(tax_df[tax_df$Group == grp, ])
    ps.grp <- prune_taxa(grp_taxa, physeq_obj)
    ps.grp <- filter_taxa(ps.grp, function(x) sum(x > 0) > 0, prune = TRUE)
    
    alpha_df <- microbiome::alpha(ps.grp, index = "all")
    sample_df <- data.frame(sample_data(ps.grp))
    dat <- cbind(sample_df, alpha_df)
    
    dat$soil_g <- suppressWarnings(as.numeric(dat$soil_g))
    dat <- dat[!is.na(dat$soil_g), ]
    
    if (nrow(dat) < 3) {
      cat("  Not enough valid samples → skipping plot\n")
      next
    }
    
    # Predicted curve data
    newdat <- data.frame(
      newx = seq(min(dat$soil_g), max(dat$soil_g), length.out = 300)
    )
    newdat$pred <- a * newdat$newx / (b + newdat$newx)
    
    # Plot
    p <- ggplot() +
      geom_point(data = dat, aes(soil_g, observed), size = 3, alpha = 0.8) +
      geom_line(data = newdat, aes(x = newx, y = pred), color = "blue", linewidth = 1) +
      scale_x_continuous(trans = "log2") +
      theme_classic(base_size = 14) +
      labs(
        title = paste0("Saturation Curve - ", grp),
        x = "Soil mass (g, log2 scale)",
        y = "Observed ASVs"
      ) +
      annotate("text",
               x = max(dat$soil_g),
               y = max(dat$observed),
               label = paste0(
                 "a = ", round(a,2), "\n",
                 "b = ", round(b,2)
               ),
               hjust = 1.1, vjust = 1.1,
               size = 5, fontface = "bold")
    
    ggsave(file.path(output_dir, paste0("saturation_", grp, ".pdf")),
           p, width = 5, height = 5)
  }
  
  cat("All group plots saved in:", output_dir, "\n")
}
plot_group_saturation_curves(physeq_obj = ps.emp.sub, summary_csv = "taxa_saturation_summary/saturation_summary.csv", output_dir = "saturation_plots")

# 0801 group richness saturation analysis ##########
library(phyloseq)
library(tidyverse)
library(microbiome)
library(patchwork)
library(metafor)

analyze_saturation_nls_final <- function(physeq_obj, output_dir = "taxa.rich.saturation") {
  
  # --- 1. Setup and Data Preparation ---
  if (!dir.exists(output_dir)) dir.create(output_dir)
  plot_dir <- file.path(output_dir, "plots_pdf")
  if (!dir.exists(plot_dir)) dir.create(plot_dir)
  
  # Load body size metadata
  if (file.exists("body_size_info.csv")) {
    body_size_info <- read_csv("body_size_info.csv", show_col_types = FALSE)
  } else {
    stop("Error: 'body_size_info.csv' not found.")
  }
  
  if (!"SizeRank" %in% colnames(body_size_info)) {
    stop("Error: 'SizeRank' column missing in body_size_info.csv.")
  }
  
  log_file <- file.path(output_dir, "analysis_log.txt")
  cat("Analysis started at ", as.character(Sys.time()), "\n", file = log_file)
  
  # Define groups to run (excluding specific taxa)
  all_groups <- unique(as.data.frame(tax_table(physeq_obj))$Group)
  exclude_list <- c("Algae", "Plants", "unidentified", "Arthropoda_unidentified")
  groups_to_run <- setdiff(all_groups, exclude_list)
  
  cat("Groups to analyze:", length(groups_to_run), "\n", file = log_file, append = TRUE)
  results_list <- list()
  
  # --- 2. Iterative Analysis (Rarefaction + NLS Modeling) ---
  for (grp in groups_to_run) {
    
    # A. Data Extraction
    tax_table_df <- as.data.frame(tax_table(physeq_obj), stringsAsFactors = FALSE)
    grp_taxa <- rownames(tax_table_df[tax_table_df$Group == grp, ])
    
    if (length(grp_taxa) == 0) next
    
    ps.grp <- prune_taxa(grp_taxa, physeq_obj)
    ps.grp <- filter_taxa(ps.grp, function(x) sum(x > 0) > 0, prune = TRUE)
    
    # B. Rarefaction Logic
    sample_reads <- sample_sums(ps.grp)
    if (length(sample_reads) < 5) next
    
    sorted_reads <- sort(sample_reads)
    if (sum(sorted_reads[1:5] < 100) == 5) next
    
    rarefy_depth <- min(sorted_reads[sorted_reads >= 100])
    if (is.infinite(rarefy_depth)) next
    
    cat("  Processing:", grp, "| Depth:", rarefy_depth, "\n", file = log_file, append = TRUE)
    
    ps.grp.rar <- tryCatch(
      rarefy_even_depth(ps.grp, sample.size = rarefy_depth, rngseed = 1, verbose = FALSE),
      error = function(e) return(NULL)
    )
    if (is.null(ps.grp.rar)) next
    
    # C. Alpha Diversity & Data Prep
    grp.alpha <- microbiome::alpha(ps.grp.rar, index = "observed")
    sample_df <- data.frame(sample_data(ps.grp.rar), stringsAsFactors = FALSE, check.names = FALSE)
    
    if (!"soil_g" %in% colnames(sample_df)) next
    
    data_fit <- cbind(sample_df, grp.alpha) %>% 
      select(soil_g, observed) %>% 
      filter(!is.na(soil_g), !is.na(observed))
    
    if (nrow(data_fit) < 5) next
    
    # D. NLS Modeling (Michaelis-Menten with constraints)
    start_vmax <- max(data_fit$observed) * 1.1
    start_km <- mean(data_fit$soil_g)
    
    fit_nls <- tryCatch(
      nls(observed ~ (Vmax * soil_g) / (Km + soil_g), 
          data = data_fit,
          start = list(Vmax = start_vmax, Km = start_km),
          algorithm = "port",          
          lower = c(Vmax = 0, Km = 0), 
          control = nls.control(maxiter = 100, warnOnly = TRUE)
      ),
      error = function(e) return(NULL)
    )
    
    if (is.null(fit_nls)) {
      cat("  NLS Fit Failed for", grp, "\n", file = log_file, append = TRUE); next
    }
    
    # E. Statistics Extraction
    coefs <- coef(fit_nls)
    param_stats <- summary(fit_nls)$coefficients 
    
    # Saturation Mass (95%) = 19 * Km; SE propagated
    sat_95 <- 19 * coefs["Km"]
    sat_95_se <- 19 * param_stats["Km", "Std. Error"]
    
    # Pseudo-R2
    rss <- sum(resid(fit_nls)^2)
    tss <- sum((data_fit$observed - mean(data_fit$observed))^2)
    pseudo_r2 <- 1 - (rss / tss)
    
    # Status Determination
    max_soil <- max(data_fit$soil_g)
    status <- "Saturated"
    if (sat_95 > max_soil) status <- "Not Saturated"
    if (sat_95 > max_soil * 50) status <- "Linear/Unbounded" 
    
    results_list[[grp]] <- data.frame(
      Group = grp,
      Rarefy_Depth = rarefy_depth,
      Vmax = coefs["Vmax"],
      Vmax_SE = param_stats["Vmax", "Std. Error"],
      Sat_Mass_95 = sat_95,
      Sat_Mass_SE = sat_95_se,
      Pseudo_R2 = pseudo_r2,
      Status = status
    )
    
    # F. Individual Plotting (PDF)
    pred_x <- seq(0, max(max_soil, min(sat_95, max_soil*1.5)), length.out = 100)
    pred_y <- (coefs["Vmax"] * pred_x) / (coefs["Km"] + pred_x)
    pred_df <- data.frame(soil_g = pred_x, observed = pred_y)
    
    p <- ggplot(data_fit, aes(x = soil_g, y = observed)) +
      geom_point(size = 3, alpha = 0.6, color = "black") +
      geom_line(data = pred_df, color = "#377EB8", linewidth = 1) +
      {if(sat_95 < max(pred_x)) geom_vline(xintercept = sat_95, linetype="dashed", color="#E41A1C")} +
      labs(title = grp, 
           subtitle = paste0("R2=", round(pseudo_r2, 2), " | Sat(95%)=", round(sat_95, 2), "g"),
           x = "Soil Mass (g)", y = "Observed ASVs") +
      theme_classic(base_size = 12) +
      theme(plot.title = element_text(face="bold", hjust=0.5))
    
    ggsave(file.path(plot_dir, paste0("saturation.", grp, ".nls.pdf")), 
           plot = p, width = 5, height = 5, device = "pdf")
  }
  
  # --- 3. Result Aggregation and Sorting ---
  if (length(results_list) == 0) {
    warning("No groups were successfully modeled.")
    return(NULL)
  }
  
  # Generate full results table (sorted by SizeRank)
  results_all <- bind_rows(results_list) %>%
    left_join(body_size_info, by = "Group") %>%
    filter(!Group %in% exclude_list) %>%
    filter(!is.na(meta_grp)) %>%
    arrange(SizeRank) %>%
    mutate(
      Group_clean = gsub("_", " ", Group),
      Group_Label_raw = paste0(Group_clean, "\n~", AvgSize_um, " µm"),
      Group_Label = factor(Group_Label_raw, levels = rev(unique(Group_Label_raw))),
      meta_grp = factor(meta_grp, levels = c("micro", "meso", "macro"))
    )
  
  write_csv(results_all, file.path(output_dir, "richness_nls_results_ALL.csv"))
  
  # Filter for Meta-analysis and Plotting (QC steps)
  results_filtered <- results_all %>%
    filter(Status != "Linear/Unbounded") %>%
    filter(Pseudo_R2 > 0.1) 
  
  if (nrow(results_filtered) < 2) {
    warning("Too few groups passed QC for Meta-analysis.")
    return(results_all)
  }
  
  # --- 4. Meta-Regression ---
  # No-intercept model to estimate means per group directly
  meta_mod <- rma(yi = Sat_Mass_95, sei = Sat_Mass_SE, mods = ~ meta_grp - 1, 
                  method = "REML", data = results_filtered) 
  
  coef_df <- as.data.frame(coef(summary(meta_mod)))
  found_groups <- gsub("meta_grp", "", rownames(coef_df))
  
  meta_summary <- data.frame(
    meta_grp = found_groups, 
    Estimate = coef_df$estimate,
    CI_low = coef_df$ci.lb,
    CI_high = coef_df$ci.ub,
    p = coef_df$pval
  ) %>%
    mutate(
      meta_grp = factor(meta_grp, levels = c("micro", "meso", "macro")),
      label = case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "ns"),
      meta_label = case_when(meta_grp=="micro"~"Small", meta_grp=="meso"~"Intermediate", meta_grp=="macro"~"Large")
    ) %>%
    filter(!is.na(meta_grp))
  
  write_csv(meta_summary, file.path(output_dir, "richness_meta_saturation_summary.csv"))
  
  # --- 5. Combined Plotting ---
  color_map <- c("micro" = "#4f91c3", "meso" = "#9a80b9", "macro" = "#f4a736")
  
  # Left: Forest Plot
  p_main <- ggplot(results_filtered, aes(x = Sat_Mass_95, y = Group_Label)) +
    geom_point(aes(color = meta_grp), size = 3) +
    geom_errorbarh(aes(xmin = Sat_Mass_95 - Sat_Mass_SE, 
                       xmax = Sat_Mass_95 + Sat_Mass_SE, 
                       color = meta_grp), height = 0.2) +
    scale_color_manual(values = color_map, drop = FALSE, guide = "none") +
    labs(x = "Saturation Soil Mass (95%) ± SE (g)", y = NULL, 
         title = "Sampling Effort (Richness Saturation)") +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  
  # Right: Meta-Summary Plot
  p_meta <- ggplot(meta_summary, aes(x = Estimate, y = meta_label, color = meta_grp)) +
    geom_point(size = 4, shape = 18) +
    geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.2, linewidth = 0.8) +
    scale_y_discrete(position = "right", limits = c("Large", "Intermediate", "Small")) +
    scale_color_manual(values = color_map, drop = FALSE, guide = "none") +
    labs(x = "Meta-Estimate (g)", y = NULL, title = "Size Class Summary") +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.y = element_text(size = 11, face = "bold"),
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank()
    ) +
    geom_text(aes(x = CI_high, label = label), hjust = -0.2, vjust = -0.5)
  
  final_plot <- p_main + p_meta + patchwork::plot_layout(widths = c(1.8, 1))
  
  ggsave(file.path(output_dir, "richness_saturation_combined.pdf"), 
         final_plot, width = 10, height = 7, device = "pdf")
  
  print(summary(meta_mod))
  cat("All Done. Results saved to:", output_dir, "\n")
  return(list(results = results_all, meta = meta_summary, plot = final_plot))
}

# Run the analysis
rich_stats <- analyze_saturation_nls_final(ps.emp.sub, output_dir = "taxa.rich.saturation")


# 0802 group shannon saturation analysis ##########
library(phyloseq)
library(tidyverse)
library(microbiome)
library(patchwork)
library(metafor)

analyze_shannon_nls_final <- function(physeq_obj, output_dir = "taxa.shannon.nls") {
  
  # --- 1. Setup and Data Preparation ---
  if (!dir.exists(output_dir)) dir.create(output_dir)
  plot_dir <- file.path(output_dir, "plots_pdf")
  if (!dir.exists(plot_dir)) dir.create(plot_dir)
  
  # Load metadata
  if (file.exists("body_size_info.csv")) {
    body_size_info <- read_csv("body_size_info.csv", show_col_types = FALSE)
  } else {
    stop("Error: 'body_size_info.csv' not found.")
  }
  
  if (!"SizeRank" %in% colnames(body_size_info)) stop("Error: 'SizeRank' missing.")
  
  log_file <- file.path(output_dir, "analysis_log.txt")
  cat("Analysis started at ", as.character(Sys.time()), "\n", file = log_file)
  
  # Define groups
  all_groups <- unique(as.data.frame(tax_table(physeq_obj))$Group)
  exclude_list <- c("Algae", "Plants", "unidentified", "Arthropoda_unidentified")
  groups_to_run <- setdiff(all_groups, exclude_list)
  
  results_list <- list()
  
  # --- 2. Iterative Analysis (Rarefaction + NLS Modeling) ---
  for (grp in groups_to_run) {
    
    # A. Data Prep
    tax_table_df <- as.data.frame(tax_table(physeq_obj), stringsAsFactors = FALSE)
    grp_taxa <- rownames(tax_table_df[tax_table_df$Group == grp, ])
    
    if (length(grp_taxa) == 0) next
    
    ps.grp <- prune_taxa(grp_taxa, physeq_obj)
    ps.grp <- filter_taxa(ps.grp, function(x) sum(x > 0) > 0, prune = TRUE)
    
    # B. Rarefaction
    sample_reads <- sample_sums(ps.grp)
    if (length(sample_reads) < 5) next
    sorted_reads <- sort(sample_reads)
    if (sum(sorted_reads[1:5] < 100) == 5) next
    rarefy_depth <- min(sorted_reads[sorted_reads >= 100])
    if (is.infinite(rarefy_depth)) next
    
    ps.grp.rar <- tryCatch(
      rarefy_even_depth(ps.grp, sample.size = rarefy_depth, rngseed = 1, verbose = FALSE),
      error = function(e) return(NULL)
    )
    if (is.null(ps.grp.rar)) next
    
    # C. Alpha Calculation (Exp Shannon)
    # Calculate raw Shannon first
    grp.alpha <- microbiome::alpha(ps.grp.rar, index = "diversity_shannon")
    sample_df <- data.frame(sample_data(ps.grp.rar), stringsAsFactors = FALSE, check.names = FALSE)
    
    if (!"soil_g" %in% colnames(sample_df)) next
    
    # Combine and Transform
    # We name the target column 'observed' to reuse the NLS logic, 
    # BUT we store exp(Shannon) in it.
    data_fit <- cbind(sample_df, grp.alpha)
    data_fit$observed <- exp(data_fit$diversity_shannon) # KEY STEP: Transform to Effective Number
    
    data_fit <- data_fit %>% 
      select(soil_g, observed) %>% 
      filter(!is.na(soil_g), !is.na(observed))
    
    if (nrow(data_fit) < 5) next
    
    # D. NLS Modeling (Michaelis-Menten)
    # Model: Exp_Shannon = (Vmax * Mass) / (Km + Mass)
    start_vmax <- max(data_fit$observed) * 1.1
    start_km <- mean(data_fit$soil_g)
    
    fit_nls <- tryCatch(
      nls(observed ~ (Vmax * soil_g) / (Km + soil_g), 
          data = data_fit,
          start = list(Vmax = start_vmax, Km = start_km),
          algorithm = "port",          
          lower = c(Vmax = 0, Km = 0), 
          control = nls.control(maxiter = 100, warnOnly = TRUE)
      ),
      error = function(e) return(NULL)
    )
    
    if (is.null(fit_nls)) {
      cat("  NLS Fit Failed for", grp, "\n", file = log_file, append = TRUE); next
    }
    
    # E. Stats Extraction
    coefs <- coef(fit_nls)
    param_stats <- summary(fit_nls)$coefficients 
    
    # Saturation Mass (95%)
    sat_95 <- 19 * coefs["Km"]
    sat_95_se <- 19 * param_stats["Km", "Std. Error"]
    
    # Pseudo-R2
    rss <- sum(resid(fit_nls)^2)
    tss <- sum((data_fit$observed - mean(data_fit$observed))^2)
    pseudo_r2 <- 1 - (rss / tss)
    
    # Status Determination
    max_soil <- max(data_fit$soil_g)
    status <- "Saturated"
    if (sat_95 > max_soil) status <- "Not Saturated"
    if (sat_95 > max_soil * 50) status <- "Linear/Unbounded" 
    
    results_list[[grp]] <- data.frame(
      Group = grp,
      Rarefy_Depth = rarefy_depth,
      Vmax = coefs["Vmax"],
      Vmax_SE = param_stats["Vmax", "Std. Error"],
      Sat_Mass_95 = sat_95,
      Sat_Mass_SE = sat_95_se,
      Pseudo_R2 = pseudo_r2,
      Status = status
    )
    
    cat("  Analyzed:", grp, "| Status:", status, "\n", file = log_file, append = TRUE)
    
    # F. Individual Plotting
    pred_x <- seq(0, max(max_soil, min(sat_95, max_soil*1.5)), length.out = 100)
    pred_y <- (coefs["Vmax"] * pred_x) / (coefs["Km"] + pred_x)
    pred_df <- data.frame(soil_g = pred_x, observed = pred_y)
    
    p <- ggplot(data_fit, aes(x = soil_g, y = observed)) +
      geom_point(size = 3, alpha = 0.6, color = "black") +
      geom_line(data = pred_df, color = "#377EB8", linewidth = 1) +
      {if(sat_95 < max(pred_x)) geom_vline(xintercept = sat_95, linetype="dashed", color="#E41A1C")} +
      labs(title = grp, 
           subtitle = paste0("R2=", round(pseudo_r2, 2), " | Sat(95%)=", round(sat_95, 2), "g"),
           x = "Soil Mass (g)", y = "Exp(Shannon) Diversity") + # Changed Label
      theme_classic(base_size = 12) +
      theme(plot.title = element_text(face="bold", hjust=0.5))
    
    ggsave(file.path(plot_dir, paste0("saturation.", grp, ".pdf")), 
           plot = p, width = 5, height = 5, device = "pdf")
  }
  
  # --- 3. Result Aggregation ---
  if (length(results_list) == 0) {
    warning("No groups were successfully modeled.")
    return(NULL)
  }
  
  # Full table
  results_all <- bind_rows(results_list) %>%
    left_join(body_size_info, by = "Group") %>%
    filter(!Group %in% exclude_list) %>%
    filter(!is.na(meta_grp)) %>%
    arrange(SizeRank) %>%
    mutate(
      Group_clean = gsub("_", " ", Group),
      Group_Label_raw = paste0(Group_clean, "\n~", AvgSize_um, " µm"),
      Group_Label = factor(Group_Label_raw, levels = rev(unique(Group_Label_raw))),
      meta_grp = factor(meta_grp, levels = c("micro", "meso", "macro"))
    )
  
  write_csv(results_all, file.path(output_dir, "shannon_nls_results_ALL.csv"))
  
  # Filter for Meta-analysis
  results_filtered <- results_all %>%
    filter(Status != "Linear/Unbounded") %>%
    filter(Pseudo_R2 > 0.1) 
  
  if (nrow(results_filtered) < 2) {
    warning("Too few groups passed QC for Meta-analysis.")
    return(results_all)
  }
  
  # --- 4. Meta-Regression ---
  meta_mod <- rma(yi = Sat_Mass_95, sei = Sat_Mass_SE, mods = ~ meta_grp - 1, 
                  method = "REML", data = results_filtered) 
  
  coef_df <- as.data.frame(coef(summary(meta_mod)))
  found_groups <- gsub("meta_grp", "", rownames(coef_df))
  
  meta_summary <- data.frame(
    meta_grp = found_groups, 
    Estimate = coef_df$estimate,
    CI_low = coef_df$ci.lb,
    CI_high = coef_df$ci.ub,
    p = coef_df$pval
  ) %>%
    mutate(
      meta_grp = factor(meta_grp, levels = c("micro", "meso", "macro")),
      label = case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "ns"),
      meta_label = case_when(meta_grp=="micro"~"Small", meta_grp=="meso"~"Intermediate", meta_grp=="macro"~"Large")
    ) %>%
    filter(!is.na(meta_grp))
  
  write_csv(meta_summary, file.path(output_dir, "shannon_meta_saturation_summary.csv"))
  
  # --- 5. Combined Plotting ---
  color_map <- c("micro" = "#4f91c3", "meso" = "#9a80b9", "macro" = "#f4a736")
  
  p_main <- ggplot(results_filtered, aes(x = Sat_Mass_95, y = Group_Label)) +
    geom_point(aes(color = meta_grp), size = 3) +
    geom_errorbarh(aes(xmin = Sat_Mass_95 - Sat_Mass_SE, 
                       xmax = Sat_Mass_95 + Sat_Mass_SE, 
                       color = meta_grp), height = 0.2) +
    scale_color_manual(values = color_map, drop = FALSE, guide = "none") +
    labs(x = "Saturation Soil Mass (95%) ± SE (g)", y = NULL, 
         title = "Sampling Effort (Exp Shannon Saturation)") +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  
  p_meta <- ggplot(meta_summary, aes(x = Estimate, y = meta_label, color = meta_grp)) +
    geom_point(size = 4, shape = 18) +
    geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.2, linewidth = 0.8) +
    scale_y_discrete(position = "right", limits = c("Large", "Intermediate", "Small")) +
    scale_color_manual(values = color_map, drop = FALSE, guide = "none") +
    labs(x = "Meta-Estimate (g)", y = NULL, title = "Size Class Summary") +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.y = element_text(size = 11, face = "bold"),
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank()
    ) +
    geom_text(aes(x = CI_high, label = label), hjust = -0.2, vjust = -0.5)
  
  final_plot <- p_main + p_meta + patchwork::plot_layout(widths = c(1.8, 1))
  
  ggsave(file.path(output_dir, "shannon_saturation_combined.pdf"), 
         final_plot, width = 10, height = 7, device = "pdf")
  
  print(summary(meta_mod))
  cat("All Done. Results in:", output_dir, "\n")
  return(list(results = results_all, meta = meta_summary, plot = final_plot))
}

shan_nls_results <- analyze_shannon_nls_final(ps.emp.sub, output_dir = "taxa.shannon.saturation")


# 0803 group simpson saturation analysis ##########
library(phyloseq)
library(tidyverse)
library(microbiome)
library(patchwork)
library(metafor)

analyze_simpson_nls_final <- function(physeq_obj, output_dir = "taxa.simpson.nls") {
  
  # --- 1. Setup and Data Preparation ---
  if (!dir.exists(output_dir)) dir.create(output_dir)
  plot_dir <- file.path(output_dir, "plots_pdf")
  if (!dir.exists(plot_dir)) dir.create(plot_dir)
  
  # Load metadata
  if (file.exists("body_size_info.csv")) {
    body_size_info <- read_csv("body_size_info.csv", show_col_types = FALSE)
  } else {
    stop("Error: 'body_size_info.csv' not found.")
  }
  
  if (!"SizeRank" %in% colnames(body_size_info)) stop("Error: 'SizeRank' missing.")
  
  log_file <- file.path(output_dir, "analysis_log.txt")
  cat("Analysis started at ", as.character(Sys.time()), "\n", file = log_file)
  
  # Define groups
  all_groups <- unique(as.data.frame(tax_table(physeq_obj))$Group)
  exclude_list <- c("Algae", "Plants", "unidentified", "Arthropoda_unidentified")
  groups_to_run <- setdiff(all_groups, exclude_list)
  
  results_list <- list()
  
  # --- 2. Iterative Analysis (Rarefaction + NLS Modeling) ---
  for (grp in groups_to_run) {
    
    # A. Data Prep
    tax_table_df <- as.data.frame(tax_table(physeq_obj), stringsAsFactors = FALSE)
    grp_taxa <- rownames(tax_table_df[tax_table_df$Group == grp, ])
    
    if (length(grp_taxa) == 0) next
    
    ps.grp <- prune_taxa(grp_taxa, physeq_obj)
    ps.grp <- filter_taxa(ps.grp, function(x) sum(x > 0) > 0, prune = TRUE)
    
    # B. Rarefaction
    sample_reads <- sample_sums(ps.grp)
    if (length(sample_reads) < 5) next
    sorted_reads <- sort(sample_reads)
    if (sum(sorted_reads[1:5] < 100) == 5) next
    rarefy_depth <- min(sorted_reads[sorted_reads >= 100])
    if (is.infinite(rarefy_depth)) next
    
    ps.grp.rar <- tryCatch(
      rarefy_even_depth(ps.grp, sample.size = rarefy_depth, rngseed = 1, verbose = FALSE),
      error = function(e) return(NULL)
    )
    if (is.null(ps.grp.rar)) next
    
    # C. Alpha Calculation (Inverse Simpson)
    # Note: Inverse Simpson is already an effective number (Hill number q=2)
    # No exponentiation needed.
    grp.alpha <- microbiome::alpha(ps.grp.rar, index = "diversity_inverse_simpson")
    sample_df <- data.frame(sample_data(ps.grp.rar), stringsAsFactors = FALSE, check.names = FALSE)
    
    if (!"soil_g" %in% colnames(sample_df)) next
    
    # Combine
    data_fit <- cbind(sample_df, grp.alpha)
    # We map 'diversity_inverse_simpson' to 'observed' for consistency with other functions
    data_fit$observed <- data_fit$diversity_inverse_simpson 
    
    data_fit <- data_fit %>% 
      select(soil_g, observed) %>% 
      filter(!is.na(soil_g), !is.na(observed))
    
    if (nrow(data_fit) < 5) next
    
    # D. NLS Modeling (Michaelis-Menten)
    start_vmax <- max(data_fit$observed) * 1.1
    start_km <- mean(data_fit$soil_g)
    
    fit_nls <- tryCatch(
      nls(observed ~ (Vmax * soil_g) / (Km + soil_g), 
          data = data_fit,
          start = list(Vmax = start_vmax, Km = start_km),
          algorithm = "port",          
          lower = c(Vmax = 0, Km = 0), 
          control = nls.control(maxiter = 100, warnOnly = TRUE)
      ),
      error = function(e) return(NULL)
    )
    
    if (is.null(fit_nls)) {
      cat("  NLS Fit Failed for", grp, "\n", file = log_file, append = TRUE); next
    }
    
    # E. Stats Extraction
    coefs <- coef(fit_nls)
    param_stats <- summary(fit_nls)$coefficients 
    
    # Saturation Mass (95%)
    sat_95 <- 19 * coefs["Km"]
    sat_95_se <- 19 * param_stats["Km", "Std. Error"]
    
    # Pseudo-R2
    rss <- sum(resid(fit_nls)^2)
    tss <- sum((data_fit$observed - mean(data_fit$observed))^2)
    pseudo_r2 <- 1 - (rss / tss)
    
    # Status Determination
    max_soil <- max(data_fit$soil_g)
    status <- "Saturated"
    if (sat_95 > max_soil) status <- "Not Saturated"
    if (sat_95 > max_soil * 50) status <- "Linear/Unbounded" 
    
    results_list[[grp]] <- data.frame(
      Group = grp,
      Rarefy_Depth = rarefy_depth,
      Vmax = coefs["Vmax"],
      Vmax_SE = param_stats["Vmax", "Std. Error"],
      Sat_Mass_95 = sat_95,
      Sat_Mass_SE = sat_95_se,
      Pseudo_R2 = pseudo_r2,
      Status = status
    )
    
    cat("  Analyzed:", grp, "| Status:", status, "\n", file = log_file, append = TRUE)
    
    # F. Individual Plotting
    pred_x <- seq(0, max(max_soil, min(sat_95, max_soil*1.5)), length.out = 100)
    pred_y <- (coefs["Vmax"] * pred_x) / (coefs["Km"] + pred_x)
    pred_df <- data.frame(soil_g = pred_x, observed = pred_y)
    
    p <- ggplot(data_fit, aes(x = soil_g, y = observed)) +
      geom_point(size = 3, alpha = 0.6, color = "black") +
      geom_line(data = pred_df, color = "#377EB8", linewidth = 1) +
      {if(sat_95 < max(pred_x)) geom_vline(xintercept = sat_95, linetype="dashed", color="#E41A1C")} +
      labs(title = grp, 
           subtitle = paste0("R2=", round(pseudo_r2, 2), " | Sat(95%)=", round(sat_95, 2), "g"),
           x = "Soil Mass (g)", y = "Inverse Simpson Diversity") + # Label Changed
      theme_classic(base_size = 12) +
      theme(plot.title = element_text(face="bold", hjust=0.5))
    
    ggsave(file.path(plot_dir, paste0("saturation.", grp, ".pdf")), 
           plot = p, width = 5, height = 5, device = "pdf")
  }
  
  # --- 3. Result Aggregation ---
  if (length(results_list) == 0) {
    warning("No groups were successfully modeled.")
    return(NULL)
  }
  
  # Full table
  results_all <- bind_rows(results_list) %>%
    left_join(body_size_info, by = "Group") %>%
    filter(!Group %in% exclude_list) %>%
    filter(!is.na(meta_grp)) %>%
    arrange(SizeRank) %>%
    mutate(
      Group_clean = gsub("_", " ", Group),
      Group_Label_raw = paste0(Group_clean, "\n~", AvgSize_um, " µm"),
      Group_Label = factor(Group_Label_raw, levels = rev(unique(Group_Label_raw))),
      meta_grp = factor(meta_grp, levels = c("micro", "meso", "macro"))
    )
  
  write_csv(results_all, file.path(output_dir, "simpson_nls_results_ALL.csv"))
  
  # Filter for Meta-analysis
  results_filtered <- results_all %>%
    filter(Status != "Linear/Unbounded") %>%
    filter(Pseudo_R2 > 0.1) 
  
  if (nrow(results_filtered) < 2) {
    warning("Too few groups passed QC for Meta-analysis.")
    return(results_all)
  }
  
  # --- 4. Meta-Regression ---
  meta_mod <- rma(yi = Sat_Mass_95, sei = Sat_Mass_SE, mods = ~ meta_grp - 1, 
                  method = "REML", data = results_filtered) 
  
  coef_df <- as.data.frame(coef(summary(meta_mod)))
  found_groups <- gsub("meta_grp", "", rownames(coef_df))
  
  meta_summary <- data.frame(
    meta_grp = found_groups, 
    Estimate = coef_df$estimate,
    CI_low = coef_df$ci.lb,
    CI_high = coef_df$ci.ub,
    p = coef_df$pval
  ) %>%
    mutate(
      meta_grp = factor(meta_grp, levels = c("micro", "meso", "macro")),
      label = case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "ns"),
      meta_label = case_when(meta_grp=="micro"~"Small", meta_grp=="meso"~"Intermediate", meta_grp=="macro"~"Large")
    ) %>%
    filter(!is.na(meta_grp))
  
  write_csv(meta_summary, file.path(output_dir, "simpson_meta_saturation_summary.csv"))
  
  # --- 5. Combined Plotting ---
  color_map <- c("micro" = "#4f91c3", "meso" = "#9a80b9", "macro" = "#f4a736")
  
  p_main <- ggplot(results_filtered, aes(x = Sat_Mass_95, y = Group_Label)) +
    geom_point(aes(color = meta_grp), size = 3) +
    geom_errorbarh(aes(xmin = Sat_Mass_95 - Sat_Mass_SE, 
                       xmax = Sat_Mass_95 + Sat_Mass_SE, 
                       color = meta_grp), height = 0.2) +
    scale_color_manual(values = color_map, drop = FALSE, guide = "none") +
    labs(x = "Saturation Soil Mass (95%) ± SE (g)", y = NULL, 
         title = "Sampling Effort (Inv Simpson Saturation)") +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  
  p_meta <- ggplot(meta_summary, aes(x = Estimate, y = meta_label, color = meta_grp)) +
    geom_point(size = 4, shape = 18) +
    geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.2, linewidth = 0.8) +
    scale_y_discrete(position = "right", limits = c("Large", "Intermediate", "Small")) +
    scale_color_manual(values = color_map, drop = FALSE, guide = "none") +
    labs(x = "Meta-Estimate (g)", y = NULL, title = "Size Class Summary") +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.y = element_text(size = 11, face = "bold"),
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank()
    ) +
    geom_text(aes(x = CI_high, label = label), hjust = -0.2, vjust = -0.5)
  
  final_plot <- p_main + p_meta + patchwork::plot_layout(widths = c(1.8, 1))
  
  ggsave(file.path(output_dir, "simpson_saturation_combined.pdf"), 
         final_plot, width = 10, height = 7, device = "pdf")
  
  print(summary(meta_mod))
  cat("All Done. Results in:", output_dir, "\n")
  return(list(results = results_all, meta = meta_summary, plot = final_plot))
}

simp_nls_results <- analyze_simpson_nls_final(ps.emp.sub, output_dir = "taxa.simpson.saturation")

# 0804 table outut ##########
library(tidyverse)
library(dplyr)

generate_master_summary_clean <- function(rich_list, shan_list, simp_list, output_file = "Master_Summary_Table_Clean.csv") {
  
  # --- 1. Internal Helper Functions ---
  
  # A. Safely extract results
  get_results_df <- function(obj, name_label) {
    if (is.null(obj)) stop(paste("Error:", name_label, "object is NULL."))
    if (!is.null(obj$results_all)) return(obj$results_all)
    if (!is.null(obj$results)) return(obj$results)
    stop(paste("Error: Could not find result dataframe in", name_label))
  }
  
  # B. Minimalist R2 formatting
  # No "R2=", no spaces, removing leading zeros for <1 if desired, but 0.00 is cleaner for alignment.
  format_r2_clean <- function(x) {
    if (is.na(x)) return("NA")
    if (x < 0) return("<0")      # Shortest way to say negative
    if (x < 0.01) return("<.01") # Compact scientific notation
    return(sprintf("%.2f", x))   # Standard 2 decimals
  }
  
  # C. Generate compact conclusion string: "Mass (R2)"
  make_conclusion_str <- function(status, mass, r2, min_limit = 0.25) {
    
    r2_str <- format_r2_clean(r2)
    
    # Case 1: Not Saturated
    if (status == "Linear/Unbounded") {
      return(paste0(">Max (", r2_str, ")"))
    }
    
    # Case 2: Negative R2 (Poor Fit)
    if (r2 < 0) {
      return("Poor Fit") # Short text, no need for numbers
    }
    
    # Case 3: Saturation below detection limit
    # e.g., "Sat.(<.25) (0.05)"
    if (mass < min_limit) {
      return(paste0("Sat.(<", min_limit, ") (", r2_str, ")"))
    }
    
    # Case 4: Standard Result
    # e.g., "5.50 (0.78)"
    return(paste0(sprintf("%.2f", mass), " (", r2_str, ")"))
  }
  
  # --- 2. Data Extraction ---
  df_rich_raw <- get_results_df(rich_list, "Richness")
  df_shan_raw <- get_results_df(shan_list, "Shannon")
  df_simp_raw <- get_results_df(simp_list, "Simpson")
  
  # --- 3. Core Logic ---
  master_table <- df_rich_raw %>%
    select(Group, AvgSize_um, meta_grp, SizeRank, 
           R_Sat=Sat_Mass_95, R_R2=Pseudo_R2, R_Stat=Status) %>%
    left_join(df_shan_raw %>% select(Group, H_Sat=Sat_Mass_95, H_R2=Pseudo_R2, H_Stat=Status), by="Group") %>%
    left_join(df_simp_raw %>% select(Group, S_Sat=Sat_Mass_95, S_R2=Pseudo_R2, S_Stat=Status), by="Group") %>%
    mutate(
      
      # Generate Compact Columns
      Richness = mapply(make_conclusion_str, R_Stat, R_Sat, R_R2),
      Shannon  = mapply(make_conclusion_str, H_Stat, H_Sat, H_R2),
      Simpson  = mapply(make_conclusion_str, S_Stat, S_Sat, S_R2),
      
      # Recommendation Logic
      Rec_Mass = pmax(
        ifelse(R_Stat=="Saturated" & R_R2 >= 0, R_Sat, 0),
        ifelse(H_Stat=="Saturated" & H_R2 >= 0, H_Sat, 0),
        ifelse(S_Stat=="Saturated" & S_R2 >= 0, S_Sat, 0), 
        na.rm = TRUE
      ),
      
      Recommendation = case_when(
        R_Stat == "Linear/Unbounded" | H_Stat == "Linear/Unbounded" | S_Stat == "Linear/Unbounded" ~ "> 10 g", # Shortened
        Rec_Mass < 0.25 ~ "< 0.25 g", 
        Rec_Mass > 0 ~ paste0("~ ", ceiling(Rec_Mass), " g"),
        TRUE ~ "Check Data"
      )
    ) %>%
    arrange(SizeRank) %>% 
    select(Group, SizeRank, meta_grp, 
           Richness, 
           Shannon, 
           Simpson, 
           Rec_Mass_Suggest = Recommendation) # Renamed for clarity
  
  # --- 4. Save ---
  write_csv(master_table, output_file)
  return(master_table)
}

# --- Run ---
final_table_clean <- generate_master_summary_clean(rich_stats, shan_nls_results, simp_nls_results)


# 0805 summary plot ##########

generate_richness_final_style <- function(rich_obj, output_file = "Summary_Richness_Final_Style.pdf") {
  
  # --- 1. Helper: Extract Data ---
  get_data <- function(obj) {
    if (!is.null(obj$results_all)) return(obj$results_all)
    if (!is.null(obj$results)) return(obj$results)
    stop("Error: Could not find result dataframe.")
  }
  
  df <- get_data(rich_obj)
  
  # --- 2. Data Preparation ---
  # Filter groups
  clean_df <- df %>%
    filter(!Group %in% c("Algae", "Plants", "unidentified", "Arthropoda_unidentified"))
  
  # [Dynamic Axis Logic]
  max_valid_mass <- max(clean_df$Sat_Mass_95[clean_df$Status == "Saturated"], na.rm = TRUE)
  linear_visual_pos <- max_valid_mass * 1.10 
  
  plot_data <- clean_df %>%
    mutate(
      # Format Group Labels
      Group_clean = gsub("_", ": ", Group),
      Group_Label_raw = paste0(Group_clean, "\n~", AvgSize_um, " µm"),
      Group_Label = factor(Group_Label_raw, levels = rev(unique(Group_Label_raw[order(SizeRank)]))),
      
      meta_grp = factor(meta_grp, levels = c("micro", "meso", "macro")),
      is_linear = Status == "Linear/Unbounded",
      
      # Label Text
      Label_Text = case_when(
        is_linear ~ "> 10 g",
        Sat_Mass_95 < 0.25 ~ "< 0.25 g", 
        TRUE ~ paste0(sprintf("%.2f", Sat_Mass_95), " g")
      ),
      
      # Plot Coordinates
      Plot_Value = case_when(
        is_linear ~ linear_visual_pos,
        Sat_Mass_95 < 0.25 ~ 0.25, 
        TRUE ~ Sat_Mass_95
      ),
      
      # Error Bars
      Plot_Min = ifelse(is_linear, NA, Sat_Mass_95 - Sat_Mass_SE),
      Plot_Max = ifelse(is_linear, NA, Sat_Mass_95 + Sat_Mass_SE),
      Plot_Min = pmax(0, Plot_Min) 
    )
  
  # --- 3. Plotting ---
  color_map <- c("micro" = "#4f91c3", "meso" = "#9a80b9", "macro" = "#f4a736")
  x_limit_max <- linear_visual_pos * 1.25 
  
  p <- ggplot(plot_data, aes(x = Plot_Value, y = Group_Label)) +
    
    # A. Error Bars
    geom_errorbarh(aes(xmin = Plot_Min, xmax = Plot_Max, color = meta_grp),
                   height = 0.2, linewidth = 0.6, na.rm = TRUE) +
    
    # B. Points
    geom_point(aes(color = meta_grp), size = 3) + 
    
    # C. Text Labels (Size 3.5, Bold, Positioned)
    geom_text(aes(label = Label_Text, color = meta_grp),
              vjust = -0.8,     
              hjust = 0,
              nudge_x = 0.2,  
              size = 3.5, fontface = "bold",
              show.legend = FALSE) +
    
    # D. Scales
    scale_color_manual(values = color_map, guide = "none") +
    scale_x_continuous(
      limits = c(0, x_limit_max), 
      expand = expansion(mult = c(0.05, 0.05))
    ) +
    
    # E. Labels
    labs(x = "Estimated Saturation Mass (g) (± SE)", 
         y = "Taxonomic Groups", 
         title = "Soil Mass for Richness Saturation") +
    
    # F. Theme (Strictly matching original style)
    theme_classic(base_size = 12) + 
    theme(
      # Plot Title: Size 15, Bold, Centered
      plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
      axis.title = element_text(face = "plain", size = 12, color = "black"),
      # Axis Lines
      axis.line = element_line(color = "black")
    )
  
  # --- 4. Output ---
  print(p)
  ggsave(output_file, p, width = 7, height = 6, device = "pdf")
  return(p)
}

# Run
p_final <- generate_richness_final_style(rich_stats)





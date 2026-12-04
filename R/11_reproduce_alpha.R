# =============================================================================
# 11_reproduce_alpha.R — reproduce the paper's alpha-diversity analysis
# Paper's 40 samples (0.25-32 g; 16/32 g = split-and-pooled extractions)
# =============================================================================

library(here)
library(tidyverse)
library(phyloseq)
library(metafor)
source(here("R", "fun_group_alpha.R"))

ps   <- readRDS(here("output", "rds", "ps_euk_groups.rds"))
body <- read_csv(here("data", "metadata", "body_size_info.csv"), show_col_types = FALSE)

ps40 <- prune_samples(sample_data(ps)$in_paper == TRUE, ps)
cat("Samples:", nsamples(ps40), "\n")

# --- 1. Hill numbers per group ------------------------------------------------------------
alpha40 <- map_dfr(body$Group, ~ group_alpha(ps40, .x))
write_tsv(alpha40, here("output", "tables", "11_alpha_paper40.tsv"))

# --- 2. GLM slopes -----------------------------------------------------------------------------
slopes40 <- alpha40 %>%
  group_by(Group) %>% group_modify(~ fit_slopes(.x)) %>% ungroup() %>%
  left_join(select(body, Group, AvgSize_um, SizeRank, meta_grp), by = "Group") %>%
  mutate(meta_grp = factor(meta_grp, levels = c("micro", "meso", "macro"))) %>%
  arrange(metric, SizeRank)
write_tsv(slopes40, here("output", "tables", "11_slopes_paper40.tsv"))

# --- 3. Compare richness slopes with the authors' -------------------------------------------
authors <- read_csv(here("data", "metadata", "authors_richness_glm_results.csv"), show_col_types = FALSE) %>%
  select(Group, Slope_authors = Slope, P_authors = P_value)

cmp <- slopes40 %>% filter(metric == "q0") %>%
  select(Group, meta_grp, depth, n, Slope, P_value) %>%
  left_join(authors, by = "Group") %>%
  mutate(across(c(Slope, Slope_authors), ~ round(.x, 3)),
         across(c(P_value, P_authors), ~ signif(.x, 2)))
print(cmp, n = 20)
cat("\nCorrelation of richness slopes (ours vs authors):",
    round(cor(cmp$Slope, cmp$Slope_authors), 2), "\n")

p_cmp <- ggplot(cmp, aes(Slope_authors, Slope, colour = meta_grp)) +
  geom_abline(linetype = "dashed", colour = "grey50") +
  geom_hline(yintercept = 0, colour = "grey85") +
  geom_vline(xintercept = 0, colour = "grey85") +
  geom_point(size = 3) +
  geom_text(aes(label = Group), size = 2.6, vjust = -0.9, show.legend = FALSE) +
  scale_colour_manual(values = c(micro = "#4f91c3", meso = "#9a80b9", macro = "#f4a736")) +
  labs(x = "Richness slope, Wang et al. 2026", y = "Richness slope, this reanalysis",
       colour = "Size class", title = "Reproduction check: richness ~ log2(soil mass)") +
  theme_bw()
print(p_cmp)
ggsave(here("output", "figures", "11_richness_slopes_vs_authors.png"), p_cmp, width = 8, height = 6)

# --- 4. Meta-regression on body-size class (as in the paper) -----------------------------------
for (m in c("q0", "q1", "q2")) {
  cat("\n================ Meta-regression,", m, "================\n")
  print(rma(yi = Slope, sei = Std_Error, mods = ~ meta_grp, method = "REML",
            data = filter(slopes40, metric == m)))
}
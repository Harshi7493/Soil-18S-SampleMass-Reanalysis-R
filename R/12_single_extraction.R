# =============================================================================
# 12_single_extraction.R — Project A main test
# Repeat the alpha-diversity analysis with only single-extraction samples
# (0.25-8 g, n = 30) and compare with the paper's 40 samples (0.25-32 g).
# =============================================================================

library(here)
library(tidyverse)
library(phyloseq)
library(metafor)
source(here("R", "fun_group_alpha.R"))

ps   <- readRDS(here("output", "rds", "ps_euk_groups.rds"))
body <- read_csv(here("data", "metadata", "body_size_info.csv"), show_col_types = FALSE)

sd30 <- sample_data(ps)$in_paper == TRUE & sample_data(ps)$extraction == "single"
ps30 <- prune_samples(sd30, ps)
cat("Samples:", nsamples(ps30), "| masses:", sort(unique(sample_data(ps30)$mass_g)), "\n")

# --- 1. Hill numbers and GLM slopes, single-extraction samples ---------------------------
alpha30 <- map_dfr(body$Group, ~ group_alpha(ps30, .x))
write_tsv(alpha30, here("output", "tables", "12_alpha_single30.tsv"))

slopes30 <- alpha30 %>%
  group_by(Group) %>% group_modify(~ fit_slopes(.x)) %>% ungroup() %>%
  left_join(select(body, Group, AvgSize_um, SizeRank, meta_grp), by = "Group") %>%
  mutate(meta_grp = factor(meta_grp, levels = c("micro", "meso", "macro")))
write_tsv(slopes30, here("output", "tables", "12_slopes_single30.tsv"))

slopes40 <- read_tsv(here("output", "tables", "11_slopes_paper40.tsv"), show_col_types = FALSE) %>%
  mutate(meta_grp = factor(meta_grp, levels = c("micro", "meso", "macro")))

both <- bind_rows(paper40 = slopes40, single30 = slopes30, .id = "dataset")

# --- 2. Side-by-side comparison of slopes ------------------------------------------------------
cmp <- both %>%
  select(dataset, Group, meta_grp, SizeRank, metric, Slope, Std_Error, P_value) %>%
  pivot_wider(names_from = dataset, values_from = c(Slope, Std_Error, P_value)) %>%
  mutate(same_sign = sign(Slope_paper40) == sign(Slope_single30),
         sig40 = P_value_paper40 < 0.05,
         sig30 = P_value_single30 < 0.05) %>%
  arrange(metric, SizeRank)
write_tsv(cmp, here("output", "tables", "12_slopes_paper40_vs_single30.tsv"))

cmp %>% filter(metric == "q0") %>%
  transmute(Group, meta_grp,
            slope40 = round(Slope_paper40, 3), p40 = signif(P_value_paper40, 2),
            slope30 = round(Slope_single30, 3), p30 = signif(P_value_single30, 2),
            same_sign) %>%
  print(n = 20)

cat("\nSummary per Hill number:\n")
cmp %>% group_by(metric) %>%
  summarise(groups = n(),
            same_sign = sum(same_sign),
            sig_in_both = sum(sig40 & sig30),
            sig_only_40 = sum(sig40 & !sig30),
            sig_only_30 = sum(!sig40 & sig30),
            r_slopes = round(cor(Slope_paper40, Slope_single30), 2)) %>%
  print()

# --- 3. Meta-regression on body-size class, both datasets ----------------------------------------
meta_tab <- map_dfr(c("paper40", "single30"), function(d) {
  map_dfr(c("q0", "q1", "q2"), function(m) {
    fit <- rma(yi = Slope, sei = Std_Error, mods = ~ meta_grp, method = "REML",
               data = filter(both, dataset == d, metric == m))
    tibble(dataset = d, metric = m, term = rownames(fit$beta),
           estimate = round(fit$beta[, 1], 4), se = round(fit$se, 4),
           p = signif(fit$pval, 2), QM_p = signif(fit$QMp, 2))
  })
})
write_tsv(meta_tab, here("output", "tables", "12_meta_regression_both.tsv"))
print(meta_tab, n = 30)

# --- 4. Forest plot: slopes with and without the split-and-pool samples ---------------------------
lab <- c(q0 = "Richness (q = 0)", q1 = "exp Shannon (q = 1)", q2 = "Inverse Simpson (q = 2)")
p_forest <- both %>%
  mutate(Group = fct_reorder(Group, SizeRank),
         dataset = recode(dataset, paper40 = "0.25-32 g (paper, n = 40)",
                          single30 = "0.25-8 g single extraction (n = 30)")) %>%
  ggplot(aes(Slope, Group, colour = dataset)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(xmin = Slope - Std_Error, xmax = Slope + Std_Error),
                  position = position_dodge(width = 0.6), size = 0.3) +
  facet_wrap(~ metric, labeller = as_labeller(lab)) +
  scale_colour_manual(values = c("grey40", "#d95f02")) +
  labs(x = "Slope vs log2(soil mass) (± SE)", y = NULL, colour = NULL) +
  theme_bw() + theme(legend.position = "bottom")
print(p_forest)
ggsave(here("output", "figures", "12_forest_paper40_vs_single30.png"), p_forest, width = 11, height = 6)
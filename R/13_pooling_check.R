# =============================================================================
# 13_pooling_check.R — Project A, part 2: direct test of split-and-pool
#
# A. Pooled 16/32 g extracts vs a "virtual pool" (reads of the same sample's
#    individually sequenced 8 g portions summed in silico). Paired by replicate.
# B. Individual 8 g portions vs ordinary single 8 g extractions.
# Per-group rarefaction and Hill numbers as in fun_group_alpha.R.
# =============================================================================

library(here)
library(tidyverse)
library(phyloseq)
library(metafor)
source(here("R", "fun_group_alpha.R"))

ps   <- readRDS(here("output", "rds", "ps_euk_groups.rds"))
body <- read_csv(here("data", "metadata", "body_size_info.csv"), show_col_types = FALSE) %>%
  mutate(meta_grp = factor(meta_grp, levels = c("micro", "meso", "macro")))

# --- 1. Build the virtual pools ----------------------------------------------------------
sd  <- data.frame(sample_data(ps)) %>% rownames_to_column("sample")
otu <- as(otu_table(ps), "matrix")                       # samples x ASVs

aliq <- sd %>% filter(extraction == "aliquot_8g")
print(count(aliq, mass_g, replicate))                    # expect 2 per 16 g, 4 per 32 g

vp_id     <- paste0("VP_", aliq$mass_g, "g_", aliq$replicate)
vp_counts <- rowsum(otu[aliq$sample, ], group = vp_id)

vp_sd <- aliq %>% distinct(mass_g, replicate) %>%
  mutate(sample = paste0("VP_", mass_g, "g_", replicate), extraction = "virtual_pool")

sd2  <- bind_rows(select(sd, sample, mass_g, replicate, extraction), vp_sd) %>%
  column_to_rownames("sample")
otu2 <- rbind(otu, vp_counts)[rownames(sd2), ]

ps_all <- phyloseq(otu_table(otu2, taxa_are_rows = FALSE), sample_data(sd2), tax_table(ps))
saveRDS(ps_all, here("output", "rds", "ps_with_virtual_pools.rds"))

reps <- sd2 %>% rownames_to_column("sample") %>% select(sample, replicate)

# --- 2. Comparison A: pooled vs virtual pool (paired) -------------------------------------
psA <- prune_samples(sample_data(ps_all)$extraction %in% c("split_pooled", "virtual_pool"), ps_all)
alphaA <- map_dfr(body$Group, ~ group_alpha(psA, .x)) %>% left_join(reps, by = "sample")
write_tsv(alphaA, here("output", "tables", "13_alpha_pooled_vs_virtual.tsv"))

pairsA <- alphaA %>%
  pivot_longer(c(q0, q1, q2), names_to = "metric") %>%
  select(Group, metric, mass_g, replicate, extraction, value) %>%
  pivot_wider(names_from = extraction, values_from = value) %>%
  filter(!is.na(split_pooled), !is.na(virtual_pool)) %>%
  mutate(log_ratio = log(split_pooled / virtual_pool))

resA <- pairsA %>%
  group_by(Group, metric) %>%
  summarise(n_pairs = n(), mean_lr = mean(log_ratio), se = sd(log_ratio) / sqrt(n()),
            p = if (n() >= 3) t.test(log_ratio)$p.value else NA_real_, .groups = "drop") %>%
  left_join(select(body, Group, SizeRank, meta_grp), by = "Group") %>%
  mutate(pct_diff = round(100 * (exp(mean_lr) - 1), 1)) %>%
  arrange(metric, SizeRank)
write_tsv(resA, here("output", "tables", "13_pooled_vs_virtual_by_group.tsv"))

options(width = 200)
cat("\n=== A. Pooled vs virtual pool, richness (q0) ===\n")
resA %>% filter(metric == "q0") %>%
  transmute(Group, meta_grp, n_pairs, pct_diff, p = signif(p, 2)) %>% print(n = 20)

# Size-class summary (random-effects, one estimate per class)
metaA <- map_dfr(c("q0", "q1", "q2"), function(m) {
  d   <- filter(resA, metric == m, n_pairs >= 3, se > 0)
  fit <- rma(yi = mean_lr, sei = se, mods = ~ meta_grp - 1, method = "REML", data = d)
  all <- rma(yi = mean_lr, sei = se, method = "REML", data = d)
  tibble(metric = m,
         class = c(gsub("meta_grp", "", rownames(fit$beta)), "all groups"),
         pct_diff = round(100 * (exp(c(fit$beta[, 1], all$beta[1])) - 1), 1),
         ci_low   = round(100 * (exp(c(fit$ci.lb, all$ci.lb)) - 1), 1),
         ci_high  = round(100 * (exp(c(fit$ci.ub, all$ci.ub)) - 1), 1),
         p        = signif(c(fit$pval, all$pval), 2))
})
write_tsv(metaA, here("output", "tables", "13_pooled_vs_virtual_by_class.tsv"))
cat("\n=== A. Pooled vs virtual pool, by size class (% difference) ===\n")
print(metaA, n = 20)

# --- 3. Comparison B: 8 g portions vs single 8 g extractions -------------------------------
keepB <- with(sample_data(ps_all), (extraction == "single" & mass_g == 8) | extraction == "aliquot_8g")
psB   <- prune_samples(keepB, ps_all)
alphaB <- map_dfr(body$Group, ~ group_alpha(psB, .x)) %>% left_join(reps, by = "sample")
write_tsv(alphaB, here("output", "tables", "13_alpha_aliquot_vs_single8.tsv"))

# average the portions of the same pooled sample, so each pool counts once
resB <- alphaB %>%
  pivot_longer(c(q0, q1, q2), names_to = "metric") %>%
  mutate(unit = if_else(extraction == "aliquot_8g", paste(mass_g, replicate), sample)) %>%
  group_by(Group, metric, extraction, unit) %>%
  summarise(log_value = mean(log(value)), .groups = "drop") %>%
  group_by(Group, metric) %>%
  summarise(n_aliq_units = sum(extraction == "aliquot_8g"),
            n_single     = sum(extraction == "single"),
            diff_log = mean(log_value[extraction == "aliquot_8g"]) - mean(log_value[extraction == "single"]),
            p = tryCatch(t.test(log_value ~ extraction)$p.value, error = function(e) NA_real_),
            .groups = "drop") %>%
  left_join(select(body, Group, SizeRank, meta_grp), by = "Group") %>%
  mutate(pct_diff = round(100 * (exp(diff_log) - 1), 1)) %>%
  arrange(metric, SizeRank)
write_tsv(resB, here("output", "tables", "13_aliquot_vs_single8_by_group.tsv"))

cat("\n=== B. 8 g portions vs single 8 g extractions, richness (q0) ===\n")
resB %>% filter(metric == "q0") %>%
  transmute(Group, meta_grp, n_aliq_units, n_single, pct_diff, p = signif(p, 2)) %>% print(n = 20)

# --- 4. Figure: pooled vs virtual pool -------------------------------------------------------
lab <- c(q0 = "Richness (q = 0)", q1 = "exp Shannon (q = 1)", q2 = "Inverse Simpson (q = 2)")
p_pool <- resA %>%
  mutate(Group = fct_reorder(Group, SizeRank)) %>%
  ggplot(aes(100 * (exp(mean_lr) - 1), Group, colour = meta_grp)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(xmin = 100 * (exp(mean_lr - 1.96 * se) - 1),
                      xmax = 100 * (exp(mean_lr + 1.96 * se) - 1)), size = 0.3) +
  facet_wrap(~ metric, labeller = as_labeller(lab)) +
  scale_colour_manual(values = c(micro = "#4f91c3", meso = "#9a80b9", macro = "#f4a736")) +
  labs(x = "Pooled extract vs virtual pool of its own 8 g portions (% difference, 95% CI)",
       y = NULL, colour = "Size class") +
  theme_bw() + theme(legend.position = "bottom")
print(p_pool)
ggsave(here("output", "figures", "13_pooled_vs_virtual.png"), p_pool, width = 11, height = 6)
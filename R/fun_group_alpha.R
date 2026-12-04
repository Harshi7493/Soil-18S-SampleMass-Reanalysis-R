# =============================================================================
# fun_group_alpha.R — per-group rarefaction, Hill numbers and GLM slopes
# Follows the authors' script: rarefy per group to the minimum depth >= 100 reads
# (rngseed = 1); Poisson GLM for richness, Gamma(log) GLM for q = 1 and q = 2.
# =============================================================================

library(phyloseq)
library(tidyverse)
library(vegan)

# Hill numbers for one group, after per-group rarefaction
group_alpha <- function(ps, grp, min_reads = 100) {
  tax  <- as.data.frame(tax_table(ps), stringsAsFactors = FALSE)
  ps_g <- prune_taxa(rownames(tax)[tax$Group == grp], ps)
  ps_g <- prune_taxa(taxa_sums(ps_g) > 0, ps_g)
  if (ntaxa(ps_g) < 2) return(NULL)
  
  reads <- sort(sample_sums(ps_g))
  if (length(reads) < 5 || all(reads[1:5] < min_reads)) return(NULL)   # authors' skip rule
  depth <- min(reads[reads >= min_reads])
  
  ps_r <- suppressMessages(rarefy_even_depth(ps_g, sample.size = depth,
                                             rngseed = 1, verbose = FALSE))
  otu <- as(otu_table(ps_r), "matrix")
  if (taxa_are_rows(ps_r)) otu <- t(otu)
  sd  <- data.frame(sample_data(ps_r))
  
  tibble(sample = rownames(otu), mass_g = sd[rownames(otu), "mass_g"],
         extraction = sd[rownames(otu), "extraction"],
         Group = grp, depth = depth,
         q0 = specnumber(otu),
         q1 = exp(diversity(otu, "shannon")),
         q2 = diversity(otu, "invsimpson"))
}

# GLM slopes of q0, q1, q2 against log2(soil mass) for one group's alpha table
fit_slopes <- function(df) {
  map_dfr(c("q0", "q1", "q2"), function(m) {
    fam <- if (m == "q0") poisson() else Gamma(link = "log")
    fit <- tryCatch(glm(reformulate("log2(mass_g)", m), data = df, family = fam),
                    error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    co <- summary(fit)$coefficients[2, ]
    tibble(metric = m, Slope = co[[1]], Std_Error = co[[2]], P_value = co[[4]],
           n = nrow(df), depth = df$depth[1])
  })
}
# Soil-18S-SampleMass-Reanalysis-R

**Does the body-size effect of soil sample mass survive when the split-and-pooled extractions are removed?**
An independent reanalysis in R of Wang *et al.* (2026), *Applied Soil Ecology* 227: 107400, from raw reads to meta-regression.

**Author:** Dr. Harshani Hathurusinghe, PhD
Plant–microbe interactions · NGS amplicon sequencing (Illumina MiSeq) · Bioinformatics (R, QIIME 2)
[GitHub](https://github.com/Harshi7493) · [LinkedIn](https://www.linkedin.com/in/harshani-hathurusinghe-0b417034) · YouTube: *BioFrontiers with Dr. Harshani* (@BioFrontierswithDr.Harshani)

---

## Summary

Wang *et al.* (2026) sequenced the 18S rRNA V9 region from soil samples of 0.25–32 g and found that detected diversity rises with soil mass for larger soil animals, but not for fungi and protists. Their DNA kit takes at most 10 g, so the 16 g and 32 g samples were split into 8 g portions, extracted separately and pooled. Those two mass levels were therefore handled differently from the rest, and they sit at the top of the gradient, where they have the most influence on the slopes.

This project rebuilds the whole analysis from the raw SRA reads and asks two questions:

1. **Does the paper's result hold without the split-and-pooled samples** (single extractions, 0.25–8 g only)?
2. **Does split-and-pool change what is measured?** The authors also sequenced each 8 g portion separately, which allows a direct test.

### Key findings

| | Result |
|---|---|
| **Reproduction** | Our richness slopes correlate with the authors' at **r = 0.94** (14 groups). Body-size class explains the slopes (meta-regression QM p < 0.0001), as in the paper. |
| **Without 16/32 g** | Slopes with and without the split-and-pooled samples correlate at **r = 0.95–0.97**. The body-size contrast becomes **stronger** (meso − micro richness slope 0.059 → 0.091). Small-bodied groups show a significant **decline** in richness over 0.25–8 g (micro mean slope −0.022, p = 0.008). |
| **Pooled vs its own portions** | A pooled 16/32 g extract shows **21% fewer ASVs** than the in-silico pool of its own separately sequenced 8 g portions (95% CI −27% to −14%). The effect is concentrated in rare taxa (q0 −21%, q1 −8%, q2 −3%). |
| **8 g portions vs normal 8 g extractions** | No consistent difference (12 of 14 groups non-significant). Extraction itself is consistent. |

**Conclusion:** the paper's main finding is robust, and if anything conservative. Pooled 16/32 g extracts under-report richness, which flattens the slopes at the top of the gradient.

---

## Data

| Item | Source |
|---|---|
| Raw reads (80 samples, Illumina MiSeq 2 × 300 bp, 18S V9, primers 1391f / EukBr) | NCBI SRA BioProject [PRJNA1359375](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1359375), downloaded via the ENA mirror |
| Sample metadata (soil mass, run accessions) | Authors' ARC repository: `isa.study.xlsx`, `isa.assay.xlsx` |
| Authors' analysis script and richness results (for comparison) | [git.nfdi4plants.org/phytoakmeter/euk_metabarcoding_body_size](https://git.nfdi4plants.org/phytoakmeter/euk_metabarcoding_body_size) (CC BY 4.0) |
| Taxonomy reference | PR2 v5.0.0, dada2 format |

**The 80 samples in the BioProject:**

| Type | n | Used for |
|---|---|---|
| Single extraction, 0.25–8 g | 30 | paper; Project A |
| Split-and-pooled, 16 g and 32 g | 10 | paper |
| Individual 8 g portions of the 16/32 g samples (2 or 4 per sample) | 30 | pooling test |
| Alternative small extraction, 0.25 / 0.5 g | 10 | not used |

---

## Pipeline

All scripts are in `R/` and are run in order from the RStudio project. Paths are relative to the project root (`here`).

| Script | What it does |
|---|---|
| `00_setup.R` | Install and check packages; record versions in `docs/package_versions.txt` |
| `01_download_data.R` | ENA run table, BioSample attributes, sample sheet from the authors' ARC files, FASTQ download with MD5 check |
| `02_inspect_reads.R` | Quality profiles; primer positions in all orientations |
| `03_trim_primers.R` | cutadapt with linked adapters (`-a ^1391f...EukBr-RC`, `-A ^EukBr...1391f-RC`), because the reads run past the short V9 insert |
| `04_filter_reads.R` | `filterAndTrim` (maxEE 2,2; truncQ 2; minLen 50; no fixed `truncLen`, because V9 length varies) |
| `05_learn_errors.R` | Error models (nbases = 2e7, randomized) |
| `06_denoise_merge.R` | dada2 denoising and merging, one sample at a time (low-memory design) |
| `07_seqtab_chimeras.R` | ASV table, chimera removal, read tracking |
| `08_taxonomy.R` | PR2 classification of all ASVs (Eukaryota only, to family level) |
| `08b_domain_check.R` | Second pass against the full PR2 (all domains, to division) to confirm each ASV's domain |
| `09_build_phyloseq.R` | Final eukaryote dataset (domain = Eukaryota, supergroup assigned, no land plants) |
| `10_assign_groups.R` | The paper's taxonomic/body-size groups, with rules translated from the authors' script |
| `fun_group_alpha.R` | Shared functions: per-group rarefaction, Hill numbers, GLM slopes |
| `11_reproduce_alpha.R` | Reproduction of the paper's analysis (40 samples) and comparison with the authors' slopes |
| `12_single_extraction.R` | **Project A, part 1:** the same analysis with single extractions only (0.25–8 g, n = 30) |
| `13_pooling_check.R` | **Project A, part 2:** pooled extracts vs virtual pools; 8 g portions vs single 8 g extractions |

### Processing summary

- Primer trimming kept 90–96% of read pairs; quality filtering kept 87–91%.
- **6,305 ASVs → 6,190 after chimera removal** (115 chimeras; 96.3% of reads kept).
- Median **77%** of raw read pairs survived to chimera-free ASVs (`output/tables/07_read_tracking.tsv`).
- The two length peaks of merged sequences (~102 and ~130 bp) are prokaryotic and eukaryotic V9 respectively (confirmed with the domain check).
- Final eukaryote dataset: **2,947 ASVs, 48.4% of reads**. The rest is mostly prokaryotes (~30%) and land plants (~11%) (`output/tables/09_filter_log.tsv`).

### Statistical analysis (following the authors' script)

For each group: rarefy to the lowest depth among samples with ≥100 reads (`rngseed = 1`), skipping groups whose 5 lowest samples all have <100 reads. Compute Hill numbers q0 (richness), q1 (exp Shannon) and q2 (inverse Simpson). Fit GLMs against `log2(soil mass)`: Poisson for q0, Gamma with log link for q1 and q2. Then run a random-effects meta-regression of the slopes on body-size class (`metafor::rma`, REML).

---

## Results

### 1. Reproduction of the paper (40 samples, 0.25–32 g)

![Richness slopes vs authors](output/figures/11_richness_slopes_vs_authors.png)

Richness slopes agree with the authors' (r = 0.94). Larger animals have positive slopes (Collembola 0.091, Insecta 0.083, Nematoda 0.051); fungi and protists are flat or negative (Rhizaria −0.018). Significance agrees for Nematoda, Collembola, Insecta and Rhizaria. **Arachnida** is the exception: the slope is positive in both analyses, but significant only in the authors' (p = 0.017 vs ours p = 0.19).

| Hill number | Meso − micro | Macro − micro | Size-class effect (QM p) |
|---|---|---|---|
| q0 | +0.059 (p < 0.0001) | +0.067 (p = 0.007) | 6.6 × 10⁻⁶ |
| q1 | +0.045 (p < 0.0001) | +0.072 (p < 0.0001) | 1.7 × 10⁻⁶ |
| q2 | +0.031 (p = 0.009) | +0.071 (p < 0.0001) | 1.2 × 10⁻⁴ |

### 2. Project A, part 1: single extractions only (0.25–8 g)

![Forest plot with and without 16/32 g](output/figures/12_forest_paper40_vs_single30.png)

| | q0 | q1 | q2 |
|---|---|---|---|
| Groups with the same slope sign | 12/14 | 12/14 | 14/14 |
| Correlation of slopes (40 vs 30 samples) | 0.97 | 0.97 | 0.95 |
| Meso − micro, 40 samples → 30 samples | 0.059 → **0.091** | 0.045 → **0.072** | 0.031 → **0.049** |
| Size-class effect, 30 samples (QM p) | 1.7 × 10⁻⁵ | 2.7 × 10⁻⁹ | 3.9 × 10⁻⁵ |

The two richness slopes that change sign (Ascomycota, Oomycota) were close to zero in both analyses. The richness significance pattern is identical: the same 4 groups are significant, with none lost or gained.

### 3. Project A, part 2: what split-and-pool does

![Pooled vs virtual pool](output/figures/13_pooled_vs_virtual.png)

Each pooled 16/32 g extract was compared, pair by pair (10 pairs per group), with a **virtual pool**: the summed reads of its own separately sequenced 8 g portions, rarefied to the same depth.

| Size class | q0 | q1 | q2 |
|---|---|---|---|
| micro | −25.8% (p < 0.001) | −10.6% (p < 0.001) | −4.9% (p = 0.003) |
| meso | −15.8% (p = 0.014) | −6.2% (p = 0.065) | −2.0% (p = 0.25) |
| macro | −16.5% (p = 0.11) | −4.9% (p = 0.34) | −2.2% (p = 0.39) |
| **all groups** | **−21.1%** (p < 0.001) | **−8.1%** (p < 0.001) | **−3.2%** (p = 0.002) |

The separately extracted 8 g portions do **not** differ consistently from ordinary single 8 g extractions (12 of 14 groups non-significant; the two exceptions go in opposite directions).

---

## Caveats and deviations from the original analysis

- **Taxonomy depth.** On an 8 GB laptop, `assignTaxonomy` against the full PR2 ran out of memory. The main classification therefore uses a Eukaryota-only reference truncated to **family** (1,590 labels). All of the paper's groups are defined at family level or above, except Annelida.
- **Annelida.** The authors split annelids by **genus** (*Enchytraeus*, *Buchholzia* → Enchytraeidae; everything else → Lumbricidae & others). We reproduced this by reclassifying only the 13 annelid ASVs against an annelid-only PR2 reference to genus level. Note that under this rule, other enchytraeid genera (e.g. *Fridericia*) are counted as "Lumbricidae & others".
- **Two-pass taxonomy.** A eukaryote-only reference forces prokaryotes into eukaryote names. The domain check found **529 bacterial ASVs (18.6% of reads) that had been placed mostly in Amoebozoa/Evosea**. These were removed. Without this step, about 85% of the apparent Amoebozoa reads would have been bacterial.
- **Error model** learned from 2 × 10⁷ bases (randomized samples) instead of the dada2 default 10⁸, for runtime. A run with the default settings gave visually identical error models.
- **Virtual pools are not a perfect control.** Each 8 g portion had its own PCR and library, so a virtual pool combines 2–4 independent PCRs, while the pooled extract had one. The richness deficit of pooled extracts may therefore reflect pooling itself, the known benefit of PCR replication for detecting rare taxa, or both. Separating them would require PCR replicates of the pooled extract.
- **Shorter gradient.** Dropping 16 and 32 g removes 10 samples and two doublings of soil mass, so standard errors in the 0.25–8 g analysis are larger. Slope size and direction matter more than individual p-values.
- **Large-bodied class.** As in the paper, the macro class contains only 2 groups (Insecta, Lumbricidae & others), so its estimates are imprecise.
- Results differ in detail from the authors' because of independent ASV inference, a different taxonomy depth and random rarefaction draws.

---

## How to reproduce

1. Clone the repository and open `Soil-18S-SampleMass-Reanalysis-R.Rproj` in RStudio.
2. Install **cutadapt** (`py -m pip install cutadapt` on Windows; the scripts call it as `py -m cutadapt`).
3. Run `R/00_setup.R`, then scripts `01` to `13` in order.
   - About 1.8 GB of raw reads are downloaded. Steps 05 (error learning) and 06 (denoising) are the slowest, at roughly 1–2 hours each on an 8 GB laptop.
4. Raw and intermediate files (`data/raw/`, `data/trimmed/`, `data/filtered/`, `data/reference/`, `*.rds`) are not tracked by git. All result tables are in `output/tables/` and figures in `output/figures/`.

**Software:** R 4.4.1; dada2 1.32.0, phyloseq 1.48.0, vegan 2.7.2, metafor 4.8.0, tidyverse 2.0.0, Biostrings 2.72.1; cutadapt 5.2. Full list in `docs/package_versions.txt`.

---

## References

**Original study**
Wang L, Leonar AL, Cesarz S, Eisenhauer N, Chatzinotas A, Jurburg SD (2026). Sample size shapes metabarcoding-driven biodiversity assessments across body sizes in soil. *Applied Soil Ecology* 227: 107400. https://doi.org/10.1016/j.apsoil.2026.107400
Data and code: NCBI SRA PRJNA1359375; https://git.nfdi4plants.org/phytoakmeter/euk_metabarcoding_body_size

**Methods and tools**
- Callahan BJ *et al.* (2016). DADA2: high-resolution sample inference from Illumina amplicon data. *Nature Methods* 13: 581–583.
- Martin M (2011). Cutadapt removes adapter sequences from high-throughput sequencing reads. *EMBnet.journal* 17: 10–12.
- Guillou L *et al.* (2013). The Protist Ribosomal Reference database (PR2). *Nucleic Acids Research* 41: D597–D604.
- McMurdie PJ, Holmes S (2013). phyloseq. *PLoS ONE* 8: e61217.
- Oksanen J *et al.* vegan: Community Ecology Package. R package version 2.7-2.
- Viechtbauer W (2010). Conducting meta-analyses in R with the metafor package. *Journal of Statistical Software* 36: 1–48.

---

## Licence and acknowledgements

Code in this repository: **MIT licence** (see `LICENSE`).

The authors' analysis script (`docs/wp6a_sample_sizes_18s_analysis.R`), their richness results (`data/metadata/authors_richness_glm_results.csv`) and their ARC metadata files are reproduced under **CC BY 4.0** with credit to Wang *et al.* (2026). The grouping rules in `R/10_assign_groups.R` are translated from their script.

This is an independent reanalysis. It is not affiliated with or endorsed by the original authors. I thank them for making the raw data, metadata and analysis code openly available.

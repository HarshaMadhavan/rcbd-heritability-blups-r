# RCBD Mixed-Model Analysis, Heritability & BLUPs in R

A reproducible quantitative genetics workflow in R for analyzing a **Randomized Complete Block Design (RCBD)** crop trial using Linear Mixed Models (`lme4`).

## Objectives
- Separate true genetic variance ($V_g$) from spatial environmental gradients (Blocks) and residual error ($V_e$).
- Estimate entry-mean **broad-sense heritability ($H^2$)**.
- Extract **Best Linear Unbiased Predictors (BLUPs)** to rank top-performing genotypes for selection.

## Key Results (Simulated 40 Genotypes × 4 Blocks Trial)
- **Genetic Variance ($V_g$):** 214.45
- **Residual Variance ($V_e$):** 28.08
- **Broad-Sense Heritability ($H^2$, entry-mean basis):** 0.968

## Repository Structure
- `scripts/01_rcbd_blup_analysis.R` — Full data simulation, mixed-model fitting, $H^2$ calculation, and plotting script.
- `output/genotype_blup_rankings.csv` — Ranked BLUP values for all 40 genotypes.
- `output/blup_rankings.png` — Genotype BLUP performance chart.
- `output/block_effects.png` — Block-level biomass distribution.

## Key Outputs

### Genotype BLUP Rankings
![Genotype BLUP Rankings](output/blup_rankings.png)

### Block-Level Environmental Gradient
![Block Effects](output/block_effects.png)

## Packages Used
- `lme4` (Linear Mixed-Effects Models)
- `ggplot2` (Data Visualization)
- `dplyr` (Data Manipulation)
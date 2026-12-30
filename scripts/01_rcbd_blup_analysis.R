# ==============================================================================
# RCBD Mixed-Model Analysis, Broad-Sense Heritability (H2), and BLUPs
# Author: Harshavardhini Madhavan
# Description: Fits a Linear Mixed Model (lme4) to a Randomized Complete Block
#              Design (RCBD) crop trial dataset to estimate variance components,
#              broad-sense heritability, and genotype BLUP rankings.
# ==============================================================================

# 1. Load (or install) required packages
required_packages <- c("lme4", "ggplot2", "dplyr")
for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg)
    library(pkg, character.only = TRUE)
  }
}

# Ensure output directory exists
if (!dir.exists("output")) {
  dir.create("output")
}

# 2. Simulate a realistic RCBD trial dataset (40 genotypes x 4 blocks = 160 plots)
set.seed(42)
n_genotypes <- 40
n_blocks <- 4

trial_data <- expand.grid(
  Genotype = factor(paste0("G", sprintf("%02d", 1:n_genotypes))),
  Block = factor(paste0("B", 1:n_blocks))
)

# True genetic effects (mean yield/biomass ~ 120 g) + block gradient + residual noise
g_effects <- rnorm(n_genotypes, mean = 0, sd = 12)
b_effects <- c(-6, -2, 3, 5)
trial_data$Biomass_g <- 120 +
  g_effects[as.numeric(trial_data$Genotype)] +
  b_effects[as.numeric(trial_data$Block)] +
  rnorm(nrow(trial_data), mean = 0, sd = 6)

# 3. Fit Linear Mixed Model (Genotype as random, Block as fixed)
model <- lmer(Biomass_g ~ Block + (1 | Genotype), data = trial_data)
summary(model)

# 4. Extract variance components and calculate Broad-Sense Heritability (H2)
vc <- as.data.frame(VarCorr(model))
var_g <- vc$vcov[vc$grp == "Genotype"]
var_e <- vc$vcov[vc$grp == "Residual"]
H2 <- var_g / (var_g + (var_e / n_blocks))

cat(sprintf("\nGenetic Variance (Vg): %.2f\n", var_g))
cat(sprintf("Residual Variance (Ve): %.2f\n", var_e))
cat(sprintf("Broad-Sense Heritability (H2, entry-mean basis): %.3f\n", H2))

# 5. Extract BLUPs for Genotype ranking
blups <- ranef(model)$Genotype
blup_df <- data.frame(
  Genotype = rownames(blups),
  BLUP = blups[, "(Intercept)"]
) %>%
  arrange(desc(BLUP)) %>%
  mutate(
    Genotype = factor(Genotype, levels = Genotype),
    Tier = ifelse(BLUP >= 0, "Above Average", "Below Average")
  )

# Save summary table
write.csv(blup_df, "output/genotype_blup_rankings.csv", row.names = FALSE)

# 6. Plot 1: Genotype BLUP Rankings
p1 <- ggplot(blup_df, aes(x = Genotype, y = BLUP, fill = Tier)) +
  geom_col(width = 0.75) +
  scale_fill_manual(values = c("Above Average" = "#2E7D32", "Below Average" = "#B71C1C")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey30") +
  labs(
    title = "Genotype BLUP Rankings (Fresh Biomass)",
    subtitle = sprintf("RCBD Trial: %d Genotypes x %d Blocks | H² = %.2f", n_genotypes, n_blocks, H2),
    x = "Genotype",
    y = "BLUP (g deviation from population mean)",
    fill = "Performance"
  ) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7))

ggsave("output/blup_rankings.png", plot = p1, width = 10, height = 5, dpi = 300)

# 7. Plot 2: Spatial Block Effect Check
p2 <- ggplot(trial_data, aes(x = Block, y = Biomass_g, fill = Block)) +
  geom_boxplot(alpha = 0.75, outlier.shape = 16) +
  scale_fill_brewer(palette = "Greens") +
  labs(
    title = "Fresh Biomass Distribution Across Experimental Blocks",
    subtitle = "Capturing environmental gradients within the RCBD layout",
    x = "Block",
    y = "Fresh Biomass (g)"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "none")

ggsave("output/block_effects.png", plot = p2, width = 7, height = 4.5, dpi = 300)
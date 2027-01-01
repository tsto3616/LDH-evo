library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(patchwork)
library(ape)

# now for the non-dated data
# Load the three CSV files and tag each with its dataset source
files <- list(
  "Protein" = "C:/Users/tsto3616/LDH_evo/calibration_all_merged_protein_gene_summary.csv",
  "CDS"     = "C:/Users/tsto3616/LDH_evo/calibration_all_merged_CDS_gene_summary.csv",
  "dN/dS"    = "C:/Users/tsto3616/LDH_evo/calibration_all_merged_dnds_gene_summary.csv"
)
df_all <- lapply(names(files), function(src) {
  read.csv(files[[src]], stringsAsFactors = FALSE) %>%
    mutate(
      MCMCtree_Tag = as.character(MCMCtree_Tag),
      Dataset      = src
    )
}) %>%
  bind_rows() %>%
  mutate(
    # Count how many species are in Species_Set (number of '+' delimiters + 1)
    Num_Species    = str_count(Species_Set, "\\+") + 1,
    Node_Species = ifelse(Num_Species == 1, "Single-Species Clade", "Multi-Species Duplication"),
    # Count how many LDH Isoforms are in Gene_Set 
    Num_LDH = str_count(Gene_Set, "\\+") + 1,
    Node_LDH = ifelse(Num_LDH == 1, "Single-Isoform Clade", "Multi-Isoform Duplication"),
    # Calculate calibration bound width (Myr) and relative uncertainty (%)
    Bound_Width    = Max_Bound_Myr - Min_Bound_Myr,
    Rel_Width_Pct  = round((Bound_Width / Species_Age_Myr) * 100, 2),
    # Gene duplication / expansion ratio (Gene tips per species in clade)
    Tips_Per_Sp    = round(Num_Gene_Tips / Num_Species, 2),
    # Flag deep ancient duplication nodes (multiple nodes sharing identical Species_Set)
    Dataset        = factor(Dataset, levels = c("Protein", "CDS", "dN/dS"))
  )

# ACROSS-DATASET STATISTICAL TESTS (Non-parametric Kruskal-Wallis + Pairwise Wilcoxon)
# Evolutionary node ages and tip counts are skewed, so non-parametric tests are most appropriate
kw_age <- kruskal.test(Species_Age_Myr ~ Dataset, data = df_all)
kw_tips <- kruskal.test(Tips_Per_Sp ~ Dataset, data = df_all)
kw_width <- kruskal.test(Bound_Width ~ Dataset, data = df_all)
kw_LDH <- kruskal.test(Num_LDH ~ Dataset, data = df_all)

cat("\n--- Kruskal-Wallis Across Datasets ---\n")
print("Species_Age_Myr by dataset p-value:")
print(kw_age)
# Species_Age_Myr p-value: 9.024e-06 (<0.001), df = 2, Kruskal-Wallis chi-squared = 23.231
cat("Tips_Per_Sp by dataset p-value:")
print(kw_tips)
# insignificant: Tips_Per_Sp p-value: 0.05058, df = 2, Kruskal-Wallis chi-squared = 5.9685
cat("Bound_Width by dataset p-value:")
print(kw_width) 
# Bound_Width p-value: 9.024e-06 (<0.001), Kruskal-Wallis chi-squared = 23.231, df = 2
cat("LDH number p-value:")
print(kw_LDH)
# LDH number p-value: 3.507e-15 (<0.001), Kruskal-Wallis chi-squared = 66.568, df = 2,

# Post-hoc pairwise comparisons (Benjamini-Hochberg FDR adjusted)
pw_age <- pairwise.wilcox.test(df_all$Species_Age_Myr, df_all$Dataset, p.adjust.method = "BH")
pw_tips <- pairwise.wilcox.test(df_all$Tips_Per_Sp, df_all$Dataset, p.adjust.method = "BH")
pw_width <- pairwise.wilcox.test(df_all$Bound_Width,   df_all$Dataset, p.adjust.method = "BH")
pw_LDH_num <- pairwise.wilcox.test(df_all$Num_LDH,   df_all$Dataset, p.adjust.method = "BH")

print(pw_age) # prot-cds p=0.3339, prot-dnds p=0.0024, cds-dnds p<0.001
print(pw_tips) # prot-cds p=0.222, prot-dnds p=0.353, cds-dnds p=0.043
print(pw_width) # identical to the pw_age!
print(pw_LDH_num) # prot-cds p=0.68, prot-dnds p<0.001, cds-dnds p<0.001

# WITHIN-DATASET CORRELATIONS (age v tips per sp)
cor_stats <- df_all %>%
  group_by(Dataset) %>%
  summarise(
    Spearman_Rho_Age_vs_Tips = round(cor(Species_Age_Myr, Tips_Per_Sp, method = "spearman"), 3),
    P_Value                  = format.pval(cor.test(Species_Age_Myr, Tips_Per_Sp, method = "spearman")$p.value, digits = 4),
    .groups                  = "drop"
  )

print("Correlation of age and tips per species per dataset")
print(cor_stats) # p weak but sig for protein (Rho=0.271, p=0.009) 
# CDS (Rho=0.305, p=0.006)
# not for dnds (Rho=0.077, p=0.402)

# WITHIN-DATASET CORRELATIONS (age v LDH number)
cor_stats <- df_all %>%
  group_by(Dataset) %>%
  summarise(
    Spearman_Rho_Age_vs_Tips = round(cor(Species_Age_Myr, Num_LDH, method = "spearman"), 3),
    P_Value                  = format.pval(cor.test(Species_Age_Myr, Num_LDH, method = "spearman")$p.value, digits = 4),
    .groups                  = "drop"
  )

print("Correlation of Age and LDH number per dataset")
print(cor_stats) # p weak but sig for protein (Rho=0.411, p<0.001) 
# CDS (Rho=0.626, p<0.001)
# not for dnds (Rho=0.812, p<0.001)

p_LDH <- ggplot(df_all, aes(x = Species_Age_Myr, y = Num_LDH, color = Dataset)) +
  geom_point(alpha = 0.75, size = 2.6) +
  geom_smooth(method = "loess", se = FALSE, linewidth = 1) +
  facet_wrap(~ Dataset, ncol=3) +
  scale_color_brewer(palette = "Set1", guide = "none") +
  labs(
    title = "A. Correlated LDH Isoform Number",
    x = "Species Divergence Time (Myr)",
    y = "Number of LDH Isoforms"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    strip.text = element_text(face = "bold", size = 11)
  )

p_tips_per_sp <- ggplot(df_all, aes(x = Species_Age_Myr, y = Tips_Per_Sp, color = Dataset)) +
  geom_point(alpha = 0.75, size = 2.6) +
  geom_smooth(method = "loess", se = FALSE, linewidth = 1) +
  facet_wrap(~ Dataset, ncol=3) +
  scale_color_brewer(palette = "Set1", guide = "none") +
  labs(
    title = "B. Correlated Number of Tips/Number of Species",
    x = "Species Divergence Time (Myr)",
    y = "Number of Tips Per Species in Clade"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    strip.text = element_text(face = "bold", size = 11)
  )

# from corr_stats earlier
label_LDH <- data.frame(
  Dataset = c("Protein", "CDS", "dN/dS"),
  label = c("Rho=0.411, p<0.001", "Rho=0.626, p<0.001", "Rho=0.812, p<0.001"),
  x = 100,   # Horizontal position on x-axis
  y = 7     # Vertical position on y-axis
)

# Add the text layer
p_LDH <- p_LDH + geom_text(
  data = label_LDH,
  aes(x = x, y = y, label = label),
  inherit.aes = FALSE,
  size = 3.5
)

# from corr_stats
label_tips_per_sp <- data.frame(
  Dataset = c("Protein", "CDS", "dN/dS"),
  label = c("Rho=0.271, p=0.009", "Rho=0.305, p=0.006", "Rho=0.077 ,p=0.402"),
  x = 100,   # Horizontal position on x-axis
  y = 15     # Vertical position on y-axis
)

# Add the text layer
p_tips_per_sp <- p_tips_per_sp + geom_text(
  data = label_tips_per_sp,
  aes(x = x, y = y, label = label),
  inherit.aes = FALSE,
  size = 3.5
) 
# will use LATER! KEEP for later!

# 3. Test for Significant Age Differences in LDH
cat("\n=== Do Clade Ages Differ Across Single LDH Isoforms? (Within Single-Isoform Clades) ===\n")
single_iso_df <- df_all %>% filter(Num_LDH == 1)
print("Gene_Set testing")
print(kruskal.test(Species_Age_Myr ~ Gene_Set, data = single_iso_df)) 
# p < 0.001, df = 3, Kruskal-Wallis Chi-squared = 27.169
print(pairwise.wilcox.test(single_iso_df$Species_Age_Myr, single_iso_df$Gene_Set, p.adjust.method = "BH"))
# D-LDH to L-LDHA is 0.005
# D-LDH to L-LDHB is 0.911, L-LDHA to L-LDHB is 0.001
# D-LDH to L-LDHC is 0.002, L-LDHA to L-LDHC is 0.026, L-LDHB to L-LDHC is 0.001
print("Species_Set")
print(kruskal.test(Species_Age_Myr ~ Species_Set, data = single_iso_df))
# Kruskal-Wallis chi-squared = 181, df = 32, p-value < 2.2e-16
# too many for pairwise 

# Clean label for multi-isoform nodes so the x-axis stays crisp
plot_df <- df_all %>%
  mutate(
    Isoform_Group = ifelse(Num_LDH == 1, Gene_Set, "Multi-LDH")
  )

LDHC <- plot_df %>% filter(Isoform_Group == "L-LDHC")

head(LDHC)
tail(LDHC)
# the LDHC plot is protein and CDS

p_LDH_iso <- ggplot(plot_df, aes(x = Isoform_Group, y = Species_Age_Myr, fill = Dataset)) +
  geom_boxplot(alpha = 0.85, outlier.shape = NA, position = position_dodge(width = 0.8)) +
  geom_jitter(color = "grey", position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
    size = 1.6, alpha = 0.65
  ) +
  scale_fill_brewer(palette = "Set1") +
  labs(
    title = "C. Age of LDH Isoforms",
    x = "LDH Isoform",
    y = "Species Divergence Time (Myr)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 0, face = "bold"),
    legend.position = "top"
  )

# from corr_stats earlier
label_LDH_iso <- data.frame(
  Isoform_Group = "L-LDHC",
  label = "Protein and CDS",
  x = "L-LDHC", # Horizontal position on x-axis
  y = 50 # Vertical position on y-axis
  )

# Add the text layer
p_LDH_iso <- p_LDH_iso + geom_text(
  data = label_LDH_iso,
  aes(x = x, y = y, label = label),
  inherit.aes = FALSE,
  size = 3.5, angle=90
)


p_cal <- (p_LDH / p_tips_per_sp / p_LDH_iso) +
  plot_layout(heights = c(1.2, 1.2, 2.4))

print(p_cal)
ggsave("C:/Users/tsto3616/LDH_evo/final_figures/cor_smoothed_dataset_tips_LDH.tif", p_cal, width = 10, height = 12, dpi = 300)

pal_13 <- c(
  "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2",
  "#D55E00", "#CC79A7", "#332288", "#117733",
  "#DDCC77", "#CC6677", "#AA4499", "#882255"
)

sci_to_common <- c(
  "Ornithorhynchus_anatinus"   = "Platypus",
  "Tachyglossus_aculeatus"     = "Echidna",
  "Sarcophilus_harrisii"       = "Tasmanian Devil",
  "Sminthopsis_crassicaudata"  = "Fat-Tailed Dunnart",
  "Elephas_maximus"            = "Asian Elephant",
  "Loxodonta_africana"         = "African Elephant",
  "Choloepus_didactylus"       = "Two-Toed Sloth",
  "Zalophus_californianus"     = "California Sea Lion",
  "Callorhinus_ursinus"        = "Northern Fur Seal",
  "Mus_musculus"               = "Domestic Mouse",
  "Mus_caroli"                 = "Ryukyu Mouse",
  "Pan_troglodytes"            = "Chimpanzee",
  "Homo_sapiens"               = "Human"
)

sets <- unname(sci_to_common)
names(pal_13) <- sets  # Lock your provided pal_15 colors to each species

# Expand Species_Set so each node's Species_Age_Myr is attributed to every member species
species_expanded <- df_all %>%
  separate_rows(Species_Set, sep = "\\s*\\+\\s*") %>%
  mutate(
    Species = unname(sci_to_common[trimws(Species_Set)]),
    Species = factor(Species, levels = sets)
  ) %>%
  filter(!is.na(Species))

# Helper function to build one species boxplot panel per dataset
make_species_boxplot <- function(data_sub, panel_title, show_x_labels = FALSE) {
  ggplot(data_sub, aes(x = Species, y = Species_Age_Myr, fill = Species)) +
    geom_boxplot(alpha = 0.85, outliers = FALSE, width = 0.68) +
    geom_jitter(width = 0.15, size = 1.1, alpha = 0.45, colour = "gray") +
    scale_fill_manual(values = pal_13, name = "Species", drop = FALSE) +
    coord_cartesian(ylim = c(0, max(species_expanded$Species_Age_Myr, na.rm = TRUE) * 1.05)) +
    labs(
      title = panel_title,
      x     = NULL,
      y     = "Node Age (Myr)"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title         = element_text(face = "bold", hjust = 0.5, size = 12),
      panel.grid.major.x = element_blank(),
      axis.text.x        = if (show_x_labels) {
        element_text(angle = 30, hjust = 1, face = "bold", size = 10)
      } else {
        element_blank()
      },
      axis.ticks.x       = if (show_x_labels) element_line() else element_blank()
    )
}

# 5. Build the three panels (Protein top, CDS middle, dN/dS bottom)
p_prot <- make_species_boxplot(filter(species_expanded, Dataset == "Protein"), "A. Protein Tree", show_x_labels = FALSE)
p_cds  <- make_species_boxplot(filter(species_expanded, Dataset == "CDS"),     "B. CDS Tree",     show_x_labels = FALSE)
p_dnds <- make_species_boxplot(filter(species_expanded, Dataset == "dN/dS"),    "C. dN/dS Tree",   show_x_labels = TRUE)

p1 <- p_prot & theme(legend.position = "none")
p2 <- p_cds & theme(legend.position = "none")
p3 <- p_dnds & theme(legend.position = "none")

# Combine with patchwork: legend up top, panels stacked vertically
combined_species_plot <- (p1 / p2 / p3) +
  plot_layout(guides = "collect", heights = c(1.5, 1.5, 1.65)) &
  theme(
    legend.position = "top",
    legend.title    = element_text(face = "bold")
  ) &
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

print(combined_species_plot)
ggsave(
  "C:/Users/tsto3616/LDH_evo/final_figures/per_species_ages_Protein_CDS_dNdS.tif",
  combined_species_plot,
  width = 12,
  height = 18,
  dpi = 300
)

# Now for the LDH Isoforms per species!
species_expanded <- plot_df %>%
  separate_rows(Species_Set, sep = "\\s*\\+\\s*") %>%
  mutate(
    Species = unname(sci_to_common[trimws(Species_Set)]),
    Species = factor(Species, levels = sets)
  ) %>%
  filter(!is.na(Species))

# Helper function to build one species boxplot panel per dataset
make_species_boxplot <- function(data_sub, panel_title, show_x_labels = FALSE) {
  ggplot(data_sub, aes(x = Species, y = Species_Age_Myr, fill = Species)) +
    geom_boxplot(alpha = 0.85, outliers = FALSE, width = 0.68) +
    geom_jitter(width = 0.15, size = 1.1, alpha = 0.45, colour = "gray") +
    scale_fill_manual(values = pal_13, name = "Species", drop = FALSE) +
    coord_cartesian(ylim = c(0, max(species_expanded$Species_Age_Myr, na.rm = TRUE) * 1.05)) +
    labs(
      title = panel_title,
      x     = NULL,
      y     = "Node Age (Myr)"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title         = element_text(face = "bold", hjust = 0.5, size = 12),
      panel.grid.major.x = element_blank(),
      axis.text.x        = if (show_x_labels) {
        element_text(angle = 30, hjust = 1, face = "bold", size = 10)
      } else {
        element_blank()
      },
      axis.ticks.x       = if (show_x_labels) element_line() else element_blank()
    )
}

# Build the three panels (Protein top, CDS middle, dN/dS bottom)
p_DLDH  <- make_species_boxplot(filter(species_expanded, Isoform_Group == "D-LDH"),     "A. D-LDH",     show_x_labels = TRUE)
p_LDHA <- make_species_boxplot(filter(species_expanded, Isoform_Group == "L-LDHA"),    "B. L-LDHA",   show_x_labels = TRUE)
p_LDHB <- make_species_boxplot(filter(species_expanded, Isoform_Group == "L-LDHB"),    "C. L-LDHB",   show_x_labels = TRUE)
p_LDHC <- make_species_boxplot(filter(species_expanded, Isoform_Group == "L-LDHC"),    "D. L-LDHC",   show_x_labels = TRUE)
p_multi <- make_species_boxplot(filter(species_expanded, Isoform_Group == "Multi-LDH"), "E. Multi-LDH", show_x_labels = TRUE)

p1 <- p_DLDH & theme(legend.position = "none")
p2 <- p_LDHA & theme(legend.position = "none")
p3 <- p_LDHB & theme(legend.position = "none")
p4 <- p_LDHC & theme(legend.position = "none")
p5 <- p_multi & theme(legend.position = "none")

# Combine with patchwork: legend up top, panels stacked vertically
# Format the legend specifically on p1
p1 <- p1 +
  theme(
    legend.position = "top",
    legend.title    = element_text(face = "bold")
  ) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

# Combine panels without collecting guides from p2–p5
combined_species_plot <- (
  p1 /
    (p2 + theme(legend.position = "none")) /
    (p3 + theme(legend.position = "none")) /
    p4 /
    (p5 + theme(legend.position = "none"))
) +
  plot_layout(heights = c(1.5, 1.65, 1.65, 1.65, 1.65))

print(combined_species_plot)
ggsave(
  "C:/Users/tsto3616/LDH_evo/final_figures/per_species_ages_LDH_iso_all_datasets.tif",
  combined_species_plot,
  width = 12,
  height = 26,
  dpi = 300
)

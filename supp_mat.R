library(ape)
library(ggtree)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

tree <- read.nexus("C:/Users/tsto3616/LDH_evo/sorted_fastas/output.nex")

# For multiple trees (multiPhylo), extract one:
tree <- tree[[1]]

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

clade_to_common <- c(
  "Ornithorhynchus_anatinus"   = "Monotremes",
  "Tachyglossus_aculeatus"     = "Monotremes",
  "Sarcophilus_harrisii"       = "Marsupials",
  "Sminthopsis_crassicaudata"  = "Marsupials",
  "Elephas_maximus"            = "Eutherians",
  "Loxodonta_africana"         = "Eutherians",
  "Choloepus_didactylus"       = "Eutherians",
  "Zalophus_californianus"     = "Eutherians",
  "Callorhinus_ursinus"        = "Eutherians",
  "Mus_musculus"               = "Eutherians",
  "Mus_caroli"                 = "Eutherians",
  "Pan_troglodytes"            = "Eutherians",
  "Homo_sapiens"               = "Eutherians"
)

pal_13 <- setNames(
  c(
    "#0072B2", "#0072B2", "#009E73", "#009E73", "#F0E442",
    "#F0E442", "#F0E442", "#F0E442", "#F0E442",
    "#F0E442", "#F0E442", "#F0E442", "#F0E442"
  ),
  unname(clade_to_common)
)

# Match metadata safely by tip label (avoids ordering mismatches)
tip_metadata <- data.frame(
  label = tree$tip.label,
  species = sci_to_common[tree$tip.label],
  clade = clade_to_common[tree$tip.label]
)

# Calculate total tree depth to scale the time axis
max_age <- max(node.depth.edgelength(tree))

# Plot with time scale (0 Ma at tips) and coloured tips
tree_plot <- ggtree(tree) %<+% tip_metadata +
  geom_tippoint(aes(color = clade), size = 3.5) +
  geom_tiplab(aes(label = species), offset = max_age * 0.02, size = 3.8) +
  scale_color_manual(values = pal_13, guide = "none") + # Hides redundant legend
  scale_x_continuous(
    breaks = seq(0, max_age, by = 25),
    labels = function(x) round(max_age - x, 0), # Converts forward distance to Ma
    limits = c(0, max_age * 1.35) # Extra right margin so common names fit cleanly
  ) +
  labs(x = "Divergence Time (Ma)") +
  theme_tree2() +
  theme(
    axis.text.x = element_text(size = 10),
    axis.title.x = element_text(size = 11, margin = margin(t = 8))
  )

ggsave("C:/Users/tsto3616/LDH_evo/Final_figures/SuppFig1.tif", tree_plot, width = 10, height = 12, dpi = 300)

# Load metadata- now for comparing the LDH Isoform number
LDH <- read.csv("C:/Users/tsto3616/LDH_evo/sorted_fastas/merged_all_phylogeny_metadata.csv", stringsAsFactors = FALSE)

# redo for the inclusion of the tammar wallaby
sci_to_common <- c(
  "Ornithorhynchus_anatinus"   = "Platypus",
  "Tachyglossus_aculeatus"     = "Echidna",
  "Sarcophilus_harrisii"       = "Tasmanian Devil",
  "Sminthopsis_crassicaudata"  = "Fat-Tailed Dunnart",
  "Notamacropus_eugenii" = "Tammar Wallaby",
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

clade_to_common <- c(
  "Ornithorhynchus_anatinus"   = "Monotremes",
  "Tachyglossus_aculeatus"     = "Monotremes",
  "Sarcophilus_harrisii"       = "Marsupials",
  "Sminthopsis_crassicaudata"  = "Marsupials",
  "Notamacropus_eugenii" = "Marsupials",
  "Elephas_maximus"            = "Eutherians",
  "Loxodonta_africana"         = "Eutherians",
  "Choloepus_didactylus"       = "Eutherians",
  "Zalophus_californianus"     = "Eutherians",
  "Callorhinus_ursinus"        = "Eutherians",
  "Mus_musculus"               = "Eutherians",
  "Mus_caroli"                 = "Eutherians",
  "Pan_troglodytes"            = "Eutherians",
  "Homo_sapiens"               = "Eutherians"
)

pal_14 <- setNames(
  c(
    "#0072B2", "#0072B2", "#009E73", "#009E73", "#009E73", "#F0E442",
    "#F0E442", "#F0E442", "#F0E442", "#F0E442",
    "#F0E442", "#F0E442", "#F0E442", "#F0E442"
  ),
  unname(clade_to_common)
)


LDH_clade <- data.frame(
  LDH_iso = LDH$LDH_iso,
  species = sci_to_common[LDH$species],
  clade = clade_to_common[LDH$species]
)

LDH_count <- LDH_clade %>% group_by(species, clade, LDH_iso) %>% count(LDH_iso)

head(LDH_count)

LDH_count$species <- factor(LDH_count$species, levels = unname(sci_to_common))

DLDH <- LDH_count %>% filter(LDH_iso == "D-LDH")
LDHA <- LDH_count %>% filter(LDH_iso == "L-LDHA")
LDHB <- LDH_count %>% filter(LDH_iso == "L-LDHB")
LDHC <- LDH_count %>% filter(LDH_iso == "L-LDHC")

p_DLDH <- ggplot(DLDH, aes(x = species, y = n, fill = clade)) +
  geom_col(alpha = 0.85) +
  scale_fill_manual(values = pal_13, name = "Clade of Mammal") +
  labs(
    title = "A. D-LDH Isoform Count",
    x = "Species",
    y = "D-LDH"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 90, face = "bold"),
    legend.position = "top"
  )

p_LDHA <- ggplot(LDHA, aes(x = species, y = n, fill = clade)) +
  geom_col(alpha = 0.85) +
  scale_fill_manual(values = pal_13, name = "Clade of Mammal") +
  labs(
    title = "B. L-LDHA Isoform Count",
    x = "Species",
    y = "LDH-A"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 90, face = "bold"),
    legend.position = "top"
  )

p_LDHB <- ggplot(LDHB, aes(x = species, y = n, fill = clade)) +
  geom_col(alpha = 0.85) +
  scale_fill_manual(values = pal_13, name = "Clade of Mammal") +
  labs(
    title = "C. L-LDHB Isoform Count",
    x = "Species",
    y = "L-LDHB"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 90, face = "bold"),
    legend.position = "top"
  )

p_LDHC <- ggplot(LDHC, aes(x = species, y = n, fill = clade)) +
  geom_col(alpha = 0.85) +
  scale_fill_manual(values = pal_13, name = "Clade of Mammal") +
  labs(
    title = "D. L-LDHC Isoform Count",
    x = "Species",
    y = "L-LDHC"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 90, face = "bold"),
    legend.position = "top"
  )

p1 <- p_DLDH
p2 <- p_LDHA & theme(legend.position = "none")
p3 <- p_LDHB & theme(legend.position = "none")
p4 <- p_LDHC & theme(legend.position = "none")

p1 <- p1 + coord_cartesian(ylim = c(0, 17))
p2 <- p2 + coord_cartesian(ylim = c(0, 17))
p3 <- p3 + coord_cartesian(ylim = c(0, 17))
p4 <- p4 + coord_cartesian(ylim = c(0, 17))


p_cal <- (p1 / p2 / p3 / p4) +
  plot_layout(heights = c(1.2, 1.2, 1.2, 1.2))

print(p_cal)
ggsave("C:/Users/tsto3616/LDH_evo/Final_figures/Figure1.tif", p_cal, width = 10, height = 16, dpi = 300)

library(ggplot2)
library(dplyr)
library(tidyr)
library(ape)
library(phangorn)
library(tibble)
library(TreeDist)
library(patchwork)

meta <- read.csv("C:/Users/tsto3616/LDH_evo/sorted_fastas/all_merged_CDS_metadata.csv") 

gene_tree <- read.tree("C:/Users/tsto3616/LDH_evo/sorted_fastas/merged_all_proteins.fasta.aln.fa.treefile")
gene_tree <- if (inherits(gene_tree, "multiPhylo")) gene_tree[[1]] else gene_tree
gene_tree$tip.label <- gsub("'", "", gene_tree$tip.label)

# Remove the first underscore and everything after it
gene_tree$tip.label <- sub("^.*_([A-Z]{2}_[0-9]+\\.[0-9]+)$", "\\1", gene_tree$tip.label)

# 2. Match current tip labels to the protein column in meta
idx <- match(gene_tree$tip.label, meta$protein)

# 3. Replace tip labels with cds_accession (keeping originals if any don't match)
gene_tree$tip.label <- ifelse(is.na(idx), gene_tree$tip.label, meta$cds_accession[idx])

protein_tree <- gene_tree

gene_tree <- read.tree("C:/Users/tsto3616/LDH_evo/sorted_fastas/merged_all_CDS.fa.aln.fa.treefile")
gene_tree <- if (inherits(gene_tree, "multiPhylo")) gene_tree[[1]] else gene_tree
gene_tree$tip.label <- gsub("'", "", gene_tree$tip.label)

cds_tree <- gene_tree

gene_tree <- read.tree("C:/Users/tsto3616/LDH_evo/sorted_fastas/merged_all_dnds_rate_dendrogram.nwk")
gene_tree <- if (inherits(gene_tree, "multiPhylo")) gene_tree[[1]] else gene_tree
gene_tree$tip.label <- gsub("'", "", gene_tree$tip.label)

# Remove the first underscore and everything after it
gene_tree$tip.label <- sub(".*([NX][MR]_[0-9]+\\.[0-9]+).*", "\\1", gene_tree$tip.label)

dnds_tree <- gene_tree

# Safe proportional scaling (handles any NA edge lengths without turning into NaN)
scale_prop <- function(tr) {
  tr$edge.length[is.na(tr$edge.length)] <- 0
  tot <- sum(tr$edge.length)
  if (tot > 0) tr$edge.length <- tr$edge.length / tot
  tr
}

# Deduplicate paralogs so each tree has at most 1 tip per species
protein_tree <- keep.tip(protein_tree, which(!duplicated(protein_tree$tip.label)))
cds_tree <- keep.tip(cds_tree, which(!duplicated(cds_tree$tip.label)))
dnds_tree <- keep.tip(dnds_tree, which(!duplicated(dnds_tree$tip.label)))

common_ids <- intersect(protein_tree$tip.label, cds_tree$tip.label)
common_ids <- intersect(common_ids, dnds_tree$tip.label)
t1 <- ape::keep.tip(protein_tree, common_ids)
t2 <- ape::keep.tip(cds_tree, common_ids)
t3 <- ape::keep.tip(dnds_tree, common_ids)

# Check if branch lengths actually exist on both trees
summary(protein_tree$edge.length)
summary(cds_tree$edge.length)
summary(dnds_tree$edge.length)

# Apply ONLY scaling to your already-matched trees
t1_prop <- scale_prop(t1)
t2_prop <- scale_prop(t2)
t3_prop <- scale_prop(t3)

# Unroot both explicitly so rooting state is identical
t1_prop <- ape::unroot(t1_prop)
t2_prop <- ape::unroot(t2_prop)
t3_prop <- ape::unroot(t3_prop)

# Check if tip sets are strictly 1-to-1 unique (no duplicate paralog names)
stopifnot(!anyDuplicated(t1_prop$tip.label), !anyDuplicated(t2_prop$tip.label), !anyDuplicated(t3_prop$tip.label))

# just renumber the tips etc
t1_prop <- TreeTools::RenumberTips(t1_prop, common_ids)
t2_prop <- TreeTools::RenumberTips(t2_prop, common_ids)
t3_prop <- TreeTools::RenumberTips(t3_prop, common_ids)

# Use ClusteringInfoDistance instead of standard RF.dist
# (Handles polytomies/non-binary trees fairly without artificial inflation)
cid_t1_2 <- ClusteringInfoDistance(t1_prop, t2_prop, normalize = TRUE)
cid_t2_3 <- ClusteringInfoDistance(t2_prop, t3_prop, normalize = TRUE)
cid_t1_3 <- ClusteringInfoDistance(t1_prop, t3_prop, normalize = TRUE)

# Proportional branch-length distances (now on identical unrooted footing)
wrf_t1_2 <- wRF.dist(t1_prop, t2_prop)
wrf_t2_3 <- wRF.dist(t2_prop, t3_prop)
wrf_t1_3 <- wRF.dist(t1_prop, t3_prop)

kf_t1_2 <- KF.dist(t1_prop, t2_prop)
kf_t2_3 <- KF.dist(t2_prop, t3_prop)
kf_t1_3 <- KF.dist(t1_prop, t3_prop)

# no combined for all as all 3 statstics require 2 trees not 3
combined_t1_2 <- c(CID_t1_2 = cid_t1_2, wRF_t1_2 = wrf_t1_2, KF_t1_2 = kf_t1_2)
combined_t1_2 # 0.39947, 0.49506, 0.06367
combined_t2_3 <- c(CID_t2_3 = cid_t2_3, wRF_t2_3 = wrf_t2_3, KF_t2_3 = kf_t2_3)
combined_t2_3 # 0.63845, 1.81584, 0.35475
combined_t1_3 <- c(CID_t1_3 = cid_t1_3, wRF_t1_3 = wrf_t1_3, KF_t1_3 = kf_t1_3)
combined_t1_3 # 0.70783, 1.74760, 0.36380

# CID is from 0 (identical) to 1 (different splits in the tree)
# wRF_prop is from 0 to 2 where 2 is no relative shared branch lengths and topology
# KF_prop ranges from 0 to 1.414 (sequare root 2) with higher being the relative 
# difference in branch lenghts (eg lots of short v long between 2 trees)

# the results say loads of different splits from the evolutionary subsitution and
# the dN/dS, with reasonably high rates of divergence in topology (incl. branch length)
# yet the size of the branch lengths is relatively similar

pal_14 <- c(
  "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#FF0000", "#0072B2",
  "#D55E00", "#CC79A7", "#332288", "#117733",
  "#DDCC77", "#CC6677", "#AA4499", "#882255"
)

# Exact lookup map matching all 14 species in your CSV
sci_to_common <- c(
  "Ornithorhynchus_anatinus"   = "Platypus",
  "Tachyglossus_aculeatus"     = "Echidna",
  "Sarcophilus_harrisii"       = "Tasmanian Devil",
  "Sminthopsis_crassicaudata"  = "Fat-Tailed Dunnart",
  "Notamacropus_eugenii"       = "Tammar Wallaby",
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
names(pal_14) <- sets

# Safe accession extractor
extract_acc <- function(labels) {
  m <- regexpr("[NX][MR]_[0-9]+(?:\\.[0-9]+)?", labels)
  out <- rep(NA_character_, length(labels))
  out[m != -1] <- regmatches(labels, m)
  out
}

# Build meta_clean and the lookup vectors
meta_clean <- meta %>%
  mutate(
    clean_acc = extract_acc(cds_accession),
    clean_sp  = unname(sci_to_common[trimws(species)])
  ) %>%
  filter(!is.na(clean_acc), !is.na(clean_sp)) %>%
  distinct(clean_acc, .keep_all = TRUE)

cds_to_species <- setNames(meta_clean$clean_sp, meta_clean$clean_acc)
cds_to_LDH     <- setNames(trimws(meta_clean$LDH_iso), meta_clean$clean_acc)

# Verify counts immediately
cat("Rows in meta_clean:", nrow(meta_clean), "\n")
cat("Matched tips in t1:", sum(!is.na(cds_to_species[extract_acc(t1$tip.label)])), "/", Ntip(t1), "\n")
cat("Matched tips in t2 (reference):", sum(!is.na(cds_to_species[extract_acc(t2$tip.label)])), "/", Ntip(t2), "\n")
cat("Matched tips in t3:", sum(!is.na(cds_to_species[extract_acc(t3$tip.label)])), "/", Ntip(t3), "\n")
# 159 for all

# Reusable function to extract terminal orthogroups & build wide species counts
extract_tree_subfamilies <- function(tree, tree_label, sets, cds_to_species, cds_to_LDH) {
  n_tips <- Ntip(tree)
  root_node <- n_tips + 1
  
  # Traverse top-down: split at duplication nodes, keep maximal speciation clades
  terminal_nodes <- integer()
  traverse <- function(node) {
    if (node <= n_tips) return()
    tips <- tree$tip.label[Descendants(tree, node, type = "tips")[[1]]]
    sp <- unique(na.omit(unname(cds_to_species[extract_acc(tips)])))
    if (length(sp) < 2) return()
    
    children <- tree$edge[tree$edge[, 1] == node, 2]
    child_sp <- lapply(children, function(ch) {
      ch_tips <- tree$tip.label[Descendants(tree, ch, type = "tips")[[1]]]
      unique(na.omit(unname(cds_to_species[extract_acc(ch_tips)])))
    })
    
    # If children share species -> duplication node -> recurse down
    if (length(Reduce(intersect, child_sp)) > 0) {
      for (ch in children) traverse(ch)
    } else {
      terminal_nodes <<- c(terminal_nodes, node)
    }
  }
  traverse(root_node)
  
  # Build clade member table for the extracted terminal nodes
  clade_tbl <- lapply(terminal_nodes, function(node) {
    desc_tips <- tree$tip.label[Descendants(tree, node, type = "tips")[[1]]]
    clean_acc <- extract_acc(desc_tips)
    print(clean_acc)
    
    tibble(
      node       = node,
      acc        = clean_acc,
      species    = unname(cds_to_species[clean_acc]),
      LDH_iso    = unname(cds_to_LDH[clean_acc])
    )
  }) %>%
    bind_rows()
  
  # Pivot species counts into wide columns matching `sets`
  wide_counts <- clade_tbl %>%
    filter(!is.na(species)) %>%
    mutate(species = factor(species, levels = sets)) %>%
    count(node, species, .drop = FALSE) %>%
    pivot_wider(names_from = species, values_from = n, values_fill = 0)
  
  # Summarize and compute Pattern + Num_species
  clade_tbl %>%
    group_by(node) %>%
    summarise(
      Total_Copies = n(),
      LDH_isos     = paste(sort(unique(na.omit(LDH_iso))), collapse = ", "),
      Acc_List     = list(unique(acc)),
      .groups      = "drop"
    ) %>%
    left_join(wide_counts, by = "node") %>%
    rowwise() %>%
    mutate(
      Num_species = sum(c_across(all_of(sets)) > 0),
      Pattern     = paste(as.integer(c_across(all_of(sets)) > 0), collapse = ""),
      Tree        = tree_label
    ) %>%
    ungroup()
}

# Run identically on all t1 (protein tree), t2 (CDS tree) and t3 (dN/dS tree)
protein_df <- extract_tree_subfamilies(t1, "A. Protein Tree", sets, cds_to_species, cds_to_LDH) 

cds_df <- extract_tree_subfamilies(t2, "B. CDS Tree", sets, cds_to_species, cds_to_LDH) %>%
  arrange(desc(Num_species), desc(Pattern), desc(Total_Copies)) %>%
  mutate(CDS_Index = row_number())

dnds_df <- extract_tree_subfamilies(t3, "C. dN/dS Tree", sets, cds_to_species, cds_to_LDH)

# 4. Match each protein clade to the CDS clade with the highest Jaccard tip overlap
protein_df <- protein_df %>%
  rowwise() %>%
  mutate(
    Best_CDS_Match = {
      overlaps <- sapply(cds_df$Acc_List, function(cds_accs) {
        inter <- length(intersect(Acc_List, cds_accs))
        union_len <- length(union(Acc_List, cds_accs))
        if (union_len == 0) 0 else inter / union_len
      })
      if (max(overlaps) > 0) cds_df$CDS_Index[which.max(overlaps)] else 9999L
    }
  ) %>%
  ungroup() %>%
  arrange(Best_CDS_Match, desc(Num_species), desc(Total_Copies)) %>%
  mutate(Protein_Index = row_number())

# Match each dN/dS clade to the CDS clade with the highest Jaccard tip overlap
dnds_df <- dnds_df %>%
  rowwise() %>%
  mutate(
    Best_CDS_Match = {
      overlaps <- sapply(cds_df$Acc_List, function(cds_accs) {
        inter <- length(intersect(Acc_List, cds_accs))
        union_len <- length(union(Acc_List, cds_accs))
        if (union_len == 0) 0 else inter / union_len
      })
      if (max(overlaps) > 0) cds_df$CDS_Index[which.max(overlaps)] else 9999L
    }
  ) %>%
  ungroup() %>%
  arrange(Best_CDS_Match, desc(Num_species), desc(Total_Copies)) %>%
  mutate(dNdS_Index = row_number())

# Function to build one upward-facing (bars + dot matrix) panel pair
make_tree_panel <- function(df, index_col, panel_title, show_y_labels = TRUE) {
  df <- df %>% mutate(Plot_ID = factor(.data[[index_col]]))
  
  # Top: Stacked copy-number bars + upright 90-deg gene names
  stack_df <- df %>%
    select(Plot_ID, all_of(sets)) %>%
    pivot_longer(cols = all_of(sets), names_to = "species", values_to = "Copies") %>%
    mutate(species = factor(species, levels = sets))
  
  p_top <- ggplot() +
    geom_col(
      data = stack_df,
      aes(x = Plot_ID, y = Copies, fill = species),
      width = 0.72
    ) +
    geom_text(
      data = df,
      aes(x = Plot_ID, y = Total_Copies, label = LDH_isos),
      angle = 90,
      hjust = -0.15,
      vjust = 0.5,
      size = 2.4,
      fontface = "bold"
    ) +
    scale_fill_manual(values = pal_14, name = "Species Copies") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.38))) +
    labs(title = panel_title, y = if (show_y_labels) "LDH copies" else NULL) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title         = element_text(face = "bold", hjust = 0.5),
      axis.title.x       = element_blank(),
      axis.text.x        = element_blank(),
      axis.ticks.x       = element_blank(),
      panel.grid.major.x = element_blank()
    )
  
  # Bottom: Upward-facing dot-and-line presence/absence matrix
  # Ensure plot_subfamilies is ungrouped before pivoting!
  mat_df <- df %>%
    ungroup() %>%
    select(Plot_ID, all_of(sets)) %>%
    pivot_longer(cols = all_of(sets), names_to = "species", values_to = "Copies") %>%
    mutate(
      Present = as.integer(Copies > 0),
      species = factor(species, levels = rev(sets))
    )
  
  line_df <- mat_df %>%
    filter(Present == 1, !is.na(species)) %>%
    group_by(Plot_ID) %>%
    filter(n() > 1) %>%
    summarise(
      ymin = min(as.numeric(species)),
      ymax = max(as.numeric(species)),
      .groups = "drop"
    )
  
  p_bottom <- ggplot(mat_df, aes(x = Plot_ID, y = species)) +
    geom_point(aes(color = factor(Present)), size = 2.4) +
    geom_segment(
      data = line_df,
      aes(x = Plot_ID, xend = Plot_ID, y = ymin, yend = ymax),
      inherit.aes = FALSE,
      linewidth = 0.85,
      color = "#2B5C8F"
    ) +
    scale_color_manual(values = c("0" = "grey88", "1" = "#2B5C8F"), guide = "none") +
    theme_minimal(base_size = 11) +
    theme(
      axis.title         = element_blank(),
      axis.text.x        = element_blank(),
      axis.ticks.x       = element_blank(),
      axis.text.y        = if (show_y_labels) element_text(face="bold") else element_blank(),
      panel.grid.major.x = element_blank()
    )
  
  # Stack top bars over bottom dot matrix
  (p_top / p_bottom) + plot_layout(heights = c(3.0, 1.2))
}

# Build top (Protein), middle (CDS) and bottom (dN/dS) panels and combine (later)
panel_protein <- make_tree_panel(protein_df, "Protein_Index", "A. Protein Tree Subfamilies", show_y_labels = TRUE)
panel_cds <- make_tree_panel(cds_df, "CDS_Index", "B. CDS Tree Subfamilies", show_y_labels = TRUE)
panel_dnds <- make_tree_panel(dnds_df, "dNdS_Index", "C. dN/dS Tree Subfamilies", show_y_labels = TRUE)

# Sync y-axis copy-count scale across both top barplots so bar heights are directly comparable
max_copies <- max(c(protein_df$Total_Copies, cds_df$Total_Copies, dnds_df$Total_Copies), na.rm = TRUE)
panel_protein[[1]] <- panel_protein[[1]] + coord_cartesian(ylim = c(0, max_copies * 0.85))
panel_cds[[1]] <- panel_cds[[1]] + coord_cartesian(ylim = c(0, max_copies * 0.85))
panel_dnds[[1]] <- panel_dnds[[1]] + coord_cartesian(ylim = c(0, max_copies * 0.85))

# Build a standalone custom legend plot
legend_df <- data.frame(
  species = factor(sets, levels = sets),
  col = rep(1:7, times = 2),
  row = rep(c(2, 1), each = 7)  # Row 2 on top, Row 1 on bottom
)

legend_plot <- ggplot(legend_df, aes(x = col, y = row)) +
  geom_point(aes(color = species), shape = 15, size = 5) +
  geom_text(aes(label = species), hjust = 0, nudge_x = 0.18, size = 3.3) +
  scale_color_manual(values = pal_14, guide = "none") +
  scale_x_continuous(limits = c(0.8, 8.2)) +
  scale_y_continuous(limits = c(0.5, 2.5)) +
  theme_void()
# Strip legends from both main panels and stack all 4 vertically
p1 <- panel_protein & theme(legend.position = "none")
p2 <- panel_cds & theme(legend.position = "none")
p3 <- panel_dnds & theme(legend.position = "none")

combined_plot <- (legend_plot / p1 / p2 / p3) +
  plot_layout(heights = c(0.2, 2.6, 2.6, 2.6))

print(combined_plot)
ggsave(
  "C:/Users/tsto3616/LDH_evo/final_figures/Figure2.tif",
  combined_plot,
  width = 18,
  height = 24,
  dpi = 300
)

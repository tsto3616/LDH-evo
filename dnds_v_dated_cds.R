#install.packages("remotes")
#remotes::install_version("MCMCtreeR", version = "1.1") included as i had issues 
library(MCMCtreeR)
library(dplyr)
library(readr)
library(tibble)
library(ape)

# missing from the dated tree were: Notamacropus eugenii
# note the following species namees had to be altered for the speies tree Elephas maximus indicus -
# to Elephas maximus

# Load trees & strip single quotes
nex_tree <- read.nexus("C:/Users/tsto3616/LDH_evo/sorted_fastas/output.nex")
single_tree <- if (inherits(nex_tree, "multiPhylo")) nex_tree[[1]] else nex_tree
single_tree$tip.label <- gsub("'", "", single_tree$tip.label)

gene_tree <- read.tree("C:/Users/tsto3616/LDH_evo/sorted_fastas/merged_all_CDS.fa.aln.fa.treefile")
gene_tree <- if (inherits(gene_tree, "multiPhylo")) gene_tree[[1]] else gene_tree
gene_tree$tip.label <- gsub("'", "", gene_tree$tip.label)

# Root, make strictly binary, and strip branch lengths
gene_tree <- root(gene_tree, outgroup = "NM_001165414.2", resolve.root = TRUE)
if (!is.binary(gene_tree)) {
  gene_tree <- multi2di(gene_tree)
}
gene_tree$edge.length <- NULL

node_ages <- branching.times(single_tree) / 100

# Map gene tree prefixes to species tree names using the manually created csv (merged 
# for each orthogroup)
protein_to_species <- read.csv("C:/Users/tsto3616/LDH_evo/sorted_fastas/all_merged_CDS_metadata.csv") %>%
  distinct(cds_accession, species) %>%
  deframe()

# Extract the protein accession from the end of each dnds_tree tip label
tip_accs <- gene_tree$tip.label

# Map each tree tip to its species (formatted with '_' to match time_tree)
mapped_species <- gsub(" ", "_", protein_to_species[tip_accs])

map_to_species <- function(tip_labels) {
  # Extract the protein accession (e.g., NP_001401162.1) from the end of each tip label
  accs <- sub("^.*_([A-Z]{2}_[0-9]+\\.[0-9]+)$", "\\1", tip_labels)
  unname(protein_to_species[accs])
}

# Build the 2-column association matrix for cophylo (even with multiple copies per species)
assoc_mat <- cbind(mapped_species, gene_tree$tip.label)

# Match internal nodes to dated species tree & build mono_groups
n_tips  <- length(gene_tree$tip.label)
n_nodes <- gene_tree$Nnode
internal_nodes <- (n_tips + 1):(n_tips + n_nodes)
all_clades     <- tipDes(gene_tree, internal_nodes)

mono_groups  <- list()
matched_ages <- c()

for (i in seq_along(all_clades)) {
  clade_tips <- all_clades[[i]]
  if (length(clade_tips) >= n_tips) next
  
  sp_names <- unique(na.omit(map_to_species(clade_tips)))
  sp_names <- intersect(sp_names, single_tree$tip.label)
  
  if (length(sp_names) >= 2) {
    mrca_sp <- getMRCA(single_tree, sp_names)
    age     <- unname(node_ages[as.character(mrca_sp)])
    
    if (!is.na(age) && age > 0) {
      mono_groups[[length(mono_groups) + 1]] <- clade_tips
      matched_ages <- c(matched_ages, age)
    }
  }
}

clade_keys   <- sapply(mono_groups, function(x) paste(sort(x), collapse = "|"))
unique_idx   <- !duplicated(clade_keys)
mono_groups  <- mono_groups[unique_idx]
matched_ages <- matched_ages[unique_idx]

# Run estimateBound & export MCMCtree input
orig_tips  <- gene_tree$tip.label
clean_tips <- paste0("tip_", seq_along(orig_tips))
tip_lookup <- setNames(clean_tips, orig_tips)

gene_tree_clean <- gene_tree
gene_tree_clean$tip.label <- clean_tips
mono_groups_clean <- lapply(mono_groups, function(x) unname(tip_lookup[x]))

res <- estimateBound(
  minAge = matched_ages * 0.90,
  maxAge = matched_ages * 1.10,
  monoGroups = mono_groups_clean,
  phy = gene_tree_clean,
  writeMCMCtree = FALSE,
  plot = FALSE
)

cal_tree <- res$apePhy
cal_tree$tip.label <- orig_tips

if (is.null(cal_tree$node.label)) {
  cal_tree$node.label <- rep("", cal_tree$Nnode)
} else if (length(cal_tree$node.label) < cal_tree$Nnode) {
  cal_tree$node.label <- c(cal_tree$node.label, rep("", cal_tree$Nnode - length(cal_tree$node.label)))
} else if (length(cal_tree$node.label) > cal_tree$Nnode) {
  cal_tree$node.label <- cal_tree$node.label[seq_len(cal_tree$Nnode)]
}

cal_tree$node.label[is.na(cal_tree$node.label)] <- ""
cal_tree$tip.label <- gsub("|", "_", cal_tree$tip.label, fixed = TRUE)

nwk_CDS <- write.tree(cal_tree)
writeLines(c(paste(length(cal_tree$tip.label), 1), nwk_CDS), "dated_calibrated_all_merged_CDS_gene_tree.tree")

# Map gene tree prefixes to species tree names and LDH isoforms
meta_df <- read.csv("sorted_fastas/all_merged_CDS_metadata.csv")

cds_to_species <- meta_df %>%
  distinct(cds_accession, species) %>%
  deframe()

cds_to_LDH <- meta_df %>%
  distinct(cds_accession, LDH_iso) %>%
  deframe()

# Extract clean protein accession (works whether tip label is 'NP_001158886.1' or 'Species_NP_001158886.1')
extract_acc <- function(tip_labels) {
  sub("^.*?([A-Z]{2}_[0-9]+\\.[0-9]+).*", "\\1", tip_labels)
}

map_to_species <- function(tip_labels) {
  accs <- extract_acc(tip_labels)
  gsub(" ", "_", unname(cds_to_species[accs]))
}

map_to_LDH <- function(tip_labels) {
  accs <- extract_acc(tip_labels)
  unname(cds_to_LDH[accs])
}

# Export calibration summary CSV with LDH isoforms
cal_nodes <- sapply(mono_groups, function(x) getMRCA(cal_tree, gsub("|", "_", x, fixed = TRUE)))

cal_summary <- data.frame(
  Gene_Set        = sapply(mono_groups, function(x) paste(sort(unique(na.omit(map_to_LDH(x)))), collapse = " + ")),
  Gene_Node       = cal_nodes,
  Species_Set     = sapply(mono_groups, function(x) paste(sort(unique(na.omit(map_to_species(x)))), collapse = " + ")),
  Num_Gene_Tips   = sapply(mono_groups, length),
  Species_Age_Myr = round(matched_ages * 100, 2),
  Min_Bound_Myr   = round((matched_ages * 0.90) * 100, 2),
  Max_Bound_Myr   = round((matched_ages * 1.10) * 100, 2),
  MCMCtree_Tag    = cal_tree$node.label[cal_nodes - length(cal_tree$tip.label)],
  stringsAsFactors = FALSE
) %>%
  arrange(desc(Species_Age_Myr))

write.csv(cal_summary, "calibration_all_merged_CDS_gene_summary.csv", row.names = FALSE)

# now for the dN_dS
# Load trees & strip single quotes
nex_tree <- read.nexus("C:/Users/tsto3616/LDH_evo/sorted_fastas/output.nex")
single_tree <- if (inherits(nex_tree, "multiPhylo")) nex_tree[[1]] else nex_tree
single_tree$tip.label <- gsub("'", "", single_tree$tip.label)

gene_tree <- read.tree("C:/Users/tsto3616/LDH_evo/sorted_fastas/merged_all_dnds_rate_dendrogram.nwk")
gene_tree <- if (inherits(gene_tree, "multiPhylo")) gene_tree[[1]] else gene_tree
gene_tree$tip.label <- gsub("'", "", gene_tree$tip.label)

# Remove the first underscore and everything after it
gene_tree$tip.label <- sub(".*([NX][MR]_[0-9]+\\.[0-9]+).*", "\\1", gene_tree$tip.label)

head(gene_tree$tip.label)

# Root, make strictly binary, and strip branch lengths
gene_tree <- root(gene_tree, outgroup = "XM_009459774.3", resolve.root = TRUE)
if (!is.binary(gene_tree)) {
  gene_tree <- multi2di(gene_tree)
}
gene_tree$edge.length <- NULL

node_ages <- branching.times(single_tree) / 100

# Map gene tree prefixes to species tree names using the manually created csv (merged 
# for each orthogroup)
protein_to_species <- read.csv("C:/Users/tsto3616/LDH_evo/sorted_fastas/all_merged_CDS_metadata.csv") %>%
  distinct(cds_accession, species) %>%
  deframe()

# Extract the protein accession from the end of each dnds_tree tip label
tip_accs <- gene_tree$tip.label

# Map each tree tip to its species (formatted with '_' to match time_tree)
mapped_species <- gsub(" ", "_", protein_to_species[tip_accs])

map_to_species <- function(tip_labels) {
  # Extract the protein accession (e.g., NP_001401162.1) from the end of each tip label
  accs <- sub("^.*_([A-Z]{2}_[0-9]+\\.[0-9]+)$", "\\1", tip_labels)
  unname(protein_to_species[accs])
}

dnds_tree <- gene_tree

# Build the 2-column association matrix for cophylo (even with multiple copies per species)
assoc_mat <- cbind(mapped_species, gene_tree$tip.label)

# Match internal nodes to dated species tree & build mono_groups
n_tips  <- length(gene_tree$tip.label)
n_nodes <- gene_tree$Nnode
internal_nodes <- (n_tips + 1):(n_tips + n_nodes)
all_clades     <- tipDes(gene_tree, internal_nodes)

mono_groups  <- list()
matched_ages <- c()

for (i in seq_along(all_clades)) {
  clade_tips <- all_clades[[i]]
  if (length(clade_tips) >= n_tips) next
  
  sp_names <- unique(na.omit(map_to_species(clade_tips)))
  sp_names <- intersect(sp_names, single_tree$tip.label)
  
  if (length(sp_names) >= 2) {
    mrca_sp <- getMRCA(single_tree, sp_names)
    age     <- unname(node_ages[as.character(mrca_sp)])
    
    if (!is.na(age) && age > 0) {
      mono_groups[[length(mono_groups) + 1]] <- clade_tips
      matched_ages <- c(matched_ages, age)
    }
  }
}

clade_keys   <- sapply(mono_groups, function(x) paste(sort(x), collapse = "|"))
unique_idx   <- !duplicated(clade_keys)
mono_groups  <- mono_groups[unique_idx]
matched_ages <- matched_ages[unique_idx]

# Run estimateBound & export MCMCtree input
orig_tips  <- gene_tree$tip.label
clean_tips <- paste0("tip_", seq_along(orig_tips))
tip_lookup <- setNames(clean_tips, orig_tips)

gene_tree_clean <- gene_tree
gene_tree_clean$tip.label <- clean_tips
mono_groups_clean <- lapply(mono_groups, function(x) unname(tip_lookup[x]))

res <- estimateBound(
  minAge = matched_ages * 0.90,
  maxAge = matched_ages * 1.10,
  monoGroups = mono_groups_clean,
  phy = gene_tree_clean,
  writeMCMCtree = FALSE,
  plot = FALSE
)

cal_tree <- res$apePhy
cal_tree$tip.label <- orig_tips

if (is.null(cal_tree$node.label)) {
  cal_tree$node.label <- rep("", cal_tree$Nnode)
} else if (length(cal_tree$node.label) < cal_tree$Nnode) {
  cal_tree$node.label <- c(cal_tree$node.label, rep("", cal_tree$Nnode - length(cal_tree$node.label)))
} else if (length(cal_tree$node.label) > cal_tree$Nnode) {
  cal_tree$node.label <- cal_tree$node.label[seq_len(cal_tree$Nnode)]
}

cal_tree$node.label[is.na(cal_tree$node.label)] <- ""
cal_tree$tip.label <- gsub("|", "_", cal_tree$tip.label, fixed = TRUE)

nwk_dnds <- write.tree(cal_tree)
writeLines(c(paste(length(cal_tree$tip.label), 1), nwk_dnds), "dated_calibrated_all_merged_dnds_gene_tree.tree")

cal_nodes <- sapply(mono_groups, function(x) getMRCA(cal_tree, gsub("|", "_", x, fixed = TRUE)))

cal_summary <- data.frame(
  Gene_Set        = sapply(mono_groups, function(x) paste(sort(unique(na.omit(map_to_LDH(x)))), collapse = " + ")),
  Gene_Node       = cal_nodes,
  Species_Set     = sapply(mono_groups, function(x) paste(sort(unique(na.omit(map_to_species(x)))), collapse = " + ")),
  Num_Gene_Tips   = sapply(mono_groups, length),
  Species_Age_Myr = round(matched_ages * 100, 2),
  Min_Bound_Myr   = round((matched_ages * 0.90) * 100, 2),
  Max_Bound_Myr   = round((matched_ages * 1.10) * 100, 2),
  MCMCtree_Tag    = cal_tree$node.label[cal_nodes - length(cal_tree$tip.label)],
  stringsAsFactors = FALSE
) %>%
  arrange(desc(Species_Age_Myr))

write.csv(cal_summary, "calibration_all_merged_dnds_gene_summary.csv", row.names = FALSE)

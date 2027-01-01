# this is used for dN/dS
import csv
import re
import numpy as np
from Bio import AlignIO
from Bio.Seq import Seq
from Bio.codonalign.codonseq import CodonSeq, cal_dn_ds
from scipy.spatial.distance import squareform
from scipy.cluster.hierarchy import linkage, to_tree

MAFFT_ALN_FILE = "sorted_fastas/merged_all_CDS.fa.aln.fa"

def load_macse_alignment(aln_file):
    alignment = AlignIO.read(aln_file, "fasta")
    for rec in alignment:
        # Uppercase and replace MACSE '!' frameshifts with '-'
        clean_seq = str(rec.seq).upper().replace("!", "-")
        # Trim trailing bases so length is a multiple of 3
        trim_len = len(clean_seq) - (len(clean_seq) % 3)
        rec.seq = Seq(clean_seq[:trim_len])
    return alignment

def pair_dn_ds_ng86(seq1, seq2):
    """Filter out gapped/ambiguous codons per pair and compute Nei-Gojobori dN/dS."""
    valid_c1, valid_c2 = [], []
    valid_bases = set("ACGT")

    for i in range(0, len(seq1), 3):
        c1 = seq1[i:i+3]
        c2 = seq2[i:i+3]
        if len(c1) == 3 and len(c2) == 3:
            if set(c1).issubset(valid_bases) and set(c2).issubset(valid_bases):
                # Skip stop codons
                if c1 not in ("TAA", "TAG", "TGA") and c2 not in ("TAA", "TAG", "TGA"):
                    valid_c1.append(c1)
                    valid_c2.append(c2)

    if len(valid_c1) < 10:
        return np.nan

    cs1 = CodonSeq("".join(valid_c1))
    cs2 = CodonSeq("".join(valid_c2))
    dN, dS = cal_dn_ds(cs1, cs2, method="NG86")

    # Prevent division by zero when dS is 0 (identical synonymous sites)
    if dS is None or np.isnan(dS) or dS <= 1e-6:
        return np.nan
    return float(dN / dS)

def compute_dn_ds_matrix(msa):
    dn_ds_results = {}
    n = len(msa)
    for i in range(n):
        for j in range(i + 1, n):
            w = pair_dn_ds_ng86(str(msa[i].seq), str(msa[j].seq))
            dn_ds_results[(msa[i].id, msa[j].id)] = w
    return dn_ds_results

header_pattern = re.compile(
    r"^>(?P<CDS>\S+)\s+(?P<protein_name>.+?)\s+\[(?P<species>[^\]]+)\]\s*\|\s*(?P<OG>\S+)"
)

def build_omega_matrix_and_means(cds_records, dn_ds_results):
    records_meta = []
    key_to_idx = {}

    for idx, (header, seq) in enumerate(cds_records):
        match = header_pattern.search(header)
        if match:
            cds_id = match.group("CDS")
            protein_name = match.group("protein_name")
            species = match.group("species")
        else:
            cds_id = header.lstrip(">").split()[0]
            protein_name = None
            species = "Unknown"

        records_meta.append((cds_id, species, protein_name))
        key_to_idx[header] = idx
        key_to_idx[cds_id] = idx

    n = len(records_meta)
    mat = np.full((n, n), np.nan)
    np.fill_diagonal(mat, 0.0)

    for (a, b), w in dn_ds_results.items():
        if w is not None and not np.isnan(w) and not np.isinf(w):
            if a in key_to_idx and b in key_to_idx:
                i, j = key_to_idx[a], key_to_idx[b]
                mat[i, j] = w
                mat[j, i] = w

    omega_means = {}
    labels = []

    for i, (cds_id, species, protein_name) in enumerate(records_meta):
        row_vals = np.delete(mat[i, :], i)
        valid_vals = row_vals[~np.isnan(row_vals)]
        mean_w = float(np.mean(valid_vals)) if len(valid_vals) > 0 else np.nan

        omega_means[cds_id] = (species, protein_name, mean_w)
        labels.append(f"{cds_id}_{species}")

    return omega_means, mat, labels

def hier_clust(mat):
    mat_clean = np.clip(mat, 1e-4, 5.0)
    valid = mat_clean[~np.isnan(mat_clean) & (mat_clean > 0)]
    median_w = np.median(valid) if len(valid) > 0 else 0.1
    mat_clean = np.where(np.isnan(mat_clean), median_w, mat_clean)

    mat_log = np.log10(mat_clean)
    mat_dist = mat_log - np.nanmin(mat_log)
    np.fill_diagonal(mat_dist, 0.0)

    return linkage(squareform(mat_dist, checks=False), method="average")

def linkage_to_newick(Z, labels):
    tree = to_tree(Z, rd=False)

    def build_newick(node, newick, parent_dist, leaf_names):
        if node.is_leaf():
            clean_name = (
                leaf_names[node.id]
                .replace(" | ", "_")
                .replace(" ", "_")
                .replace(":", "_")
            )
            return f"{clean_name}:{parent_dist - node.dist:.6f}{newick}"
        else:
            newick = f"):{parent_dist - node.dist:.6f}{newick}" if len(newick) > 0 else ");"
            newick = build_newick(node.get_left(), newick, node.dist, leaf_names)
            newick = build_newick(node.get_right(), f",{newick}", node.dist, leaf_names)
            return f"({newick}"

    return build_newick(tree, "", tree.dist, labels)

if __name__ == "__main__":
    msa = load_mafft_alignment(MAFFT_ALN_FILE)
    cds_records = [(f">{rec.description}", str(rec.seq)) for rec in msa]

    dn_ds_results = compute_dn_ds_matrix(msa)
    omega_means, mat, labels = build_omega_matrix_and_means(cds_records, dn_ds_results)

    with open("sorted_fastas/merged_all_mean_dnds_per_CDS.csv", "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["cds_id", "Species", "protein_name", "Mean_dN_dS"])
        for acc, (species, protein_name, mean_w) in omega_means.items():
            writer.writerow([acc, species, protein_name, mean_w])

    Z = hier_clust(mat)
    nwk_string = linkage_to_newick(Z, labels)
    with open("sorted_fastas/merged_all_dnds_rate_dendrogram.nwk", "w", encoding="utf-8") as f:
        f.write(nwk_string + "\n")

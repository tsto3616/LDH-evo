# everything is fully contained within this script, no other scripts are required

import re
import pandas as pd
from pathlib import Path
import subprocess
from Bio import Entrez, SeqIO
import os
import time

# from platypus roots - found through the OG search!
OG_roots = [
    "OG0001780", # platypus protein: NP_001121092.1 - 83 total proteins
    "OG0007489", # platypus protein: XP_028931082.1, XP_028931083.1 - 39 total proteins
    "OG0009172", # platypus protein: XP_028914549.1 - 33 total proteins
    "OG0025204"  # platypus protein: XP_028914550.1 - 4 total proteins
]

Entrez.email = "thomas.stocker@sydney.edu.au"

# now to filter the proteins by the OG term
def extract_OG(file_path, OG_roots):
    target_ogs = {og.strip() for og in OG_roots}
    header_pattern = re.compile(
        r"lcl\|(?P<Species_acc>.+?)_prot_(?P<Protein_acc>.+?)_\d+(?=\s|$)"
    )
    records = []

    with open(file_path, "r", encoding="utf-8") as f:
        for line in f:
            if ":" not in line:
                continue
            root_og, rest = line.split(":", 1)
            root_og = root_og.strip()

            if root_og in target_ogs:
                # finditer grabs every protein on the line, not just the first
                for match in header_pattern.finditer(rest):
                    row = match.groupdict()
                    row["Root_OG"] = root_og
                    records.append(row)

    return pd.DataFrame(records, columns=["Root_OG", "Species_acc", "Protein_acc"])

# fetch the protein sequence in FASTA format from NCBI Entrez for a given accession
def fetch_protein_record(df):
    df = df.rename(columns={"root_OG": "Root_OG", "protein_acc": "Protein_acc"})
    df["Root_OG"] = df["Root_OG"].str.strip()
    df["Protein_acc"] = df["Protein_acc"].str.strip()

    if df.empty:
        print("DataFrame is empty—check your extract_OG filter.")
        return

    os.makedirs("sorted_fastas", exist_ok=True)
    chunk_size = 200

    # Iterate per OG group so every protein in that OG is fetched and written
    for og, group in df.groupby("Root_OG"):
        protein_ids = group["Protein_acc"].dropna().unique().tolist()
        print(f"[{og}] Fetching {len(protein_ids)} proteins...")

        out_path = f"sorted_fastas/{og}.fasta"
        written = 0

        with open(out_path, "w", encoding="utf-8") as out_fh:
            for i in range(0, len(protein_ids), chunk_size):
                batch = protein_ids[i:i + chunk_size]
                handle = Entrez.efetch(
                    db="protein",
                    id=",".join(batch),
                    rettype="fasta",
                    retmode="text"
                )

                for record in SeqIO.parse(handle, "fasta"):
                    record.description = f"{record.description} | {og}"
                    SeqIO.write(record, out_fh, "fasta")
                    written += 1

                handle.close()
                time.sleep(0.4)  # Stay under NCBI's 3 requests/sec rate limit

        print(f"[{og}] Wrote {written}/{len(protein_ids)} sequences to {out_path}")

df = extract_OG("orthogroups.txt", OG_roots)

fetch_protein_record(df)


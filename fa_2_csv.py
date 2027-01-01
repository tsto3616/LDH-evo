# this is for the formatting of the merged files for the csv output 

import csv
import re
import pandas as pd

def parse_fasta_headers_to_table(fasta_path, out_csv):
    header_pattern = re.compile(
        r"^>(?P<protein>\S+)\s+(?P<protein_name>.+?)\s+\[(?P<species>[^\]]+)\]\s*\|\s*(?P<OG>\S+)"
    )
    
    records = []

    with open(fasta_path, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith(">"):
                match = header_pattern.search(line.strip())
                if match:
                    records.append(match.groupdict())

    df = pd.DataFrame(records, columns=["protein", "protein_name", "species", "OG"])
    
    df.to_csv(out_csv)

# all merged
parse_fasta_headers_to_table(
    fasta_path="sorted_fastas/merged_all_proteins.fasta",
    out_csv="sorted_fastas/merged_all_phylogeny_metadata.csv"
)
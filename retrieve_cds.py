# this is for the CDS retrieval from the LDH protein accessions 
# convert the csv data into fasta 
# all is contained within this script - needs repeating for each csv!
import pandas as pd
import subprocess
from Bio import Entrez, SeqIO
import io
import time

df = pd.read_csv("sorted_fastas/merged_all_phylogeny_metadata.csv")

accessions = df["protein"].dropna().astype(str).unique().tolist()
print("Accessions collected:", accessions)

# retrieve genbank data
Entrez.email = "thomas.stocker@sydney.edu.au"

# Map protein_acc -> OG from your DataFrame
acc_to_og = dict(zip(df["protein"].str.strip(), df["OG"].str.strip()))

def fetch_cds_from_protein(protein_acc, og_id):
    try:
        handle = Entrez.efetch(db="protein", id=protein_acc,
                               rettype="gb", retmode="text")
        record = SeqIO.read(handle, "genbank")
        handle.close()
    except Exception as e:
        print(f"Error fetching {protein_acc}: {e}")
        return None, None

    # Extract protein name and species directly from the GenBank protein record
    species = record.annotations.get("organism", "Unknown species")
    protein_name = record.description.split(" [")[0]

    for feature in record.features:
        if feature.type == "CDS":
            coded_by = feature.qualifiers.get("coded_by", [""])[0]
            # Handle 'complement(NM_001165414.2:198..1283)' or 'NM_001165414.2:198..1283'
            nuc_acc = coded_by.replace("complement(", "").split(":")[0]

            try:
                h2 = Entrez.efetch(db="nuccore", id=nuc_acc,
                                   rettype="fasta_cds_na", retmode="text")
                cds_text = h2.read()
                h2.close()

                # Parse returned CDS records and select the one matching protein_acc
                for cds_rec in SeqIO.parse(io.StringIO(cds_text), "fasta"):
                    if f"_cds_{protein_acc}_" in cds_rec.id or f"[protein_id={protein_acc}]" in cds_rec.description:
                        new_header = f">{nuc_acc} {protein_name} [{species}] | {og_id}"
                        formatted_cds = f"{new_header}\n{str(cds_rec.seq)}\n"
                        return nuc_acc, formatted_cds

            except Exception as e:
                print(f"Error fetching CDS for {protein_acc}: {e}")
                return None, None

    print(f"No matching CDS feature found for {protein_acc}")
    return None, None

# Generate the formatted CDS records
cds_records = []

for acc in accessions:
    og_id = acc_to_og.get(acc, "Unknown_OG")
    nuc_acc, cds = fetch_cds_from_protein(acc, og_id)
    if cds:
        cds_records.append((acc, nuc_acc, cds))
        print(f"Retrieved CDS for {acc} --> {nuc_acc}")
    else:
        print(f"No CDS found for {acc}")
    time.sleep(0.4)  # Stay within NCBI's 3 requests/sec rate limit

# save the CDS
with open("sorted_fastas/merged_all_CDS.fa", "w") as f:
    for protein_acc, nuc_acc, cds in cds_records:
        f.write(cds)
        
df = pd.DataFrame(cds_records, columns=["protein", "cds_accession", "cds"])

df = df.drop(columns="cds")

metadata = pd.read_csv("sorted_fastas/merged_all_phylogeny_metadata.csv")

df = metadata.merge(df, on="protein", how="outer")

df.to_csv("sorted_fastas/all_merged_CDS_metadata.csv")

MAFFT_EXE = r"C:\Users\tsto3616\Downloads\mafft-win\mafft.bat"
IQTREE_EXE = r"C:\Users\tsto3616\Downloads\iqtree-3.1.3-Windows\bin\iqtree3.exe"

# align through MAFFT
def run_mafft(fasta_path):
    aln_path = str(fasta_path) + ".aln.fa"
    cmd = [MAFFT_EXE, "--auto", str(fasta_path)]
    with open(aln_path, "w") as out:
        subprocess.run(cmd, stdout=out, check=True)
    return aln_path

# perform the phylogeny
def run_iqtree(aln_path):
    cmd = [
        IQTREE_EXE,
        "-s", aln_path,
        "-m", "MFP",
        "-bb", "1000",
        "-nt", "AUTO"
    ]
    subprocess.run(cmd, check=True)

run_mafft("sorted_fastas/merged_all_CDS.fa")
run_iqtree("sorted_fastas/merged_all_CDS.fa.aln.fa")
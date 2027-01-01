# this is to merge all fasta and make one phylogeneti tree 
import subprocess

fasta_files = [
    "sorted_fastas/OG0001780.fasta",
    "sorted_fastas/OG0007489.fasta",
    "sorted_fastas/OG0009172.fasta",
    "sorted_fastas/OG0025204.fasta"
]

output_file = "sorted_fastas/merged_all_proteins.fasta"

with open(output_file, "w", encoding="utf-8") as out_f:
    for fname in fasta_files:
        with open(fname, "r", encoding="utf-8") as in_f:
            content = in_f.read().strip()
            if content:
                out_f.write(content + "\n")

print(f"Merged {len(fasta_files)} files into {output_file}")

# executables for the phylogeny etc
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

run_mafft("sorted_fastas/merged_all_proteins.fasta")

run_iqtree("sorted_fastas/merged_all_proteins.fasta.aln.fa")

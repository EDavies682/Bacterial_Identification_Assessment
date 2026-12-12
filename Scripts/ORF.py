import pandas as pd
import matplotlib.pyplot as plt
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
from scipy.stats import linregress

# Read sequences
file_path = "Output/Sequences/combined_sequences.fasta"
all_sequences = list(SeqIO.parse(file_path, "fasta"))

# Get representative sequence ids
with open("Output/Tables/rep_seq_ids.txt") as fh:
    select_ids = {line.strip() for line in fh if line.strip()}
sequences = [rec for rec in all_sequences if rec.id in select_ids]

print(f"Total sequences loaded: {len(sequences)}")

# Translate DNA sequences to proteins (longes ORF)
aa_sequences = []

for record in sequences:

    # Extract the DNA sequence from the FASTA record
    dna_seq = record.seq

    # Track the longest ORF and which reading frame it came from
    best_orf = ""
    best_frame = None

    # The reading frame of the seqences is unknown, so check all three
    for frame in range(3):

        # Translate the DNA sequence starting at the given frame
        # to_stop = False means translation continues through stop codons
        protein = dna_seq[frame:].translate(to_stop=False)

        # Split translated protein at stop codons ("*")
        fragments = str(protein).split("*")
        frame_longest = max(fragments, key=len)

        # Keep track of the longest ORF found so far across all frames
        if len(frame_longest) > len(best_orf):
            best_orf = frame_longest
            best_frame = frame

    # Store the longest ORF as a Seq object
    best_protein = Seq(best_orf)

    aa_record = SeqRecord(
        best_protein,
        id=record.id,
        description=record.description,
        annotations={"type": "longest ORF", "frame": best_frame}
    )
    aa_sequences.append(aa_record)

# Write translated sequences
SeqIO.write(aa_sequences, "Output/Sequences/translated.fasta", "fasta")

results = []

# Create python set containing letters to represent ambiguous or rare amino acids
ambiguous_aas = set("XBZJUO")

# Creates a data frame
for record in aa_sequences:
    seq_str = str(record.seq)
    prot = ProteinAnalysis(seq_str)

    ambig_count = sum(aa in ambiguous_aas for aa in seq_str)
    if ambig_count > 0:
        continue  # skip sequences with ambiguous sites

    aa_freqs = prot.amino_acids_percent

    row = {
        "id": record.id,
        "length": len(seq_str),
        "mol_weight": prot.molecular_weight(),
        "iso_point": prot.isoelectric_point(),
        "gravy": prot.gravy(),
        "ambig_count": ambig_count
    }
    row.update(aa_freqs)
    results.append(row)

df = pd.DataFrame(results)
df.to_csv("Output/Tables/prot_stats.csv", index=False)

df.plot(
    kind="scatter",
    x="length",
    y="mol_weight",
    c="id",
    colormap="Set1",
    s=150,
    grid=True
)
plt.xlabel("Sequence Length")
plt.ylabel("Molecular Weight")
plt.savefig("Output/Figures/prot_len_mw.png", dpi=500) 

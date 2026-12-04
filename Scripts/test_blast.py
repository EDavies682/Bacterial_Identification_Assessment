#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Dec  2 21:38:06 2026

@author: epsilonamirjoorabi
"""

import pandas as pd
import time
from Bio import SeqIO
from Bio.Blast import NCBIWWW, NCBIXML

file_path = "Output/Sequences/translated.fasta"
sequences = list(SeqIO.parse(file_path, "fasta"))

# Identify yourself to NCBI
NCBIWWW.email = "e.daviest4@gmail.com"

output_info = []

for i, record in enumerate(sequences, start=1):

    print(
        f"\nSubmitting sequence {i}/{len(sequences)}: "
        f"{record.id} ({len(record.seq)} amino acids)",
        flush=True
    )

    start = time.time()

    try:
        blast_out = NCBIWWW.qblast(
            "blastp",
            "nr",
            str(record.seq),
            hitlist_size=50,
            expect=1e-5,
            format_type="XML"
        )

        print(
            f"BLAST completed in {(time.time() - start)/60:.2f} minutes",
            flush=True
        )

        blast_results = NCBIXML.read(blast_out)
        blast_out.close()

        for alignment in blast_results.alignments:
            for hsp in alignment.hsps:
                output_info.append({
                    "Query_ID": record.id,
                    "Subject": alignment.title,
                    "Score": hsp.score,
                    "Length": hsp.align_length,
                    "E-value": hsp.expect,
                    "Identity": hsp.identities
                })

        print(f"Retrieved {len(blast_results.alignments)} alignments")

    except Exception as e:
        print(f"Error processing {record.id}: {e}")

    # Save results progressively, so you don't lose everything
    pd.DataFrame(output_info).to_csv(
        "Output/Tables/blast_results.csv",
        index=False
    )

print("\nAll sequences processed.")
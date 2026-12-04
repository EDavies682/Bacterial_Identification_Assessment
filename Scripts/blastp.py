#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Dec  2 19:09:19 2026

@author: epsilonamirjoorabi
"""

import pandas as pd
from Bio import SeqIO
from Bio.Blast import NCBIWWW
from Bio.Blast import NCBIXML


# Read sequences
# file_path = "Output/Sequences/translated.fasta"
file_path = "/Users/epsilonamirjoorabi/Bioinformatics/Lessons/Assessments/Pipeline/Bacterial_Identification_Assessment/Output/Sequences/translated.fasta"

sequences = list(SeqIO.parse(file_path, "fasta"))

# Empty list to store output info for each hit
output_info = []

for record in sequences:

    # run BLAST query of NCBI non-redundant database
    blast_out = NCBIWWW.qblast(
        "blastp", "nr", str(record.seq),
        hitlist_size=50,
        expect=1e-5,
        format_type='XML'
    )

    # get the results of blast query
    blast_results = NCBIXML.read(blast_out)
    
    # Access the alignment details
    for alignment in blast_results.alignments:
        for hsp in alignment.hsps:
            output_info.append({
                "Query_ID": record.id,
                "Sequence": alignment.title,
                "Score": hsp.score,
                "Length": hsp.align_length
                })

blast_df = pd.DataFrame(output_info)
blast_df.to_csv("Output/Tables/blast_results.csv")
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Dec  2 19:09:19 2026

@author: epsilonamirjoorabi
"""

from Bio import SeqIO
from Bio.Blast import NCBIWWW
from Bio.Blast import NCBIXML


# Read sequences
# file_path = "Output/Sequences/translated.fasta"
file_path = "/Users/epsilonamirjoorabi/Bioinformatics/Lessons/Assessments/Pipeline/Bacterial_Identification_Assessment/Output/Sequences/translated.fasta"

sequences = list(SeqIO.parse(file_path, "fasta"))

for record in sequences:

    # run BLAST query of NCBI non-redundant database
    blast_out = NCBIWWW.qblast(
        "blastp", "nr", str(record.seq),
        url_base='https://blast.ncbi.nlm.nih.gov/Blast.cgi',
        hitlist_size=50,
        expect=1e-5,
        format_type='XML'
    )

    # collect the results of blast query
    blast_results = NCBIXML.read(blast_out)

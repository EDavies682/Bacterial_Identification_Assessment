#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Dec  2 17:16:40 2026

@author: epsilonamirjoorabi
"""

from subprocess import call
import pandas as pd
import sys

script1_info = pd.DataFrame([
    {"int": "bash", "script":"Scripts/sort_files.sh", "job": "combine all FASTA files and record what outlets each sequence belongs to."},
    {"int": "Rscript", "script": "Scripts/JC69_PCoA.R", "job": "perform PCoA using JC69 distances."},
    {"int": "Rscript", "script": "Scripts/K-means.R", "job": "perform K-means clustering and select representatives for each cluster."},
    {"int": sys.executable, "script": "Scripts/ORF.py", "job": "identify plausible ORFS in the sequences and select the most appropriate"}
])

script2_info = pd.DataFrame([
    {"int": "Rscript", "script": "Scripts/JC69_PCoA.R", "job": "perform PCoA using JC69 distances."}
])

for index, row in script1_info.iterrows():
    
    print("Running", row['script'],
          "to", row['job'])
    
    command = [row["int"],
               row["script"]]
    
    if call(command) != 0:
        print("Error running", row['script'])
        sys.exit(1)
    else:
        print(row['script'], " has run successfully")

print("Protein sequences are outputted to ")
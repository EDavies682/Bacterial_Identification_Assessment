#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Dec  2 17:16:40 2026

@author: Eleanor Davies
"""

from subprocess import call
import pandas as pd
import sys
import subprocess as sub
from pathlib import Path


# Scripts and commands to run in the first half of the pipeline
script1_info = pd.DataFrame([
    {"int": "bash", "script":"Scripts/sort_files.sh",
     "job": "combine all FASTA files and record what outlets each sequence belongs to.",
     "type": "script"},
    {"int": "mafft", "script": "mafft --auto --adjustdirection --preservecase Output/Sequences/combined_sequences.fasta > Output/Sequences/DNA_alignment.fasta",
     "job": "Runs msa on the sequences using mafft",
     "type": "command"},
    {"int": "Rscript", "script": "Scripts/JC69_PCoA.R",
     "job": "perform PCoA using JC69 distances.",
     "type": "script"},
    {"int": "Rscript", "script": "Scripts/K-means.R",
     "job": "perform K-means clustering and select representatives for each cluster.",
     "type": "script"},
    {"int": sys.executable, "script": "Scripts/ORF.py",
     "job": "identify plausible ORFS in the sequences and select the most appropriate",
     "type": "script"}
])


# Scripts and commands to run in the second half of the pipeline
script2_info = pd.DataFrame([
    {"int": "bash", "script":"Scripts/prot_mafft.sh",
     "job": "Combine desired protein sequences into one file and align with mafft",
     "type": "script"},
    {"int": "Rscript", "script":"Scripts/tree.R",
     "job": "Compare distance models and build a phylogeny. This script may take a while due to running bootstrapping.",
     "type": "script"}
])


# Run the scripts/commands in the dataframes
def run_scripts(script_info):
    
    for i, row in script_info.iterrows():
        
        if row['type'] == "script":
            print("Running", row['script'],
                  "to", row['job'])
            
            command = [row["int"],
                       row["script"]]
            
            if call(command) != 0:
                print("Error running", row['script'])
                sys.exit(1)
            else:
                print(row['script'], " has run successfully")
        
        else:
            
            print("Running", row['int'])
            
            if call(row['script'], shell = True) != 0:
                print("Error running", row['int'])
                sys.exit(1)
            else:
                print(row['int'], "has run successfully")


# Pause the pipeline for the user to run NCBI blastp
def pause():
    
    print("ORFs saved to Output/Sequences/translated.fasta. Pipeline paused. \n")
    print("To continue, run blastp on NCBI, record accession ids of representative sequences & outgroup in a text file named rep_ids.txt, seperating each id with a new line. Then place rep_ids.txt in Output/Sequences/Representatives. Once you have done this, type 'resume' to continue. \n")
    print("To stop here, type 'end' to stop the programme. \n")

    blast_reps = Path("Output/Sequences/Representatives")

    while True:
        next_step = input(">> ").strip().lower()
        
        if next_step == "resume" and any(blast_reps.glob("rep_ids.txt")) == True:
            print("Representative files found \nResuming pipeline...\n")
            break
        elif next_step == "resume":
            print("rep_ids.txt not found. Please make sure the name is correct and the file is in Output/Sequences/Representatives. Then type 'resume' to continue.")
        elif next_step == "end":
            print("Terminating pipeline.")
            sys.exit(0)
        else:
            print("Unrecognised input. Please type 'resume' to continue or 'end' to terminate:")


# Run mafft
def runmafft():
    
    rep_file = open("Output/Sequences/Representatives/rep_ids.txt")

    rep_list = rep_file.read().splitlines()
    
    for i, x in enumerate(rep_list):
        
        print("Downloading", x)
        
        acc_com = "efetch -db protein -id " + x + " -format fasta > Output/Sequences/Representatives/" + x + ".fasta"
        
        if call(acc_com, shell = True) != 0:
            print("Error: unable to download protein with accession", x)
            sys.exit(1)


# Whether to run full pipeline or only the second half

# Only one argument allowed: either "second" or "nostop"
if len(sys.argv) == 2 and sys.argv[1] != "second" and sys.argv[1] != "nostop" or len(sys.argv) > 2:
    print("Unrecognised argument/s")
    sys.exit(1)
    
# If there are no arguments, the script will run, pause to allow NCBI blastp, and resume when the user inputs resume.
elif len(sys.argv) == 1:
    run_scripts(script1_info)
    pause()
    
# If the argument "nostop" is used, script will run without the pause.
elif sys.argv[1] == "nostop":
    run_scripts(script1_info)

# If the argument "second" is used, only this second part will run.

# runmafft()

run_scripts(script2_info)























#!/bin/bash

Output/Tables/rep_seq_ids.txt

seqkit grep -f Output/Tables/rep_seq_ids.txt Output/Sequences/translated.fasta > Output/Sequences/all_proteins.fasta

cat Output/Sequences/Representatives/*.fasta >> Output/Sequences/all_proteins.fasta

mafft --auto Output/Sequences/all_proteins.fasta > Output/Sequences/aligned_proteins.fasta

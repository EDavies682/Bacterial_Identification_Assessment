#!/bin/bash

seqkit grep -f Output/Tables/rep_seq_ids.txt Output/Sequences/translated.fasta > Output/Sequences/all_proteins.fasta

for file in $(cat Output/Sequences/References/ref_seq_ids.txt); do
	cat Output/Sequences/References/"${file}".fasta
done >> Output/Sequences/all_proteins.fasta

mafft --auto Output/Sequences/all_proteins.fasta > Output/Sequences/aligned_proteins.fasta

#!/bin/bash

# Creates a new directory for the sequence files
mkdir -p Output/Sequences/all_DNA_sequences

# Creates a csv to store info on which sequences were found at which outlets
echo "Sequence, Outlet" > Output/Tables/sequence_outlets.csv

# Moves the sequences to the new directory, copying accross the outlet id
for dir in Input/sequences_by_outlet/*/; do

	outlet=$(basename "$dir")

	for file in "$dir"/*; do
		
		filename=$(basename "$file")
		seqname=${filename%.fasta}
		cp "$file" "Output/Sequences/all_DNA_sequences/${outlet}_${filename}"

		echo "$seqname,$outlet" >> Output/Tables/sequence_outlets.csv
	done
done

cat Output/Sequences/all_DNA_sequences/*.fasta > Output/Sequences/combined_sequences.fasta

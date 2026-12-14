# Bacterial Gene Identification and Phylogenetics Pipeline

This pipeline starts with DNA sequences, performs principle coordinate analysis (PCoA) and K-means clustering, translates a representative sequence from each cluster, pauses for the user to run BLASTp on through the NCBI webpage, and builds a phylogeny based on the cluster representatives and protein sequences identified by the user with BLASTp.

## Running the Pipeline

First clone the repository:

```bash

git clone https://github.com/EDavies682/Bacterial_Identification_Assessment.git
cd Bacterial_Identification_Assessment

```

Then create the environment:

```bash

conda env create --file environment.yml

```

To run the full pipeline or the first half, which will pause to allow NCBI BLASTp to be run by the user:

```bash

python main.py

```
(or python3 main.py)

Then, when prompted, run NCBI BLASTp save results in the specified file and directory, and type "resume" to continue. Alternatively, type "end" to terminate.

If BLASTp has been previously run and accessions for desired proteins have already been placed in Output/Sequences/References/ref_seqs.txt, the pipeline can be ran without stopping:

```bash

main.py nostop

```

The second half of the pipeline can also be run by itself:

```bash

main.py second

```

## Dependencies

Software:
  - mafft
  - biopython
  - entrez-direct
  - matplotlib
  - numpy
  - pandas
  - scipy
  - seqkit
  - wget

R Packages:
  - ape
  - ggplot2
  - cluster
  - tidyverse
  - Biostrings
  - pheatmap
  - phangorn
  - phytools
  - patchwork
  - treesurgeon

## Pipeline and Code
### Main.py
Main.py runs the pipeline automatically, except when it pauses for the user to run BLASTp online. While I initially attempted to call NCBI blast with biopython or bash, this proved to take far longer than using the web interface. Furthermore, I decided it was better for the user to use their judgement when selecting proteins as references, rather than write code to perform that selection.

### sort_files.sh
This concatenates all the FASTA files into one and creates a csv which stores which outlet each sequence came from.

### DNA MSA
main.py then calls the shell to perform multiple sequence alignment (msa) on all of the DNA sequences, using MAFFT (–auto, –adjustdirection). The "auto" flag allows MAFFT to automatically select the alignment strategy based on the data provided, while the "adjustdirection" flag lets MAFFT reverse the direction of sequences where it aids alignment.

### JC69_PCoA.R
This script calculates pairwise distances for the alignment, using the Jukes-Cantor model (JC69) to account for substitutions that are not directly observed. This is especially important given this particular dataset which involves bacterial sequences from different phyla. The resulting distance matrix was used as the basis for principle coordinate analysis (PCoA).

### K-means.R
This code begins by calculates silhouette widths for k values (number of clusters) from 2 to 10, for the first four PCoA axes. The k value which produced the largest mean is then used to perform k-means clustering. A chi-squared test of independence is then performed on the sequences, to compare the clusters they belong to with the outlet they came from. To corroborate the chi-squared test of independence, a generalised linear model is fitted for the cluster and outlet, one including and one excluding interaction terms between these two variables. The two models are then compared with an anova, using the Rao test. Pearson’s residuals and percentage contributions are returned for each outlet-cluster combination, and a heatmap is generated, so that the outlet-cluster combinations contributing most to the chi-square statistic can be identified.
For each cluster in the first two PCoA axes, the sequence closest to the mean coordinate of the cluster is selected as a representative. This is because it is most likely to have a sequence similar to all the other sequences in the cluster.

### ORF.py
This script first converts representative DNA sequences into amino acid sequences, continuing to translate through stop codons, and checking all three forward reading frames, as the reading frame is unknown at this point. Then it splits the translated sequences t stop codons, and the longest stop-free sequence found across all reading frames is saved for each representative sequence, as it is most likely to be all or part of an open reading frame.

### NCBI BLASTp


Requirements: Accessions of desired homologues must be placed in the text file: Output/Sequences/References/ref_seqs.txt. Each accession must be on its own line.
An accession of an outgroup must be selected and placed last.

The ref_seqs.txt from when I ran the pipeline is already there and can be used, or replaced.

What I did specifically:
When running the BLASTp on the NCBI website, I selected the clustered non-redundant protein database, in order to maximise taxonomic breadth. I filtered the hits to include only those with 100% percentage coverage to reduce gaps in the future alignment, and an e-value of 1e-5 or less, to ensure that the relation was statistically significant. I then selected the four hits with the highest percentage identity to the queries. Following this, I re-ran blast with the non-redundant protein database, to increase my chances of getting a hit, and pre-filtered to exclude the phyla Actinomycetota and Bacillota, as their common ancestor is also the common ancestor of the homologues returned by the previous BLASTp search. Once again, I filtered the hits to include only those with 100% percentage coverage and an e-value of 1e-5 or less. I searched for a hit belonging to any of the phyla Chloroflexota, Dormibacterota, Armatimonadota, or Eremiobacterota, as these are the phyla closely related to Actinomycetota and Bacillota. However, I avoided CPR as they have highly streamlined genomes. With these criteria and filters, I selected the blast hit with the highest percentage identity to any query.

After reading the accessions selected BLASTp hits from the required text file, main.py will automatically download the proteins.

### prot_mafft.sh
This script combines the downloaded proteins in a file with the predicted proteins of the reference sequences.
MAFFT (–auto) is then run on the predicted proteins of reference sequences, reference proteins, and outgroup protein.

### Tree.R
The script evaluates three amino acid substitution models using the modelTest funciton of phangorn: JTT, WAG, and LG. The model with the highest AICcw is used to calculate distances of the aligned proteins outputted by MAFFT. AICcw is used to select the best model, as it corrects for smaller datasets, and weighs the models against each other.

The script then builds a phylogeny with neighbour joining (NJ), followed by a another tree using maximum likelihood (ML), which is then validated with bootstrapping (100 bootstrap replicates, with NNI optimisation enabled). Both trees are rooted at the selected outgroup protein sequence. A cophylo plot was used to visualise the difference in branch structures between the NJ and ML trees.

### Reflection
I chose JC69 correction to account for multiple substitutions between the sequences. This is important, as the sequences span two phyla. For K-means, I tested k values of 2-10 and selected the value with the highest mean silhouette width. For each representative, I chose the sequence closest to the cluster mean of the first two PCoA axes. This way, the representative sequences would be closest to the centres of their clusters on the PCoA plot.

When translating the representative sequences, I read all three forward reading frames, as it was unknown which was the coding frame, split the sequences based on stop codons, and saved the longest sequence for each representative.
I chose to run BLASTp manually rather than as part of the pipeline, as calling NCBI BLASTp via code took much longer than directly using the web interface, and I decided it is better for the individual to look through the results and use their scientific judgement during selection. I chose the new clustered non-redundant protein database in order to increase the taxonomic breadth of the BLASTp hits. The outgroup I chose comes from a phyla closely related to Actinomycetota and Bacillota.

I tested the JTT, WAG and LG amino acid substitution models, which are frequently used in phylogenetics. While they were trained on eukaryotic nuclear proteins, these were taken from multiple taxa, so these models are more suitable than others available with Phangorn for handling this specific data, which contains sequences from different phyla of bacteria. I used AICcw to assess these models, as it can correct for the small dataset and weighs the models against each other.
I tested both a NJ and ML tree so that I could compare them to see if the phylogeny remained stable with the different methods. I tested ML with bootstrapping, but limited the number of bootstraps at 100 to preserve the speed of the pipeline.







# Install and load packages

pkgs <- c("ape", "phangorn", "phytools", "ggplot2", "cluster", "tidyverse", "patchwork", "BiocManager")

bioc_pkgs <- c("DECIPHER")

all_pkgs <- c(pkgs, bioc_pkgs)

install_and_load <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    
    if (pkg %in% bioc_pkgs) {
      BiocManager::install(pkg)
    } else if (pkg %in% retic_pkgs) {
      py_install(pkg)
    } else {
      install.packages(pkg)
    }
  }
  library(pkg, character.only = TRUE)
}

invisible(lapply(all_pkgs, install_and_load))

# Read in the sequences as a string set
string_sequences <- readDNAStringSet("Data/combined_sequences.fasta")

# Align the sequences
aligned_sequences <- AlignSeqs(string_sequences, verbose = FALSE)

# Convert the sequences from a string set to a matrix
aligned_sequences <- as.DNAbin(aligned_sequences)

# Read in the csv showing which sequences were found at which outlets
outlet_info <- read.csv("Data/sequence_outlets.csv")

# Visualise the alignment of the sequences and save as png

png("Output/Figures/alignment_vis.png",
    width = 3000, height = 2000, res = 500)

image(
  aligned_sequences,
  show.labels = TRUE,
  show.nucs = FALSE,
  cex = 0.4,
  col = c(hcl.colors(n = 4, palette = "zissou"), "grey", "white")
)

dev.off()

# Calculate the JC69 distances

jc_dist <- ape::dist.dna(
  aligned_sequences,
  model = "JC69"
)

write.csv(jc_dist,
          "Output/Tables/jc_dist.csv")

# Perform PCoA using the JC69 distances
pcoa_result <- cmdscale(
  
  jc_dist,
  k = 4,
  eig = TRUE
  
)

# Visulalise the results:

# Extract PCoA coordinates
pcoa_point <- as.data.frame(pcoa_result$point)

# Name the first ten coordinate axes
colnames(pcoa_point) <- paste0("PCoA", seq_len(ncol(pcoa_point)))

# Add outlet information
pcoa_point |>
  rownames_to_column(var = "Sequence") |>
  left_join(outlet_info, by = "Sequence") -> pcoa_df

write.csv(pcoa_df,
          "Output/Tables/pcoa_df.csv")

# Calculate percentages from positive eigenvalues
eig <- pcoa_result$eig
variance <- 100 * eig / sum(eig[eig > 0])

saveRDS(variance, "Output/Tables/variance.rds")

# Save variance explained by the first two axes
write.csv(
  data.frame(
    
    Axis = c("PCoA1", "PCoA2", "First Two Axes"),
    Percent_variance = c(round(variance[1:2], 2),
                         round(variance[1] + variance[2], 2))
    
  )
)

# Plot PCoA1 against PCoA2
p1 <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = Outlet)) +
  geom_point(size = 2, alpha = 0.6) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance [2], 1), "%)"),
    title = "PCoA: Axes 1 and 2"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(size = 24),
    legend.title = element_text(size = 20),
    legend.text = element_text(size = 18)
  )

# Plot PCoA3 against PCoA4
png
p2 <- ggplot(pcoa_df, aes(x = PCoA3, y = PCoA4, colour = Outlet)) +
  geom_point(size = 2, alpha = 0.6) +
  labs(
    x = paste0("PCoA3 (", round(variance[3], 1), "%)"),
    y = paste0("PCoA4 (", round(variance[4], 1), "%)"),
    title = "PCoA: Axes 3 and 4"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(size = 24),
    legend.title = element_text(size = 20),
    legend.text = element_text(size = 18)
  )

# Plot the two plots to display the first four PCoA axes
PCoA_plot <- p1 + p2 +
  plot_layout(guides = 'collect')
ggsave("Output/Figures/PCoA_plot.png",
       PCoA_plot, width = 18, height = 8, dpi = 300)







# Install necessary packages
pkgs <- c("ape", "phangorn", "phytools", "tidyverse", "treesurgeon")

install_and_load <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkgs)
  }
  library(pkg, character.only = TRUE)
}

invisible(lapply(pkgs, install_and_load))

# Read in DNA sequences
aligned_prots <- read.FASTA("Output/Sequences/aligned_proteins.fasta", type = "AA")

# Test three models
model_results <- modelTest(aligned_prots, tree = NULL, model = c("JTT", "WAG", "LG"), G = FALSE, I = FALSE) |>
  as.data.frame()

write.csv(model_results, "Output/tables/distance_models.csv")

# Pick the model with highest AICcw
best_model <- model_results[which.max(model_results$AICcw), 1]

# Calculate distances
prot_dist <- dist.ml(aligned_prots, model = best_model)

# Neighbour-joining tree
nj_tree <- nj(prot_dist)

OG <- which(nj_tree$tip.label == "MIQ4461479.1 MAG: DNA-directed RNA polymerase subunit beta [Anaerolineales bacterium]")

rooted_nj_tree <- root_node(nj_tree, OG)

rooted_nj_tree$tip.label <- sub(" .*DNA-directed RNA polymerase subunit beta", " ", nj_tree$tip.label)

# Output the tree
png("Output/Figures/nj_tree.png",
    width = 4000, height = 5000, res = 500)

plot(rooted_nj_tree, cex = 0.6, no.margin = TRUE, lab4ut = "axial",
     label.offset = 0.002)

nodelabels(cex = 0.3, adj = c(1, 0), frame = "rect")

dev.off()

# Maximum likelihood tree
# Convert the alignment to phyDat format
pdat <- as.phyDat(aligned_prots)

# Calculate the likelihood of the neighbour-joining tree
fit <- pml(nj_tree, data = pdat, model = best_model)

# Optimise the tree using maximum likelihood
ml_tree <- optim.pml(
  fit,
  rearrangement = "NNI"
)

# Root the tree
rooted_ml_tree <- root_node(ml_tree$tree, OG)

# Get bootstrap replicates
bs <- bootstrap.pml(ml_tree, bs = 100, multicore = T, optNni = TRUE,
                    control = pml.control(trace = 0))

# Get bootstrap support
booted_ml_tree <- clade_support(trees = bs, con = rooted_ml_tree, digits = 2)

# Plot tree and supported values

booted_ml_tree$tip.label <- sub(" .*DNA-directed RNA polymerase subunit beta", " ", booted_ml_tree$tip.label)

png("Output/Figures/ml_tree.png",
    width = 4000, height = 5000, res = 500)

plot(booted_ml_tree, cex = 0.6, no.margin = TRUE, use.edge.length = F)
nodelabels(text = booted_ml_tree$node.label, col = "darkred", cex = 0.6,
           frame = "rect", bg = "white")

dev.off()


# Visualising the differences between the NJ and ML tree

t1 <- rooted_nj_tree
t2 <- booted_ml_tree

t1$edge.length <- NULL
t2$edge.length <- NULL

obj <- cophylo(t1, t2)

png("Output/Figures/compare_trees.png",
    width = 3000, height = 1500, res = 500)

plot(obj, link.type = "curved", link.lwd = 3, link.lty = "solid",
     link.col = make.transparent("steelblue", 0.7), fsize = 0.3,
     use.edge.lengths = F)

dev.off()








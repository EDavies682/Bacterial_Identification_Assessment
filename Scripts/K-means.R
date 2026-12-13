
# Packages
pkgs <- c("ggplot2", "cluster", "tidyverse", "pheatmap")

install_and_load <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkgs)
  }
  library(pkg, character.only = TRUE)
}

invisible(lapply(pkgs, install_and_load))

# Load pcoa_df and variance

pcoa_df <- read.csv("Output/Tables/pcoa_df.csv")
variance <- readRDS("Output/Tables/variance.rds")

# Extract 4 PCoA axes for clustering
pcoa_coords <- pcoa_df[, paste0("PCoA", 1:4)]

# Calculate Euclidean distances in the PCoA space
pcoa_dist <- dist(pcoa_coords)

# Perform k-means clustering with different numbers of clusters
k_values <- 2:10
mean_silhouette <- numeric(length(k_values))

for (i in seq_along(k_values)) {
  
  km_test <- kmeans(
    
    pcoa_coords,
    centers = k_values[i],
    nstart = 25
    
  )
  
  sil <- silhouette(km_test$cluster, pcoa_dist)
  
  mean_silhouette[i] <- mean(sil[, "sil_width"])
  
}

# Plot the results
png("Output/Figures/silhouette_plot.png",
    width = 3000, height = 2000, res = 500)
plot(
  k_values,
  mean_silhouette,
  type = "b",
  pch = 19,
  xlab = "Number of clusters (k)",
  ylab = "Mean silhouette width",
  main = "Choosing the Number of Clusters"
)
dev.off()

# Select the number of clusters with the highest mean silhouette width
optimal_k <- k_values [which.max(mean_silhouette)]

# Rerun k-means using the optimal number of clusters
set.seed(26112026)

km_optimal <- kmeans(
  
  pcoa_coords,
  centers = optimal_k,
  nstart = 25
  
)

pcoa_numeric <- pcoa_df[sapply(pcoa_df, is.numeric)]

# Score cluster assignments
pcoa_df$Clusters <- factor(km_optimal$cluster)

# Plot with points coloured by kmeans cluster

cluster_plot <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = Clusters)) +
  stat_ellipse(type = "norm",
               geom = "polygon",
               aes(group = Clusters,
                   fill = Clusters),
               alpha = 0.1,
               linetype = 0,
               show.legend = FALSE) +
  geom_point(size = 3, alpha = 0.6) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    colour = "Cluster"
  ) +
  theme_classic()
ggsave("Output/Figures/cluster_means.png",
       cluster_plot, width = 12, heigh = 8, dpi = 300)

# Get the means for each cluster
cluster_means <- aggregate(pcoa_df[, paste0("PCoA", 1:4)],
                           list(Clusters = pcoa_df$Clusters), mean)

cluster_both <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = Clusters)) +
  
  stat_ellipse(type = "norm",
               geom = "polygon",
               aes(group = Clusters),
               colour = "black",
               fill = "white",
               alpha =1,
               linetype = 0) +
  
  geom_point(size = 4, alpha = 0.5,
             shape = 16,
             aes(colour = Outlet)) +
  
  stat_ellipse(type = "norm",
               geom = "path",
               aes(group = Clusters),
               colour = "black",
               alpha = 0.6,
               linewidth = 0.2) +
  
  geom_point(data = cluster_means,
             shape = 4,
             size = 4,
             colour = "black",
             alpha = 0.5,
             stroke = 2,
             show.legend = FALSE) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    colour = "Outlet"
  ) +
  
  theme_gray()
ggsave("Output/Figures/cluster_means_family.png",
       cluster_both, width = 12, heigh = 8, dpi = 300)

# Find closest sequence to average of each cluster and save for later
pcoa_df |>
  group_by(Clusters) |>
  mutate(dist_from_mean = sqrt((PCoA1 - mean(PCoA1))^2 + (PCoA2 - mean(PCoA2))^2)) |>
  slice_min(dist_from_mean, n = 1) |>
  ungroup() |>
  select("Sequence closest to cluster mean" = Sequence,
         Clusters,
         "Outlet sequence located in" = Outlet) -> closest

# Create table with Outlet and Clusters
chi_table <- table(pcoa_df$Outlet, pcoa_df$Clusters)

# Run Chi-squared test of independence
chi_results <- chisq.test(chi_table)

# Convert data to data.frame
chi_df <- as.data.frame(chi_table)
colnames(chi_df) <- c("Outlet", "Cluster", "Freq")

# Full model which includes the interaction terms between the two sets of variables

full_glm <- glm(
  
  Freq ~ 1 + Cluster + Outlet + Outlet:Cluster,
  data = chi_df,
  family = poisson()
  
)
# Null model which excludes the interaction terms.
null_glm <- glm(
  
  Freq ~ Outlet + Cluster,
  data = chi_df,
  family = poisson()
  
)

# Compare the two models using Rao's test
compare_glm <- anova(null_glm, full_glm, test = "Rao")

# Create a contingency table of the results
summary_chi <- data.frame(
  
  model = c("chisq.test", "glm"),
  "Chi-squared" = c(chi_results$statistic, compare_glm$Rao[2]),
  df = c(chi_results$parameter, compare_glm$Df[2]),
  "p-value" = c(chi_results$p.value, compare_glm$`Pr(>Chi)`[2])
  
)

write.csv(summary_chi, "Output/Tables/chi_summary.csv")

pearson_residuals <- chi_results$residuals
write.csv(as.data.frame.matrix(round(pearson_residuals, 2)),
          "Output/Tables/pearson_resid.csv")

# Get observed and expected counts
obs_counts <- chi_results$observed
exp_counts <- chi_results$expected

# Calculate percentage contributions
cont <- (obs_counts - exp_counts)^2 / exp_counts

total_chi <- chi_results$statistic
perc_cont <- 100 * cont / total_chi

# Visualise percentage contributions with a heatmap
png("Output/Figures/chi_heatmap.png",
    width = 3000, height = 2000, res = 500)
pheatmap(perc_cont,
         display_numbers = TRUE,
         cluster_rows = TRUE,
         cluster_cols = TRUE)
dev.off()

# Finding the outlet with the largest residual for each cluster
max_resid <- data.frame(
  
  Clusters = colnames(pearson_residuals),
  "Outlet most associated with cluster" = apply(pearson_residuals, 2, function(x) names(which.max(x)))
  
)

closest |>
  left_join(max_resid, by = "Clusters") -> closest_resid

closest_resid |>
  select(
    Cluster = Clusters,
    "Sequence Closest to Cluster Mean" = "Sequence closest to cluster mean",
    "Outlet of Sequence" = "Outlet sequence located in",
    "Outlet Most Associated with Cluster" = Outlet.most.associated.with.cluster
  ) -> sorted_resid

write.csv(sorted_resid, "Output/Tables/repseq_summary.csv")

rep_sequences <- closest_resid$`Sequence closest to cluster mean`
writeLines(rep_sequences, "Output/Tables/rep_seq_ids.txt")




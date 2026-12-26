# ------------------------------------------------------------------------------
# Co-occurrence network analysis on DNA qPCR absolute abundances
# Created: 2026-04-27, Xiaoxing Lin (EMBLab)
#
# Input files (tab-delimited unless noted, in working directory):
#   ASV_annotation.csv         ASV, Phylum, Family, Genus, Guild2
#   DNA_qPCR_abundance.csv     ASV x sample, absolute qPCR abundance
#                              (first column = ASV ID, no header name)
#   ASV_table.txt              ASV x sample, counts; has both D_ and R_ columns
#                              (R_ columns dropped in this script)
#   sample_info.csv            sample_name, base_name, library, digester,
#                              compartment, month, Group2  (DNA, Group2 A/B)
#
# Required helper: source("build_and_plot_network.R")
# ------------------------------------------------------------------------------

library(WGCNA)
library(igraph)
library(tidygraph)
library(ggraph)
library(ggplot2)
library(dplyr)
library(tidyr)
library(RColorBrewer)
library(gridExtra)
library(patchwork)
library(psych)
library(Hmisc)
library(microeco)
library(ape)
library(cowplot)

set.seed(123)
source("build_and_plot_network.R")

# ---- Settings ----------------------------------------------------------------
R_range             <- seq(0.7, 0.95, 0.01)
min_sample_fraction <- 0.5
rooted_tree_file    <- "08_rooted-tree.nwk"
unrooted_tree_file  <- "08_unrooted-tree.nwk"

# ---- Read inputs -------------------------------------------------------------
asv_annotation <- read.delim("ASV_annotation.csv", check.names = FALSE)
dna_abs_matrix <- read.delim("DNA_qPCR_abundance.csv", header = TRUE,
                             row.names = 1, check.names = FALSE)
otu <- read.delim("ASV_table.txt", header = TRUE,
                  row.names = 1, check.names = FALSE)
sample_info <- read.delim("sample_info.csv", check.names = FALSE)

# DNA only: drop R_ columns from otu.
otu <- otu[, startsWith(colnames(otu), "D_"), drop = FALSE]
if (any(sample_info$library != "DNA")) {
  cat("sample_info has non-DNA samples; keeping library == 'DNA' only\n")
  sample_info <- sample_info[sample_info$library == "DNA", ]
}

stopifnot(all(c("ASV", "Genus", "Guild2") %in% colnames(asv_annotation)))
stopifnot(all(sample_info$Group2 %in% c("A", "B")))
stopifnot(all(sample_info$sample_name %in% colnames(dna_abs_matrix)))
stopifnot(all(sample_info$sample_name %in% colnames(otu)))
rownames(sample_info) <- sample_info$sample_name

cat("\nSamples:", nrow(sample_info), "\n")
print(table(sample_info$Group2, sample_info$compartment))

# ---- Functional color palette ------------------------------------------------
function_colors <- c(
  "Fermenter"  = "#8DD3C7",
  "Methanogen" = "#FB8072",
  "SAO"        = "#FDB462",
  "Others"     = "#c1c1c1")

# ---- Annotation: alias $Id + derive functional_data --------------------------
asv_annotation$Id <- asv_annotation$ASV

functional_data <- data.frame(
  Id       = asv_annotation$ASV,
  Function = asv_annotation$Guild2,
  stringsAsFactors = FALSE)
functional_data$Function[
  is.na(functional_data$Function) | functional_data$Function == ""] <- "Others"

cat("functional_data$Function distribution:\n")
print(table(functional_data$Function))

# ---- Group samples -----------------------------------------------------------
group_samples <- list(
  Effluent_A = sample_info$sample_name[
    sample_info$Group2 == "A" & sample_info$compartment == "E"],
  Effluent_B = sample_info$sample_name[
    sample_info$Group2 == "B" & sample_info$compartment == "E"],
  Sludge_A   = sample_info$sample_name[
    sample_info$Group2 == "A" & sample_info$compartment == "S"],
  Sludge_B   = sample_info$sample_name[
    sample_info$Group2 == "B" & sample_info$compartment == "S"])

for (group_label in names(group_samples)) {
  cat(sprintf("  %s: %d samples\n", group_label, length(group_samples[[group_label]])))
}

# ---- Transpose: sample x ASV -------------------------------------------------
sample_by_asv <- t(dna_abs_matrix)
cat(sprintf("\n[DNA] %d samples x %d ASVs\n",
            nrow(sample_by_asv), ncol(sample_by_asv)))

# ---- Low-frequency ASV filter, per group -------------------------------------
filtered_matrices        <- list()
filtered_functional_data <- list()

for (group_label in names(group_samples)) {
  these_samples <- intersect(group_samples[[group_label]], rownames(sample_by_asv))
  if (length(these_samples) < 3) {
    cat(sprintf("  Skip %s: only %d samples\n", group_label, length(these_samples)))
    next
  }
  group_matrix <- sample_by_asv[these_samples, , drop = FALSE]
  min_samples_present <- round(length(these_samples) * min_sample_fraction)
  asvs_kept <- colnames(group_matrix)[
    colSums(group_matrix > 0) >= min_samples_present]

  cat(sprintf("  %s: %d ASVs -> %d (>=%d/%d samples)\n",
              group_label, ncol(group_matrix), length(asvs_kept),
              min_samples_present, length(these_samples)))

  filtered_matrices[[group_label]] <- group_matrix[, asvs_kept, drop = FALSE]

  functional_group <- functional_data[functional_data$Id %in% asvs_kept, ]
  missing_asvs <- setdiff(asvs_kept, functional_group$Id)
  if (length(missing_asvs) > 0) {
    cat(sprintf("    %d ASVs unannotated -> 'Others'\n", length(missing_asvs)))
    functional_group <- rbind(functional_group,
                              data.frame(Id = missing_asvs,
                                         Function = "Others",
                                         stringsAsFactors = FALSE))
  }
  filtered_functional_data[[group_label]] <- functional_group
  cat("    function distribution:\n")
  print(table(functional_group$Function))
}

for (group_label in names(filtered_matrices)) {
  write.table(colnames(filtered_matrices[[group_label]]),
              file = paste0("filtered_ASVs_", group_label, ".txt"),
              row.names = FALSE, col.names = FALSE, quote = FALSE)
}

# ---- log2(x+1) -> Pearson -> FDR --------------------------------------------
network_list <- list()
for (group_label in names(filtered_matrices)) {
  log_matrix <- log2(filtered_matrices[[group_label]] + 1)
  correlation_result <- rcorr(as.matrix(log_matrix), type = "pearson")
  correlation_matrix <- correlation_result$r
  p_value_matrix     <- correlation_result$P

  p_adjusted_values <- p.adjust(p_value_matrix[lower.tri(p_value_matrix)],
                                method = "fdr")
  p_adjusted_matrix <- matrix(NA,
                              nrow = nrow(p_value_matrix),
                              ncol = ncol(p_value_matrix))
  p_adjusted_matrix[lower.tri(p_adjusted_matrix)] <- p_adjusted_values
  p_adjusted_matrix[upper.tri(p_adjusted_matrix)] <-
    t(p_adjusted_matrix)[upper.tri(p_adjusted_matrix)]
  diag(p_adjusted_matrix) <- 0
  rownames(p_adjusted_matrix) <- rownames(p_value_matrix)
  colnames(p_adjusted_matrix) <- colnames(p_value_matrix)

  network_list[[group_label]] <- list(
    correlation = correlation_matrix,
    p_adjusted  = p_adjusted_matrix)
}

# ---- Scale-free fit: R^2 vs threshold ----------------------------------------
r2_table <- data.frame()
for (group_label in names(network_list)) {
  similarity_matrix <- network_list[[group_label]]$correlation
  r2_values         <- numeric(length(R_range))
  mean_connectivity <- numeric(length(R_range))
  for (i in seq_along(R_range)) {
    adjacency_matrix <- ifelse(similarity_matrix > R_range[i], 1, 0)
    diag(adjacency_matrix) <- 0
    degree <- rowSums(adjacency_matrix)
    degree_nonzero <- degree[degree > 0]
    if (length(degree_nonzero) < 10) {
      r2_values[i] <- 0
      mean_connectivity[i] <- mean(degree)
      next
    }
    fit_result <- scaleFreeFitIndex(degree_nonzero, nBreaks = 10)
    r2_values[i] <- fit_result$Rsquared.SFT
    mean_connectivity[i] <- mean(degree)
  }
  r2_table <- rbind(r2_table, data.frame(
    Group = group_label,
    Threshold = R_range,
    R2 = r2_values,
    MeanConnectivity = mean_connectivity))
}

# ---- Scale-free fit plot -----------------------------------------------------
panels <- list()
for (group_label in unique(r2_table$Group)) {
  group_data <- r2_table[r2_table$Group == group_label, ]
  best_index <- which.max(group_data$R2)
  best_R     <- group_data$Threshold[best_index]
  best_R2    <- group_data$R2[best_index]

  panels[[group_label]] <- ggplot(group_data, aes(Threshold, R2)) +
    geom_line(color = "#1F78B4", linewidth = 1) +
    geom_point(color = "#1F78B4", size = 2) +
    geom_point(data = group_data[best_index, ],
               aes(Threshold, R2), color = "red", size = 4) +
    geom_hline(yintercept = 0.8, linetype = "dashed", color = "darkgreen") +
    annotate("text", x = max(R_range) - 0.02, y = 0.82,
             label = "R^2 = 0.8", color = "darkgreen", hjust = 1, size = 3) +
    annotate("text", x = best_R + 0.01, y = best_R2,
             label = sprintf("R = %.2f\nR^2 = %.3f", best_R, best_R2),
             color = "red", hjust = 0, size = 3) +
    labs(title = group_label, subtitle = "DNA",
         x = expression("Correlation threshold (R)"),
         y = expression("Scale-free topology fit"~(R^{2}))) +
    ylim(0, 1) + theme_bw() +
    theme(plot.title = element_text(hjust = 0.5, size = 12),
          plot.subtitle = element_text(hjust = 0.5, size = 10, color = "#1F78B4"))
}
combined_plot <- wrap_plots(panels, ncol = 2) +
  plot_annotation(title = "Scale-free topology fit (DNA qPCR)")
print(combined_plot)
ggsave("best_r_freescale_DNA_pearson.pdf", combined_plot, width = 14, height = 12)

# ---- Threshold for network construction --------------------------------------
# Manually set after inspecting the scale-free fit curve above.

R_cutoff <- 0.82

# ---- Build networks at R_cutoff ----------------------------------------------
network_results <- list()
for (group_label in names(network_list)) {
  cat(sprintf("\n[DNA] network: %s (R=%.2f)\n", group_label, R_cutoff))
  network_result <- tryCatch(
    build_and_plot_network(
      similarity_matrix = network_list[[group_label]]$correlation,
      p_adj_matrix      = network_list[[group_label]]$p_adjusted,
      asv_taxonomy_data = asv_annotation,
      functional_data   = filtered_functional_data[[group_label]],
      tax_level         = "Genus",
      R_cutoff          = R_cutoff,
      title             = group_label,
      show_top_modules  = 5,
      show_node_labels  = FALSE,
      n_random_networks = 1000,
      function_colors   = function_colors),
    error = function(e) { cat("  ERROR:", e$message, "\n"); NULL })
  if (is.null(network_result)) next
  network_results[[group_label]] <- network_result
  print(network_result$network_properties)
}

# ---- Topology comparison table -----------------------------------------------
topology_table <- data.frame()
for (group_label in names(network_results)) {
  network_result <- network_results[[group_label]]
  properties <- network_result$network_properties
  small_world_properties <- network_result$small_world_props

  sigma_value <- as.numeric(
    small_world_properties[small_world_properties[["属性"]] == "σ", "值"])

  topology_table <- rbind(topology_table, data.frame(
    Group           = group_label,
    R_Threshold     = R_cutoff,
    Samples         = nrow(filtered_matrices[[group_label]]),
    ASVs            = ncol(filtered_matrices[[group_label]]),
    Nodes           = properties$num_nodes,
    Edges           = properties$num_edges,
    Density         = round(properties$density, 4),
    Avg_Degree      = round(properties$avg_degree, 2),
    Avg_Path_Length = round(properties$avg_path_length, 3),
    Diameter        = properties$diameter,
    Transitivity    = round(properties$transitivity, 4),
    Modularity      = round(properties$modularity, 4),
    Sigma           = round(sigma_value, 4)))
}
write.csv(topology_table, "Network_topology_DNA_pearson.csv", row.names = FALSE)
print(topology_table)

# ---- Function-colored / module-colored plots ---------------------------------
function_colored_plots <- list()
module_colored_plots   <- list()
for (group_label in names(network_results)) {
  if (!is.null(network_results[[group_label]]$plot_function)) {
    function_colored_plots[[group_label]] <-
      network_results[[group_label]]$plot_function +
      labs(title = group_label, subtitle = "DNA")
  }
  if (!is.null(network_results[[group_label]]$plot_module)) {
    module_colored_plots[[group_label]] <-
      network_results[[group_label]]$plot_module +
      labs(title = group_label, subtitle = "DNA")
  }
}
if (length(function_colored_plots)) {
  combined_function_plot <- wrap_plots(function_colored_plots, ncol = 2) +
    plot_annotation(title = "Network by function (DNA)")
  print(combined_function_plot)
  ggsave("network_function_DNA.pdf", combined_function_plot, width = 14, height = 12)
}
if (length(module_colored_plots)) {
  combined_module_plot <- wrap_plots(module_colored_plots, ncol = 2) +
    plot_annotation(title = "Network by module (DNA)")
  print(combined_module_plot)
  ggsave("network_module_DNA.pdf", combined_module_plot, width = 14, height = 12)
}

# ==============================================================================
# Downstream: sub-network topology and Zi-Pi
# ==============================================================================

otu_filtered <- as.data.frame(otu[, rownames(sample_info), drop = FALSE])

# taxonomy for microtable: ASV as rownames, drop Id/ASV columns
taxonomy_fixed <- asv_annotation
taxonomy_fixed$Id  <- NULL
taxonomy_fixed$ASV <- NULL
rownames(taxonomy_fixed) <- asv_annotation$ASV

phylo_tree <- tryCatch(
  read.tree(rooted_tree_file),
  error = function(e) {
    message("Rooted tree failed, trying unrooted ...")
    read.tree(unrooted_tree_file)
  })

amp <- microtable$new(
  sample_table = sample_info,
  otu_table    = otu_filtered,
  tax_table    = taxonomy_fixed,
  phylo_tree   = phylo_tree)
amp$tidy_dataset()

# ---- Per-group graphs --------------------------------------------------------
group_targets <- c("Effluent_A", "Sludge_A", "Effluent_B", "Sludge_B")
network_conditions <- list(
  Effluent_A = list(Group2 = "A", compartment = "E"),
  Sludge_A   = list(Group2 = "A", compartment = "S"),
  Effluent_B = list(Group2 = "B", compartment = "E"),
  Sludge_B   = list(Group2 = "B", compartment = "S"))

group_graphs <- list()
for (group_label in group_targets) {
  if (!is.null(network_results[[group_label]]$graph)) {
    group_graphs[[group_label]] <- network_results[[group_label]]$graph
    cat(sprintf("  %s: %d nodes, %d edges\n",
                group_label,
                vcount(group_graphs[[group_label]]),
                ecount(group_graphs[[group_label]])))
  } else {
    cat(sprintf("  WARNING: no graph for %s\n", group_label))
  }
}

# ---- Per-sample induced sub-graph topology -----------------------------------
subnetwork_properties <- data.frame()
node_count_list       <- list()

for (network_name in names(group_graphs)) {
  condition  <- network_conditions[[network_name]]
  full_graph <- group_graphs[[network_name]]
  all_nodes  <- V(full_graph)$name
  these_samples <- rownames(sample_info[
    sample_info$Group2 == condition$Group2 &
      sample_info$compartment == condition$compartment, , drop = FALSE])
  cat(sprintf("\n[%s] %d samples\n", network_name, length(these_samples)))

  sample_node_counts <- integer(0)
  for (this_sample in these_samples) {
    asvs_in_sample <- rownames(otu_filtered)[otu_filtered[, this_sample] > 0]
    sub_nodes <- intersect(all_nodes, asvs_in_sample)
    sample_node_counts <- c(sample_node_counts, length(sub_nodes))

    if (length(sub_nodes) < 3) next
    subgraph <- induced_subgraph(full_graph, sub_nodes)
    average_path_length <- tryCatch(
      mean_distance(subgraph, directed = FALSE),
      error = function(e) NA)
    modularity_value <- tryCatch({
      communities <- cluster_louvain(subgraph)
      modularity(communities)
    }, error = function(e) NA)

    subnetwork_properties <- rbind(subnetwork_properties, data.frame(
      Network      = network_name,
      Group        = condition$Group2,
      Compartment  = condition$compartment,
      Sample       = this_sample,
      Nodes        = vcount(subgraph),
      Edges        = ecount(subgraph),
      Density      = edge_density(subgraph),
      Transitivity = transitivity(subgraph, type = "global"),
      MeanDegree   = mean(degree(subgraph)),
      APL          = average_path_length,
      Modularity   = modularity_value))
  }
  if (length(sample_node_counts)) {
    cat(sprintf("  node count: mean=%.1f median=%.1f min=%d max=%d | >=3: %d/%d\n",
                mean(sample_node_counts), median(sample_node_counts),
                min(sample_node_counts), max(sample_node_counts),
                sum(sample_node_counts >= 3), length(sample_node_counts)))
  }
  node_count_list[[network_name]] <- data.frame(
    Sample = these_samples,
    Nodes = sample_node_counts,
    Network = network_name)
}

subnetwork_node_counts <- do.call(rbind, node_count_list)
rownames(subnetwork_node_counts) <- NULL
write.csv(subnetwork_properties, "Subnetwork_topology_DNA.csv", row.names = FALSE)
write.csv(subnetwork_node_counts, "Subnetwork_node_counts_DNA.csv", row.names = FALSE)

# ---- Zi-Pi per group ---------------------------------------------------------
zipi_results <- list()
for (group_label in group_targets) {
  condition <- network_conditions[[group_label]]
  these_samples <- sample_info$sample_name[
    sample_info$Group2 == condition$Group2 &
      sample_info$compartment == condition$compartment]
  these_samples <- these_samples[these_samples %in% colnames(otu_filtered)]
  if (!length(these_samples)) {
    cat(sprintf("[Zi-Pi] %s: no samples, skip\n", group_label))
    next
  }
  graph <- network_results[[group_label]]$graph
  if (is.null(graph)) {
    cat(sprintf("[Zi-Pi] %s: no graph, skip\n", group_label))
    next
  }
  graph <- as.undirected(graph)
  if (is.numeric(V(graph)$name)) V(graph)$name <- as.character(V(graph)$name)

  dataset <- microtable$new(otu_table = otu_filtered[, these_samples, drop = FALSE])
  trans_network_result <- trans_network$new(dataset = dataset)
  trans_network_result$res_network <- graph
  trans_network_result$cal_network_attr()
  trans_network_result$cal_module()
  trans_network_result$get_node_table(node_roles = TRUE)

  node_table <- trans_network_result$res_node_table
  node_table$Group <- group_label
  node_table <- node_table %>% rename(zi = z, pi = p, node_role = taxa_roles)

  write.table(node_table,
              file = sprintf("DNA_%s_zi_pi.txt", group_label),
              sep = "\t", row.names = FALSE, quote = FALSE)
  zipi_results[[group_label]] <- node_table
}

if (length(zipi_results)) {
  all_zipi <- do.call(rbind, zipi_results)
  role_summary <- all_zipi %>%
    group_by(Group, node_role) %>%
    summarise(Count = n(), .groups = "drop") %>%
    pivot_wider(names_from = Group, values_from = Count, values_fill = 0)
  print(role_summary)
  write.csv(role_summary, "DNA_zipi_role_summary.csv", row.names = FALSE)

  role_colors <- c(Peripherals    = "grey50",
                   Connectors     = "#547297",
                   `Module hubs`  = "#F4A582",
                   `Network hubs` = "#D54846")

  zipi_plots <- list()
  for (group_label in names(zipi_results)) {
    zipi_data <- zipi_results[[group_label]]
    zipi_plots[[group_label]] <-
      ggplot(zipi_data, aes(pi, zi, color = node_role)) +
      geom_point(size = 2, alpha = 0.7) +
      geom_vline(xintercept = 0.62, linetype = "dashed", color = "gray50") +
      geom_hline(yintercept = 2.5,  linetype = "dashed", color = "gray50") +
      scale_color_manual(values = role_colors) +
      labs(title = group_label, x = "Pi", y = "Zi") +
      theme_bw() +
      theme(legend.position = "bottom",
            plot.title = element_text(hjust = 0.5)) +
      annotate("text", x = 3,   y = 4,   label = "Network hubs", size = 3) +
      annotate("text", x = 3,   y = 1.5, label = "Connectors",   size = 3) +
      annotate("text", x = 0.3, y = 4,   label = "Module hubs",  size = 3) +
      annotate("text", x = 0.3, y = 1.5, label = "Peripherals",  size = 3)
  }
  if (length(zipi_plots) == 4) {
    combined_zipi <- plot_grid(zipi_plots[[1]], zipi_plots[[2]],
                               zipi_plots[[3]], zipi_plots[[4]],
                               ncol = 2, labels = "AUTO")
    print(combined_zipi)
    ggsave("DNA_zipi_panels.pdf", combined_zipi, width = 10, height = 10)
  }
} else {
  cat("No Zi-Pi results.\n")
}
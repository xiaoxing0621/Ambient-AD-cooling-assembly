# ------------------------------------------------------------------------------
# 01_Kmeans_grouping.R
# Purpose : K-means grouping of water-quality (WQ) samples.
# ------------------------------------------------------------------------------

library(tidyverse)
library(factoextra)
library(cluster)

# ---- parameters ---------------------------------------------------
input_file  <- "K_means_WQ.txt"
output_dir  <- "kmeans_out"
seed        <- 123L

# ---- 1. reading data --------------------------------------------------------------
if (!file.exists(input_file)) stop("Input file not found: ", input_file)
if (!dir.exists(output_dir))   dir.create(output_dir, recursive = TRUE)

data <- read.delim(input_file, header = TRUE, row.names = 1,
                   check.names = FALSE, stringsAsFactors = FALSE)
cat("Input:", input_file, "\n")
cat("Raw dimensions:", nrow(data), "rows x", ncol(data), "columns\n")

# ---- 2. Water quality variables ---------------------------------------------------------------
wq_vars <- c("I-pH", "I-SCOD/mgO/L", "I-TCOD/mgO/L", "I-NH4+mgN/L",
             "I-TNmgN/L", "I-TPmgP/L", "E-pH", "E-SCOD/mgO/L",
             "E-TCOD/mgO/L", "E-NH4+mgN/L", "E-TNmgN/L", "E-TPmgP/L")

missing_vars <- setdiff(wq_vars, names(data))
if (length(missing_vars) > 0) stop("Missing WQ columns: ", paste(missing_vars, collapse = ", "))

for (v in wq_vars) data[[v]] <- suppressWarnings(as.numeric(data[[v]]))

# ---- 3. samples --------------------------------------------------------------
keep        <- complete.cases(data[, wq_vars, drop = FALSE])
removed_ids <- rownames(data)[!keep]
data_clean  <- data[keep, , drop = FALSE]

cat("Rows removed (NA in WQ variables):", length(removed_ids),
    "|", paste(removed_ids, collapse = ", "), "\n")
cat("Samples used for clustering:", nrow(data_clean), "\n")
if (nrow(data_clean) < 5L) stop("Too few complete samples for clustering.")

data_scaled <- as.data.frame(scale(data_clean[, wq_vars, drop = FALSE]))
dist_mat    <- dist(data_scaled)

# ---- 4. Elbow: WSS for k = 1..15 (top-level for-loop) -------------------------
k_max <- min(15L, nrow(data_scaled) - 1L)
wss   <- numeric(k_max)

for (k in 1:k_max) {
  set.seed(seed + k)
  km_k    <- kmeans(data_scaled, centers = k, nstart = 25L, iter.max = 100L)
  wss[k]  <- sum(km_k$withinss)
}

write.csv(data.frame(k = 1:k_max, WSS = wss),
          file.path(output_dir, "elbow_wss.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")


x  <- 1:k_max
x  <- (x - min(x)) / (max(x) - min(x))
y  <- (wss - min(wss)) / (max(wss) - min(wss))
vx <- x[k_max] - x[1]
vy <- y[k_max] - y[1]
dist_line <- abs(vx * (y - y[1]) - vy * (x - x[1])) / sqrt(vx^2 + vy^2)
dist_line[c(1, k_max)] <- -Inf
elbow_k <- as.integer(which.max(dist_line))
if (elbow_k < 2L) elbow_k <- 2L
cat("Automatic elbow k:", elbow_k, "\n")

# ---- 5. Average silhouette width (top-level for-loop) ----------------------------------------------
k_sil_max <- min(10L, nrow(data_scaled) - 1L)
sil_avg   <- rep(NA_real_, k_sil_max)

for (k in 2:k_sil_max) {
  set.seed(seed + 100L + k)
  km_tmp     <- kmeans(data_scaled, centers = k, nstart = 25L, iter.max = 100L)
  sil_avg[k] <- mean(silhouette(km_tmp$cluster, dist_mat)[, 3L])
}

sil_tab <- data.frame(k = 2:k_sil_max, AvgSilhouette = sil_avg[2:k_sil_max])
write.csv(sil_tab, file.path(output_dir, "silhouette_by_k.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

sil_best_k <- sil_tab$k[which.max(sil_tab$AvgSilhouette)]
cat("Best k by average silhouette:", sil_best_k, "\n")

# ---- 6. Diagnostic plots  ------------------------------------------

p_elbow <- ggplot(data.frame(k = 1:k_max, WSS = wss), aes(x = k, y = WSS)) +
  geom_line(linewidth = 0.8) + geom_point(size = 2.5) +
  geom_vline(xintercept = elbow_k, linetype = "dashed",
             colour = "firebrick", linewidth = 0.8) +
  scale_x_continuous(breaks = 1:k_max) +
  labs(title = "Elbow method: within-group sum of squares",
       subtitle = paste("Automatic elbow k =", elbow_k),
       x = "k", y = "WSS") +
  theme_bw(base_size = 12)
ggsave(file.path(output_dir, "plot_elbow.png"), p_elbow,
       width = 8, height = 6, dpi = 300)

p_sil <- ggplot(sil_tab, aes(x = k, y = AvgSilhouette)) +
  geom_line(linewidth = 0.8) + geom_point(size = 2.5) +
  geom_vline(xintercept = sil_best_k, linetype = "dashed",
             colour = "firebrick", linewidth = 0.8) +
  scale_x_continuous(breaks = sil_tab$k) +
  labs(title = "Average silhouette width by number of clusters",
       subtitle = paste("Best k by silhouette =", sil_best_k),
       x = "k", y = "Average silhouette width") +
  theme_bw(base_size = 12)
ggsave(file.path(output_dir, "plot_silhouette.png"), p_sil,
       width = 8, height = 6, dpi = 300)

# ---- 7. export -------------------------------------------------------
k <- 2L
set.seed(seed)
km  <- kmeans(data_scaled, centers = k, nstart = 25L, iter.max = 100L)
sil <- silhouette(km$cluster, dist_mat)

assign_df <- data.frame(
  Code = rownames(data_clean),
  data_clean[, c("Location", "Date", wq_vars), drop = FALSE],
  Cluster = km$cluster,
  SilhouetteWidth = sil[, 3L],
  check.names = FALSE
)
write.csv(assign_df, file.path(output_dir, paste0("assignment_k", k, ".csv")),
          row.names = FALSE, fileEncoding = "UTF-8")

sizes <- data.frame(Cluster = as.integer(names(table(km$cluster))),
                    N       = as.integer(table(km$cluster)))
sizes$Pct <- round(100 * sizes$N / sum(sizes$N), 2)

sil_by_cluster <- aggregate(sil[, 3L], by = list(Cluster = km$cluster), FUN = mean)
names(sil_by_cluster)[2L] <- "MeanSilhouetteWidth"

centroids <- aggregate(data_clean[, wq_vars, drop = FALSE],
                       by = list(Cluster = km$cluster), FUN = mean)

summary_df <- merge(sizes, sil_by_cluster, by = "Cluster", all = TRUE)
summary_df <- merge(summary_df, centroids, by = "Cluster", all = TRUE)
write.csv(summary_df, file.path(output_dir, paste0("cluster_summary_k", k, ".csv")),
          row.names = FALSE, fileEncoding = "UTF-8")

ctab <- table(Location = data_clean$Location, Cluster = km$cluster)
write.csv(as.data.frame.matrix(ctab),
          file.path(output_dir, paste0("location_by_cluster_k", k, ".csv")),
          fileEncoding = "UTF-8")

p_cl <- fviz_cluster(km, data = data_scaled,
                     geom = c("point", "text"), repel = TRUE, labelsize = 6,
                     habillage = factor(km$cluster), palette = "jco",
                     ellipse.type = "convex", ggtheme = theme_bw(base_size = 12)) +
  labs(title = paste("K-means clustering (k =", k, ")"),
       subtitle = paste("n =", nrow(data_clean),
                        "; mean silhouette =", round(mean(sil[, 3L]), 4)))
ggsave(file.path(output_dir, paste0("plot_clusters_k", k, ".png")),
       p_cl, width = 11, height = 8, dpi = 300, limitsize = FALSE)

cat("Saved k =", k, "| cluster sizes:", paste(sizes$N, collapse = "/"),
    "| mean silhouette:", round(mean(sil[, 3L]), 4), "\n")



k <- elbow_k
set.seed(seed)
km  <- kmeans(data_scaled, centers = k, nstart = 25L, iter.max = 100L)
sil <- silhouette(km$cluster, dist_mat)

assign_df <- data.frame(
  Code = rownames(data_clean),
  data_clean[, c("Location", "Date", wq_vars), drop = FALSE],
  Cluster = km$cluster,
  SilhouetteWidth = sil[, 3L],
  check.names = FALSE
)
write.csv(assign_df, file.path(output_dir, paste0("assignment_k", k, ".csv")),
          row.names = FALSE, fileEncoding = "UTF-8")

sizes <- data.frame(Cluster = as.integer(names(table(km$cluster))),
                    N       = as.integer(table(km$cluster)))
sizes$Pct <- round(100 * sizes$N / sum(sizes$N), 2)

sil_by_cluster <- aggregate(sil[, 3L], by = list(Cluster = km$cluster), FUN = mean)
names(sil_by_cluster)[2L] <- "MeanSilhouetteWidth"

centroids <- aggregate(data_clean[, wq_vars, drop = FALSE],
                       by = list(Cluster = km$cluster), FUN = mean)

summary_df <- merge(sizes, sil_by_cluster, by = "Cluster", all = TRUE)
summary_df <- merge(summary_df, centroids, by = "Cluster", all = TRUE)
write.csv(summary_df, file.path(output_dir, paste0("cluster_summary_k", k, ".csv")),
          row.names = FALSE, fileEncoding = "UTF-8")

ctab <- table(Location = data_clean$Location, Cluster = km$cluster)
write.csv(as.data.frame.matrix(ctab),
          file.path(output_dir, paste0("location_by_cluster_k", k, ".csv")),
          fileEncoding = "UTF-8")

p_cl <- fviz_cluster(km, data = data_scaled,
                     geom = c("point", "text"), repel = TRUE, labelsize = 6,
                     habillage = factor(km$cluster), palette = "jco",
                     ellipse.type = "convex", ggtheme = theme_bw(base_size = 12)) +
  labs(title = paste("K-means clustering (k =", k, ")"),
       subtitle = paste("n =", nrow(data_clean),
                        "; mean silhouette =", round(mean(sil[, 3L]), 4)))
ggsave(file.path(output_dir, paste0("plot_clusters_k", k, ".png")),
       p_cl, width = 11, height = 8, dpi = 300, limitsize = FALSE)

cat("Saved k =", k, "| cluster sizes:", paste(sizes$N, collapse = "/"),
    "| mean silhouette:", round(mean(sil[, 3L]), 4), "\n")

# ---- 9. log --------------------------------------------------------------
log_lines <- c(
  paste("Input file:", input_file),
  paste("Output directory:", output_dir),
  paste("Seed:", seed),
  paste("Raw rows:", nrow(data)),
  paste("Complete rows:", nrow(data_clean)),
  paste("Removed (NA):", paste(removed_ids, collapse = ", ")),
  paste("Variables:", paste(wq_vars, collapse = "; ")),
  paste("Automatic elbow k:", elbow_k),
  paste("Best k by silhouette:", sil_best_k),
  paste("Saved solutions k:", paste(unique(c(2L, elbow_k)), collapse = ", "))
)
writeLines(log_lines, file.path(output_dir, "run_log.txt"))
cat("Done. Results in:", output_dir, "\n")
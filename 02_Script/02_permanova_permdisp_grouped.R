# PERMANOVA + PERMDISP for alternative A/B digester groupings (DNA only).
#
# A1: A/B group on aggregated digester profiles, exact permutation.
# A2: Month within digester (blocks = digester), R2 vs total SS.
# A3: PERMDISP for the corresponding variables.
# A4: City on aggregated digester profiles.
#
# Edit the settings block, then run in RStudio (source, or Ctrl+Enter line by line).

library(vegan)

asv_file  <- "ASV_table.tsv"
meta_file <- "metadata_permdisp.csv"
out_dir   <- "results/microbiota_permanova_grouped"

#Define the group following three scheme
#original 
A_list <- c("JZ", "NX", "SC11", "TH1")
B_list <- c("TH7", "SC7")

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
sink(file.path(out_dir, "analysis_runlog.txt"), split = TRUE)
cat("PERMANOVA + PERMDISP, grouped\n")
cat("run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("A:", paste(A_list, collapse = ","), "\n")
cat("B:", paste(B_list, collapse = ","), "\n\n")

otu <- read.delim(asv_file, skip = 1, check.names = FALSE, row.names = 1)
meta <- read.csv(meta_file, stringsAsFactors = FALSE)
meta$digester <- sub("_.*$", "", meta$Sample)
meta$Compartment <- c(sludge = "Sludge", effluent = "Effluent",
                      influent = "Influent")[meta$Site]

meta <- meta[meta$digester %in% c(A_list, B_list), ]
meta$Group <- factor(ifelse(meta$digester %in% A_list, "A", "B"))

dna_cols <- grep("^D_", colnames(otu), value = TRUE)
sel <- match(meta$Sample, sub("^D_", "", dna_cols))
if (anyNA(sel)) stop("some metadata samples have no DNA column")
otu_dna <- otu[, dna_cols[sel], drop = FALSE]

# mean relative abundance per digester, within one compartment
digester_profile <- function(comp) {
  sel <- meta$Compartment == comp
  rel <- decostand(otu_dna[, sel, drop = FALSE], "total", MARGIN = 2)
  md <- meta[sel, ]
  digs <- unique(md$digester)
  prof <- sapply(digs, function(d) rowMeans(rel[, md$digester == d, drop = FALSE]))
  colnames(prof) <- digs
  list(profile = prof,
       meta = data.frame(digester = digs,
                         Group = md$Group[match(digs, md$digester)],
                         City  = md$City[match(digs, md$digester)],
                         row.names = digs))
}

stars <- function(p) {
  ifelse(is.na(p), "",
         ifelse(p < 0.001, "***",
         ifelse(p < 0.01, "**",
         ifelse(p < 0.05, "*",
         ifelse(p < 0.1, ".", "")))))
}

res  <- NULL
full <- NULL

# --- A1. Group on digester profiles ---
for (comp in c("Effluent", "Sludge", "Influent")) {
  ag <- digester_profile(comp)
  d  <- vegdist(t(ag$profile), "bray")
  md <- ag$meta
  nA <- sum(md$Group == "A"); nB <- sum(md$Group == "B")
  set.seed(123)
  out <- adonis2(d ~ Group, data = md, permutations = 999, by = "terms")
  p <- out$`Pr(>F)`[1]
  res <- rbind(res, data.frame(
    Compartment = comp, Analysis = "A1_Group_profile", Term = "Group",
    Df = out$Df[1], R2 = round(out$R2[1], 4), F = round(out$F[1], 3),
    p = round(p, 4), stars = stars(p),
    Note = sprintf("exact; %dv%d; C=%d", nA, nB, choose(nA + nB, nA))))
  for (rn in rownames(out)) {
    full <- rbind(full, data.frame(
      Compartment = comp, Analysis = "A1_Group_profile", Term = rn,
      Df = out[rn, "Df"], SumOfSqs = out[rn, "SumOfSqs"],
      R2 = out[rn, "R2"], F = out[rn, "F"], p = out[rn, "Pr(>F)"]))
  }

  bd <- betadisper(d, md$Group)
  pt <- permutest(bd, permutations = 999)
  p <- pt$tab["Pr(>F)"][1, 1]
  res <- rbind(res, data.frame(
    Compartment = comp, Analysis = "A3_PERMDISP_profile", Term = "Group",
    Df = NA, R2 = NA, F = round(pt$tab$F[1], 3),
    p = round(p, 4), stars = stars(p),
    Note = "PERMDISP on profiles"))
}

# --- A2. Month within digester (blocks = digester), R2 vs total SS ---
for (comp in c("Effluent", "Sludge")) {
  sel <- meta$Compartment == comp
  rel <- decostand(otu_dna[, sel, drop = FALSE], "total", MARGIN = 2)
  md <- meta[sel, ]
  d <- vegdist(t(rel), "bray")
  set.seed(123)
  out <- adonis2(d ~ Month, data = md,
                 permutations = how(blocks = md$digester, nperm = 999),
                 by = "terms")
  p <- out$`Pr(>F)`[1]
  res <- rbind(res, data.frame(
    Compartment = comp, Analysis = "A2_Month_within_digester", Term = "Month",
    Df = out$Df[1], R2 = round(out$R2[1], 4), F = round(out$F[1], 3),
    p = round(p, 4), stars = stars(p),
    Note = sprintf("blocks=digester, R2 vs total, n=%d", nrow(md))))
  for (rn in rownames(out)) {
    full <- rbind(full, data.frame(
      Compartment = comp, Analysis = "A2_Month_within_digester", Term = rn,
      Df = out[rn, "Df"], SumOfSqs = out[rn, "SumOfSqs"],
      R2 = out[rn, "R2"], F = out[rn, "F"], p = out[rn, "Pr(>F)"]))
  }

  bd <- betadisper(d, md$Month)
  pt <- permutest(bd, permutations = 999)
  p <- pt$tab["Pr(>F)"][1, 1]
  res <- rbind(res, data.frame(
    Compartment = comp, Analysis = "A3_PERMDISP_monthly", Term = "Month",
    Df = NA, R2 = NA, F = round(pt$tab$F[1], 3),
    p = round(p, 4), stars = stars(p),
    Note = "PERMDISP on monthly samples"))
}

# --- A4. City on digester profiles ---
for (comp in c("Effluent", "Sludge", "Influent")) {
  ag <- digester_profile(comp)
  d  <- vegdist(t(ag$profile), "bray")
  md <- ag$meta
  set.seed(123)
  out <- adonis2(d ~ City, data = md, permutations = 999, by = "terms")
  p <- out$`Pr(>F)`[1]
  res <- rbind(res, data.frame(
    Compartment = comp, Analysis = "A4_City_profile", Term = "City",
    Df = out$Df[1], R2 = round(out$R2[1], 4), F = round(out$F[1], 3),
    p = round(p, 4), stars = stars(p),
    Note = sprintf("%d cities, df=%d", length(unique(md$City)), out$Df[1])))
  for (rn in rownames(out)) {
    full <- rbind(full, data.frame(
      Compartment = comp, Analysis = "A4_City_profile", Term = rn,
      Df = out[rn, "Df"], SumOfSqs = out[rn, "SumOfSqs"],
      R2 = out[rn, "R2"], F = out[rn, "F"], p = out[rn, "Pr(>F)"]))
  }
}

cross <- aggregate(cbind(Group, City) ~ digester, data = meta,
                   FUN = function(x) paste(unique(x), collapse = "/"))
cross <- cross[order(cross$digester), ]

write.csv(cross, file.path(out_dir, "digester_group_city_cross.csv"), row.names = FALSE)
write.csv(res,   file.path(out_dir, "PERMANOVA_PERMDISP_results.csv"), row.names = FALSE)
write.csv(full,  file.path(out_dir, "PERMANOVA_full_tables.csv"),     row.names = FALSE)

print(res)
sink()
cat("\nDone:", out_dir, "\n")
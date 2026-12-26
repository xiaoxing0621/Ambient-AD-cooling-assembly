# No-grouping PERMANOVA + PERMDISP: all digesters kept, no A/B split.
#
# A1: PERMANOVA of digester identity on sample-level communities.
# A2: Month within digester (blocks = digester), R2 vs total SS.
# A3: PERMDISP for the corresponding variables.
# A4: City on aggregated digester profiles.

library(vegan)

asv_file  <- "ASV_table.tsv"
meta_file <- "metadata_permdisp.csv"
out_dir   <- "microbiota_nogroup"

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
sink(file.path(out_dir, "analysis_runlog.txt"), split = TRUE)
cat("PERMANOVA + PERMDISP, no grouping\n")
cat("run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

otu <- read.delim(asv_file, skip = 1, check.names = FALSE, row.names = 1)
meta <- read.csv(meta_file, stringsAsFactors = FALSE)
meta$digester <- sub("_.*$", "", meta$Sample)
meta$Compartment <- c(sludge = "Sludge", effluent = "Effluent",
                      influent = "Influent")[meta$Site]

dna_cols <- grep("^D_", colnames(otu), value = TRUE)
sel <- match(meta$Sample, sub("^D_", "", dna_cols))
if (anyNA(sel)) stop("some metadata samples have no DNA column")
otu_dna <- otu[, dna_cols[sel], drop = FALSE]

digester_profile <- function(comp) {
  sel <- meta$Compartment == comp
  rel <- decostand(otu_dna[, sel, drop = FALSE], "total", MARGIN = 2)
  md <- meta[sel, ]
  digs <- unique(md$digester)
  prof <- sapply(digs, function(d) rowMeans(rel[, md$digester == d, drop = FALSE]))
  colnames(prof) <- digs
  list(profile = prof,
       meta = data.frame(digester = digs,
                         City = md$City[match(digs, md$digester)],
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

# --- A1. Digester identity on sample-level communities ---
for (comp in c("Effluent", "Sludge", "Influent")) {
  sel <- meta$Compartment == comp
  rel <- decostand(otu_dna[, sel, drop = FALSE], "total", MARGIN = 2)
  md <- meta[sel, ]
  d <- vegdist(t(rel), "bray")
  set.seed(123)
  out <- adonis2(d ~ digester, data = md, permutations = 999, by = "terms")
  p <- out$`Pr(>F)`[1]
  res <- rbind(res, data.frame(
    Compartment = comp, Analysis = "A1_Digester_identity", Term = "Digester",
    Df = out$Df[1], R2 = round(out$R2[1], 4), F = round(out$F[1], 3),
    p = round(p, 4), stars = stars(p),
    Note = sprintf("%d digesters, n=%d", length(unique(md$digester)), nrow(md))))
  for (rn in rownames(out)) {
    full <- rbind(full, data.frame(
      Compartment = comp, Analysis = "A1_Digester_identity", Term = rn,
      Df = out[rn, "Df"], SumOfSqs = out[rn, "SumOfSqs"],
      R2 = out[rn, "R2"], F = out[rn, "F"], p = out[rn, "Pr(>F)"]))
  }

  bd <- betadisper(d, md$digester)
  pt <- permutest(bd, permutations = 999)
  p <- pt$tab["Pr(>F)"][1, 1]
  res <- rbind(res, data.frame(
    Compartment = comp, Analysis = "A3_PERMDISP_digester", Term = "Digester",
    Df = NA, R2 = NA, F = round(pt$tab$F[1], 3),
    p = round(p, 4), stars = stars(p),
    Note = "PERMDISP on digester identity"))
}

# --- A2. Month within digester (blocks = digester) ---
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

cross <- aggregate(City ~ digester, data = meta,
                   FUN = function(x) paste(unique(x), collapse = "/"))
cross <- cross[order(cross$digester), ]

write.csv(cross, file.path(out_dir, "digester_city_cross.csv"),         row.names = FALSE)
write.csv(res,   file.path(out_dir, "PERMANOVA_PERMDISP_results.csv"), row.names = FALSE)
write.csv(full,  file.path(out_dir, "PERMANOVA_full_tables.csv"),      row.names = FALSE)

print(res)
sink()
cat("\nDone:", out_dir, "\n")
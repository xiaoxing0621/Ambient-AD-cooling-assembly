# 02_fit_models.R - By-compartment LMMs (full community, DNA only)
#
# Run from the directory that contains the input CSVs and this script.
# Inputs : pool_full_{effluent,sludge}_dna_lag{0,1,2}.csv  (6 files, current dir)
# Outputs: results/{effluent,sludge}/{coefs,quality,vif,lag_compare}.csv
#          results/multiple_testing/{bh_summary,bh_all_tests.csv,warnings.txt}

library(dplyr)
library(readr)
library(lme4)
library(lmerTest)
library(performance)

dir.create("results/effluent",         recursive = TRUE, showWarnings = FALSE)
dir.create("results/sludge",           recursive = TRUE, showWarnings = FALSE)
dir.create("results/multiple_testing", recursive = TRUE, showWarnings = FALSE)

COMM <- "full"
LIB  <- "dna"
PRED <- c("Teff", "HRT", "OLR", "NLR", "CN")

coef_rows <- list()
qual_rows <- list()
vif_rows  <- list()
warn_msgs <- character()

for (site in c("effluent", "sludge")) {
  for (resp in c("PCoA1", "PCoA2")) {
    for (L in 0:2) {
      tag   <- sprintf("%s_%s_%s_%s_lag%d", COMM, site, LIB, tolower(resp), L)
      fpath <- sprintf("pool_%s_%s_%s_lag%d.csv", COMM, site, LIB, L)
      if (!file.exists(fpath)) { warning("Missing input: ", fpath); next }

      pool <- readr::read_csv(fpath, show_col_types = FALSE)
      lagv <- paste0(PRED, "_lag", L)
      form <- as.formula(sprintf("%s ~ %s + (1|digester)",
                                 resp, paste(lagv, collapse = " + ")))

      # fit; warnings (e.g. singular fit) are recorded, not fatal
      m <- withCallingHandlers(
        lmerTest::lmer(form, data = pool, REML = TRUE,
                       control = lme4::lmerControl(
                         optimizer = "bobyqa",
                         optCtrl = list(maxfun = 2e5))),
        warning = function(w) {
          warn_msgs <<- c(warn_msgs, sprintf("[%s] %s", tag, conditionMessage(w)))
          invokeRestart("muffleWarning")
        })

      conv <- length(m@optinfo$conv$lme4$messages) == 0
      sm   <- summary(m)$coefficients

      fe <- data.frame(
        model = tag, community = COMM, compartment = site,
        response = resp, library = LIB, lag = L,
        term        = rownames(sm),
        estimate    = as.numeric(sm[, 1]),
        std_error   = as.numeric(sm[, 2]),
        df          = as.numeric(sm[, 3]),
        t_value     = as.numeric(sm[, 4]),
        p_value     = as.numeric(sm[, 5]),
        stringsAsFactors = FALSE)

      # standardized beta: z-score response and predictors, refit
      pool_z <- pool
      pool_z[[resp]] <- as.numeric(scale(pool_z[[resp]]))
      pool_z[lagv]   <- lapply(pool_z[lagv], function(x) as.numeric(scale(x)))
      m_z <- lmerTest::lmer(form, data = pool_z, REML = TRUE,
                            control = lme4::lmerControl(
                              optimizer = "bobyqa",
                              optCtrl = list(maxfun = 2e5)))
      sb <- lme4::fixef(m_z)
      fe$std_beta <- ifelse(fe$term %in% names(sb), sb[fe$term], NA_real_)

      # VIF
      vif_df <- tryCatch(
        as.data.frame(performance::check_collinearity(m)),
        error = function(e) NULL)
      if (!is.null(vif_df) && nrow(vif_df) > 0) {
        vcol <- grep("^VIF", colnames(vif_df), value = TRUE)[1]
        vtm  <- grep("^(Term|term|Parameter|parameter)$",
                     colnames(vif_df), value = TRUE)[1]
        if (!is.na(vcol) && !is.na(vtm)) {
          vif_rows[[length(vif_rows) + 1]] <- data.frame(
            model = tag, community = COMM, compartment = site,
            response = resp, library = LIB, lag = L,
            term = as.character(vif_df[[vtm]]),
            VIF  = as.numeric(vif_df[[vcol]]),
            stringsAsFactors = FALSE)
        }
      }

      # R2 / ICC
      r2v     <- suppressMessages(performance::r2(m))
      icc_all <- as.numeric(suppressMessages(performance::icc(m)))
      qual_rows[[length(qual_rows) + 1]] <- data.frame(
        model = tag, community = COMM, compartment = site,
        response = resp, library = LIB, lag = L,
        n = nrow(pool), converged = conv,
        marginal_R2    = as.numeric(r2v["R2_marginal"])[1],
        conditional_R2 = as.numeric(r2v["R2_conditional"])[1],
        ICC            = icc_all[1],
        ICC_adjusted   = if (length(icc_all) >= 2) icc_all[2] else NA_real_,
        AIC = as.numeric(stats::AIC(m)),
        stringsAsFactors = FALSE)

      coef_rows[[length(coef_rows) + 1]] <- fe
      cat(sprintf("%-22s n=%2d conv=%s R2m=%.3f\n",
                  tag, nrow(pool), conv,
                  as.numeric(r2v["R2_marginal"])[1]))
    }
  }
}

coefs <- dplyr::bind_rows(coef_rows)
qual  <- dplyr::bind_rows(qual_rows)
vifs  <- dplyr::bind_rows(vif_rows)

# BH: within-model and (community x compartment) global
coefs <- coefs %>%
  group_by(model) %>%
  mutate(p_BH_within = ifelse(term == "(Intercept)", NA_real_,
                              p.adjust(p_value, method = "BH"))) %>%
  ungroup() %>%
  group_by(community, compartment) %>%
  mutate(p_BH_global = ifelse(
    term == "(Intercept)", NA_real_,
    p.adjust(ifelse(is.na(p_value), 1, p_value), method = "BH"))) %>%
  ungroup() %>%
  mutate(
    sig_raw = case_when(term == "(Intercept)" ~ "",
                        p_value   < 0.001 ~ "***",
                        p_value   < 0.01  ~ "**",
                        p_value   < 0.05  ~ "*",
                        TRUE ~ ""),
    sig_BH  = case_when(is.na(p_BH_global) ~ "",
                        p_BH_global < 0.001 ~ "***",
                        p_BH_global < 0.01  ~ "**",
                        p_BH_global < 0.05  ~ "*",
                        TRUE ~ ""))

# per-compartment CSV
for (site in c("effluent", "sludge")) {
  readr::write_csv(coefs %>% filter(compartment == site),
                   file.path("results", site, "coefs.csv"), na = "NA")
  readr::write_csv(qual %>% filter(compartment == site),
                   file.path("results", site, "quality.csv"), na = "NA")
  readr::write_csv(vifs %>% filter(compartment == site),
                   file.path("results", site, "vif.csv"), na = "NA")

  cmp <- qual %>%
    filter(compartment == site) %>%
    group_by(community, response, library) %>%
    mutate(rank_R2m  = rank(-marginal_R2),
           best_by_R2m = marginal_R2 == max(marginal_R2)) %>%
    ungroup()
  readr::write_csv(cmp, file.path("results", site, "lag_compare.csv"), na = "NA")
}

# multiple-testing summary
mt <- coefs %>%
  filter(term != "(Intercept)") %>%
  group_by(compartment) %>%
  summarise(
    n_tests             = n(),
    n_sig_raw_p05       = sum(p_value < 0.05, na.rm = TRUE),
    n_sig_BH_within_p05 = sum(p_BH_within < 0.05, na.rm = TRUE),
    n_sig_BH_global_p05 = sum(p_BH_global < 0.05, na.rm = TRUE),
    min_p               = min(p_value, na.rm = TRUE),
    min_p_BH_global     = min(p_BH_global, na.rm = TRUE))

readr::write_csv(mt, "results/multiple_testing/bh_summary.csv", na = "NA")
readr::write_csv(
  coefs %>% filter(term != "(Intercept)") %>%
    select(model, community, compartment, response, library, lag, term,
           p_value, p_BH_within, p_BH_global),
  "results/multiple_testing/bh_all_tests.csv", na = "NA")
writeLines(warn_msgs, "results/multiple_testing/warnings.txt")

cat("\nWarnings captured:", length(warn_msgs), "\n")
cat("Models:", nrow(qual), "\n")
print(as.data.frame(mt))
cat("Model fitting complete.\n")
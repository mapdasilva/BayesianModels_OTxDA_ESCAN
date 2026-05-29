#!/usr/bin/env Rscript
# ==============================================================================
# 03_bayesian_MBA_ISC_ROIwise_OTxDA.R
# 
# Bayesian Multilevel Analysis of Pairwise Inter-Subject Correlation (ISC)
# under Pharmacological Modulation of Oxytocin and Dopamine Systems
#
# DESIGN
# ------
# 2×2 double-blind placebo-controlled (OT nasal spray × DA pill)
# N = 148 healthy adults
# 4 drug groups: OT+DA, OT+placebo, placebo+DA, placebo+placebo
# 12 videos: 4 erotic / 4 horror / 4 neutral
#
# MODEL STRUCTURE
# ---------------
# Y ~ drug_group + (drug_group | ROI) + (1 | mm(Subj1, Subj2)) + 
#     (1 | Subj1:Subj2) + (1 | Video)
#
# KEY DECISIONS
# -------------
# 1. WITHIN-GROUP PAIRS ONLY
#    ISC computed only between subjects in the same drug condition.
#    Cross-group pairs excluded (reflect different neural states).
#
# 2. DRUG GROUP AS 4-LEVEL FACTOR
#    Every subject received spray AND pill → single combined factor.
#    Levels: OT_DA, OT_PbDA, PbOT_DA, PbOT_PbDA.
#
# 3. SUM CODING (symmetric contrasts via hypr package)
#    - Intercept     = grand mean ISC across all 4 groups
#    - OT effect     = (OT+DA + OT+placebo)/2 - (placebo+DA + placebo+placebo)/2
#    - DA effect     = (OT+DA + placebo+DA)/2 - (OT+placebo + placebo+placebo)/2
#    - OT×DA interact= does OT effect differ when DA is active vs placebo?
#    No reference group — all contrasts are balanced comparisons.
#
# 4. SINGLE VIDEO CATEGORY ANALYSIS
#    Model fit separately per video category (horror / erotic / neutral).
#    VideoCategory becomes constant within each analysis and dropped from formula.
#
# 5. ROI-SPECIFIC EFFECTS VIA RANDOM SLOPES
#    (drug_group | gr(ROI, dist = "student")) allows each ROI to have 
#    its own OT, DA, and OT×DA posterior estimates.
#
# 6. MULTIMEMBERSHIP STRUCTURE (MBA)
#    (1 | mm(Subj1, Subj2)) accounts for shared-subject non-independence.
#    Subject A appears in multiple pairs → those pairs are correlated.
#
# 7. UNIQUE PAIR EFFECTS
#    (1 | Subj1:Subj2) captures pair-specific variance beyond multimembership.
#
# 8. VIDEO-LEVEL VARIANCE
#    (1 | Video) retained even within category — individual videos differ 
#    in how much ISC they elicit.
#
# 9. NUMERICAL STABILITY
#    decomp = "QR" for stable estimation with correlated predictors.
#
# 10. ROBUST LIKELIHOOD
#     Student-t family handles ISC outliers (extreme correlations).
#
# 11. PRIORS
#     Weakly informative priors validated via prior predictive check.
#     See 00_prior_predictive_check.R for validation.
#
# REQUIRED DATA COLUMNS
# ---------------------
# ROI, Y (Fisher z-transformed ISC), Subj1, Subj2,
# Subj1_OT, Subj1_DA, Subj2_OT, Subj2_DA, Video
#
# ==============================================================================

library(brms)
library(cmdstanr)
library(tidyverse)
library(hypr)
options(contrasts = c("contr.sum", "contr.poly"))
options(mc.cores = parallel::detectCores())

# ==============================================================================
# CONFIGURATION
# ==============================================================================
DERIV   <- "F:/MiguelWorkbench/bids/derivatives"
MBA_DIR <- "F:/MiguelWorkbench/bids/derivatives/isc_pairwise/Yeo7"
OUT_DIR <- "F:/MiguelWorkbench/bids/derivatives/R_ESCAN_results"

ATLASES <- c("Yeo7")

# ── video category filter ─────────────────────────────────────────────────────
# "neutral" | "horror" | "erotic"  → single-category model (VideoCategory dropped)
# NULL                             → all categories, restores full interaction model
VIDEO_CATEGORY_FILTER <- "neutral"

# ── MCMC settings ─────────────────────────────────────────────────────────────
CHAINS        <- 4
ITER          <- 2000
WARMUP        <- 1000
CORES         <- 9
THREADS       <- 16
ADAPT_DELTA   <- 0.95  # increase to 0.995 if divergence
MAX_TREEDEPTH <- 12

# ==============================================================================
# VIDEO CATEGORY LOOKUP
# ==============================================================================
VIDEO_CATEGORY_MAP <- c(
  "1001" = "horror", "1002" = "horror",
  "1006" = "horror", "1007" = "horror",
  "2000" = "erotic", "2002" = "erotic",
  "2003" = "erotic", "2009" = "erotic",
  "5000" = "neutral", "5001" = "neutral",
  "5002" = "neutral", "5008" = "neutral"
)

video_to_category <- function(video_vec) {
  video_num <- gsub("^v", "", as.character(video_vec))
  cat_chr   <- unname(VIDEO_CATEGORY_MAP[video_num])
  factor(cat_chr, levels = c("neutral", "horror", "erotic"))
}

# ==============================================================================
# CONTRAST CODING
# ==============================================================================
# Sum coding (symmetric contrasts) via hypr — no reference category.
# Coefficient names in brms output: drug_groupOT, drug_groupDA, drug_groupOTxDA.

drug_levels <- c("OT_DA", "OT_PbDA", "PbOT_DA", "PbOT_PbDA")

contrasts_hypr <- hypr(
  GrandMean = (OT_DA + OT_PbDA + PbOT_DA + PbOT_PbDA) / 4 ~ 0,
  OT        = (OT_DA + OT_PbDA) / 2 ~ (PbOT_DA + PbOT_PbDA) / 2,
  DA        = (OT_DA + PbOT_DA) / 2 ~ (OT_PbDA + PbOT_PbDA) / 2,
  OTxDA     = (OT_DA + PbOT_PbDA) / 2 ~ (OT_PbDA + PbOT_DA) / 2,
  levels    = drug_levels
)

hc <- contr.hypothesis(contrasts_hypr)

# ==============================================================================
# PRIORS
# ==============================================================================
# Weakly informative priors validated via prior predictive check
# (see 00_prior_predictive_check.R).
# 
# Intercept centered at 0 (with sum coding, intercept = grand mean).
# Fixed effects (b) kept tight — drug effects in Fisher-z are expected small.
# sd and sigma use half-normal (brms auto-truncates at 0).
# Tighter prior for multimembership term reflects expectation that individual
# "shareability" is smaller than video-level or pair-level variance.
# lkj(1) for correlations between drug_group slopes within ROIs.

isc_priors <- c(
  prior(normal(0, 0.3), class = "Intercept"),
  prior(normal(0, 0.2), class = "sd"),
  prior(normal(0, 0.2), class = "sigma"),
  prior(normal(0, 0.15), class = "b"),
  prior(normal(0, 0.05), class = "sd", coef = "Intercept", group = "mmSubj1Subj2"),
  prior(lkj(1), class = "cor")
)

# ==============================================================================
# PREFLIGHT
# ==============================================================================
cat("\n--- PREFLIGHT CHECKS ---\n")
if (!dir.exists(DERIV))   stop(sprintf("X DERIV not found: %s",   DERIV))
if (!dir.exists(MBA_DIR)) stop(sprintf("X MBA_DIR not found: %s", MBA_DIR))
cat(sprintf("  DERIV   : %s\n", DERIV))
cat(sprintf("  MBA_DIR : %s\n", MBA_DIR))

for (atlas in ATLASES) {
  data_path <- file.path(MBA_DIR, sprintf("MBA_ISC_atlas-%s.txt", atlas))
  if (!file.exists(data_path)) stop(sprintf("X Data file not found: %s", data_path))
  cat(sprintf("  %-6s  : %s\n", atlas, data_path))
}

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
cmdstanr::check_cmdstan_toolchain(fix = TRUE, quiet = TRUE)
cat("  cmdstanr: ok\n")

if (!is.null(VIDEO_CATEGORY_FILTER)) {
  valid_cats <- c("neutral", "horror", "erotic")
  if (!VIDEO_CATEGORY_FILTER %in% valid_cats)
    stop(sprintf("X VIDEO_CATEGORY_FILTER must be one of: %s",
                 paste(valid_cats, collapse = ", ")))
  cat(sprintf("  Video filter: %s\n", VIDEO_CATEGORY_FILTER))
} else {
  cat("  Video filter: none (all categories)\n")
}
cat("--- PREFLIGHT PASSED ---\n\n")

# ==============================================================================
# MAIN LOOP — atlas
# ==============================================================================
for (atlas in ATLASES) {
  
  cat(sprintf("\n%s\n  ATLAS : %s  |  VIDEO : %s\n%s\n",
              strrep("=", 65), atlas,
              if (!is.null(VIDEO_CATEGORY_FILTER)) VIDEO_CATEGORY_FILTER else "all",
              strrep("=", 65)))
  
  data_path <- file.path(MBA_DIR, sprintf("MBA_ISC_atlas-%s.txt", atlas))
  
  # Output directory: atlas / video_category
  video_label <- if (!is.null(VIDEO_CATEGORY_FILTER)) VIDEO_CATEGORY_FILTER else "all_videos"
  out_dir     <- file.path(OUT_DIR, atlas, video_label)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  # ── load ──────────────────────────────────────────────────────────────
  cat(sprintf("  Loading: %s\n", data_path))
  dat_full <- read_tsv(data_path, show_col_types = FALSE)
  cat(sprintf("  Rows (raw)   : %s\n",  scales::comma(nrow(dat_full))))
  cat(sprintf("  Subjects     : %d\n",  n_distinct(c(dat_full$Subj1, dat_full$Subj2))))
  cat(sprintf("  Videos       : %d\n",  n_distinct(dat_full$Video)))
  cat(sprintf("  ROIs         : %d\n",  n_distinct(dat_full$ROI)))
  
  # ── sanity checks ─────────────────────────────────────────────────────
  required_cols <- c("ROI", "Y", "Subj1", "Subj2",
                     "Subj1_OT", "Subj1_DA",
                     "Subj2_OT", "Subj2_DA",
                     "Video")
  missing_cols <- setdiff(required_cols, colnames(dat_full))
  if (length(missing_cols) > 0)
    stop(sprintf("X Missing columns: %s", paste(missing_cols, collapse = ", ")))
  
  y_range <- range(dat_full$Y, na.rm = TRUE)
  cat(sprintf("  Y range      : [%.3f, %.3f]", y_range[1], y_range[2]))
  if (y_range[2] > 3 || y_range[1] < -3) {
    warning("  Y values outside (-3, 3) — check Fisher-z upstream.")
  } else {
    cat("  (looks like Fisher-z)\n")
  }
  
  # ── shared subject levels ─────────────────────────────────────────────
  all_subjects <- sort(unique(c(as.character(dat_full$Subj1),
                                as.character(dat_full$Subj2))))
  
  # ── data preparation ──────────────────────────────────────────────────
  dat <- dat_full %>%
    mutate(
      Subj1_drug = case_when(
        Subj1_OT == "OT"   & Subj1_DA == "DA"   ~ "OT_DA",
        Subj1_OT == "OT"   & Subj1_DA == "PbDA" ~ "OT_PbDA",
        Subj1_OT == "PbOT" & Subj1_DA == "DA"   ~ "PbOT_DA",
        Subj1_OT == "PbOT" & Subj1_DA == "PbDA" ~ "PbOT_PbDA",
        TRUE ~ NA_character_
      ),
      Subj2_drug = case_when(
        Subj2_OT == "OT"   & Subj2_DA == "DA"   ~ "OT_DA",
        Subj2_OT == "OT"   & Subj2_DA == "PbDA" ~ "OT_PbDA",
        Subj2_OT == "PbOT" & Subj2_DA == "DA"   ~ "PbOT_DA",
        Subj2_OT == "PbOT" & Subj2_DA == "PbDA" ~ "PbOT_PbDA",
        TRUE ~ NA_character_
      ),
      VideoCategory = video_to_category(Video)
    ) %>%
    
    # Within-group pairs only — cross-group ISC not meaningful
    filter(Subj1_drug == Subj2_drug) %>%
    
    # Filter to single video category (VideoCategory then constant, dropped from formula)
    { if (!is.null(VIDEO_CATEGORY_FILTER))
      filter(., VideoCategory == VIDEO_CATEGORY_FILTER)
      else . } %>%
    
    mutate(
      drug_group    = factor(Subj1_drug, levels = drug_levels),
      VideoCategory = droplevels(VideoCategory),
      ROI   = factor(as.character(ROI)),
      Video = factor(as.character(Video)),
      Subj1 = factor(as.character(Subj1), levels = all_subjects),
      Subj2 = factor(as.character(Subj2), levels = all_subjects)
    ) %>%
    filter(!is.na(Y), !is.na(VideoCategory), !is.na(drug_group))
  
  cat(sprintf("  Rows (within-group filter)   : %s\n", scales::comma(nrow(dat))))
  if (!is.null(VIDEO_CATEGORY_FILTER))
    cat(sprintf("  Rows (video category filter) : %s\n", scales::comma(nrow(dat))))
  
  contrasts(dat$drug_group) <- hc
  
  # ── pair counts ───────────────────────────────────────────────────────
  pair_counts <- dat %>% count(drug_group, name = "n_pairs")
  cat("  Pairs per drug group:\n")
  print(pair_counts)
  
  low_n <- pair_counts %>% filter(n_pairs < 50)
  if (nrow(low_n) > 0)
    warning(sprintf("  Low pair count (<50): %s — posteriors will be wide.",
                    paste(low_n$drug_group, collapse = ", ")))
  
  if (any(is.na(dat$VideoCategory))) {
    bad <- dat %>% filter(is.na(VideoCategory)) %>% distinct(Video) %>% pull()
    stop(sprintf("X Unknown videos: %s — add to VIDEO_CATEGORY_MAP.",
                 paste(bad, collapse = ", ")))
  }
  
  # ── formula ───────────────────────────────────────────────────────────
  if (!is.null(VIDEO_CATEGORY_FILTER)) {
    model_formula <- bf(
      Y ~ drug_group
      + (drug_group | gr(ROI, dist = "student"))    # random slopes → separate posteriors per ROI
      + (1 | mm(Subj1, Subj2))                      # MBA multimembership: shared-subject non-independence
      + (1 | Subj1:Subj2)                           # unique pair-level random effect
      + (1 | Video),                                # video-level variance within category
      decomp = "QR"
    )
    cat(sprintf("  Formula: single-category ('%s') — VideoCategory dropped\n",
                VIDEO_CATEGORY_FILTER))
  } else {
    model_formula <- bf(
      Y ~ drug_group * VideoCategory
      + (1 | gr(ROI, dist = "student"))
      + (1 | mm(Subj1, Subj2))
      + (1 | Video),
      decomp = "QR"
    )
    cat("  Formula: all-categories — drug_group * VideoCategory interaction\n")
  }
  
  # ── fit ───────────────────────────────────────────────────────────────
  fit_file <- file.path(out_dir, "fit_joint")
  cat(sprintf("\n  Starting MCMC (%d chains x %d iter, %d warmup, %d threads)...\n",
              CHAINS, ITER, WARMUP, THREADS))
  t_start <- proc.time()
  
  fit <- tryCatch({
    brm(
      formula    = model_formula,
      data       = dat,
      family     = student(),
      prior      = isc_priors,
      chains     = CHAINS,
      iter       = ITER,
      warmup     = WARMUP,
      cores      = CORES,
      threads    = threading(THREADS),
      backend    = "cmdstanr",
      control    = list(
        adapt_delta   = ADAPT_DELTA,
        max_treedepth = MAX_TREEDEPTH
      ),
      refresh    = 100,
      seed       = 42,
      file       = fit_file,
      file_refit = "on_change"
    )
  }, error = function(e) {
    cat(sprintf("  X brm() failed: %s\n", e$message))
    NULL
  })
  
  elapsed <- proc.time() - t_start
  cat(sprintf("  Elapsed: %.1f minutes\n", elapsed["elapsed"] / 60))
  if (is.null(fit)) stop("Model fitting failed — check Stan errors above.")
  
  # ── convergence ───────────────────────────────────────────────────────
  rhat_vals <- rhat(fit)
  np        <- nuts_params(fit)
  n_div     <- sum(np$Value[np$Parameter == "divergent__"])
  rhat_max  <- max(rhat_vals, na.rm = TRUE)
  
  cat(sprintf("\n  Max Rhat         : %.4f  %s\n",
              rhat_max, ifelse(rhat_max <= 1.01, "ok", "X > 1.01")))
  cat(sprintf("  Divergent trans. : %d    %s\n",
              n_div, ifelse(n_div == 0, "ok", "X > 0")))
  
  # ── posterior predictive check ────────────────────────────────────────
  pp_post <- pp_check(fit, ndraws = 100) +
    xlim(-2, 2) +
    labs(title = "Posterior predictive check",
         subtitle = sprintf("atlas=%s | video=%s", atlas, video_label))
  ggsave(file.path(out_dir, "posterior_predictive_check.png"),
         plot = pp_post, width = 8, height = 5)
  
  # ── fixed effects summary ─────────────────────────────────────────────
  summ <- as_tibble(fixef(fit, summary = TRUE), rownames = "term") %>%
    rename(mean = Estimate, se = Est.Error,
           q2.5 = `Q2.5`, q97.5 = `Q97.5`) %>%
    mutate(
      ci_excludes_zero = !(q2.5 <= 0 & q97.5 >= 0),
      atlas            = atlas,
      video_filter     = video_label,
      .before          = 1
    )
  
  write_csv(summ, file.path(out_dir, "summary_joint.csv"))
  cat("\n  Fixed effects summary:\n")
  print(summ %>% select(term, mean, q2.5, q97.5, ci_excludes_zero), n = 30)
  
  # ── save outputs ──────────────────────────────────────────────────────
  used_data_dir <- file.path(out_dir, "model_used_data_log")
  dir.create(used_data_dir, showWarnings = FALSE)
  write_csv(dat, file.path(used_data_dir, "used_data.csv"))
  write_tsv(dat, file.path(used_data_dir, "used_data.txt"))
  cat(sprintf("  Used data saved -> %s\n", used_data_dir))
  
  save.image(file = file.path(out_dir, "fit_joint.RData"))
  cat(sprintf("  .RData saved    -> %s\n", file.path(out_dir, "fit_joint.RData")))
  
  # ── fit log ───────────────────────────────────────────────────────────
  log_df <- tibble(
    atlas        = atlas,
    video_filter = video_label,
    n_rows_raw   = nrow(dat_full),
    n_rows_used  = nrow(dat),
    n_subjects   = length(all_subjects),
    rhat_max     = round(rhat_max, 4),
    n_divergent  = n_div,
    elapsed_min  = round(elapsed["elapsed"] / 60, 1),
    converged    = rhat_max <= 1.01 & n_div == 0
  )
  write_csv(log_df, file.path(out_dir, "fit_log.csv"))
  cat("\n  Fit log:\n")
  print(log_df)
}

cat(sprintf("\n%s\nALL COMPLETE\nOutput -> %s\n%s\n",
            strrep("=", 65), OUT_DIR, strrep("=", 65)))
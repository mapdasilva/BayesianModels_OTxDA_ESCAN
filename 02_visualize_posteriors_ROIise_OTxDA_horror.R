#!/usr/bin/env Rscript
# ==============================================================================
# 04_visualize_posteriors_ROIwise.R
#
# Merged posterior visualization — combines:
#   - Quantile-based tail colouring + evidence flags
#   - Detailed interpretation text generator
#   - Multi-page PDF with cover page
#   - All-ROIs summary page with shared x-axis
#   - Strip label highlighting when posterior mean falls in a tail zone
#   - OT × DA scatter plot
#   - P(direction) heatmap
#   - Forest plot
#
# PDF STRUCTURE (per contrast — OT, DA, OTxDA)
# --------------------------------------------
#   Page 1 : Cover / legend key
#   Page 2 : All ROIs on one page — shared x-axis centred on 0,
#            strip labels coloured by tail zone of the posterior mean,
#            NO vlines (tail colouring encodes the same information)
#   Pages 3+: One ROI per page — density + interpretation text
#
# EVIDENCE FLAGS
# --------------
#   *** = 99% CI excludes zero  (very strong evidence)
#   **  = 95% CI excludes zero  (strong evidence)
#   *   = 90% CI excludes zero  (moderate evidence)
#   (none) = 90% CI includes zero (no conclusive effect)
#
# PNG OUTPUTS
# -----------
#   png1_heatmap.png          : P(direction) heatmap — all ROIs x all contrasts
#   png2_forest.png           : Forest plot — median + CI, all three contrasts
#   png3_scatter_OT_vs_DA.png : OT vs DA scatter — ROIs in OT x DA space
# ==============================================================================

library(brms)
library(tidybayes)
library(tidyverse)
library(ggplot2)
library(patchwork)
library(grid)
library(glue)
library(ggrepel)
# scales is available via ggplot2 — always use scales:: prefix explicitly

# ==============================================================================
# CONFIGURATION
# ==============================================================================
RDATA_FILE <- "F:/MiguelWorkbench/bids/derivatives/R_ESCAN_results/Yeo7/horror/fit_joint.RData"
OUT_DIR    <- "F:/MiguelWorkbench/bids/derivatives/R_ESCAN_results/Yeo7/horror/posteriors"

# !! Verify these match dimnames(coef(fit, summary=FALSE)$ROI)[[3]] !!
CONTRAST_OT    <- "drug_groupOT"
CONTRAST_DA    <- "drug_groupDA"
CONTRAST_OTxDA <- "drug_groupOTxDA"

CONTRAST_LABELS <- c(
  "drug_groupOT"    = "OT Effect\n(OT vs. Placebo-OT)",
  "drug_groupDA"    = "DA Effect\n(DA vs. Placebo-DA)",
  "drug_groupOTxDA" = "OT \u00d7 DA Interaction"
)
CONTRAST_TERMS <- c(CONTRAST_OT, CONTRAST_DA, CONTRAST_OTxDA)

# Quantile thresholds for tail colouring and evidence flags
Q_OUTER      <- 0.95   # beyond this → strong evidence    → ** flag
Q_INNER      <- 0.90   # beyond this → moderate evidence  → *  flag
Q_VERY_OUTER <- 0.99   # beyond this → very strong evidence → *** flag

# Credible interval width for forest plot / summary stats
CI_WIDTH <- 0.95

# P(direction) thresholds for interpretation language
P_STRONG   <- 0.90
P_MODERATE <- 0.75

# Page dimensions for PDFs (inches)
PAGE_W <- 8
PAGE_H <- 8   # increase if you have many ROIs

# Yeo7 network labels — keys must match your ROI factor levels exactly
YEO7_LABELS <- c(
  "1" = "Visual",
  "2" = "Somatomotor",
  "3" = "Dorsal Attention",
  "4" = "Ventral Attention",
  "5" = "Limbic",
  "6" = "Frontoparietal",
  "7" = "Default Mode"
)

# ==============================================================================
# COLOURS
# ==============================================================================
COL_POS <- "#D55E00"
COL_NEG <- "#0072B2"

TAIL_COLOURS <- c(
  left_strong    = "#1565C0",
  left_moderate  = "#90CAF9",
  body           = "#E0E0E0",
  right_moderate = "#EF9A9A",
  right_strong   = "#C62828"
)

STRIP_LABEL_COLOURS <- c(
  left_strong    = "#1565C0",
  left_moderate  = "#1E88E5",
  body           = "#212121",
  right_moderate = "#E53935",
  right_strong   = "#B71C1C"
)

# ==============================================================================
# HELPERS
# ==============================================================================

roi_label <- function(roi_code) {
  lbl <- YEO7_LABELS[as.character(roi_code)]
  ifelse(is.na(lbl), as.character(roi_code), lbl)
}

value_to_tail_zone <- function(val, q_lo_outer, q_lo_inner,
                               q_hi_inner, q_hi_outer) {
  case_when(
    val <= q_lo_outer ~ "left_strong",
    val <= q_lo_inner ~ "left_moderate",
    val >= q_hi_outer ~ "right_strong",
    val >= q_hi_inner ~ "right_moderate",
    TRUE              ~ "body"
  )
}

density_with_tails <- function(samples, q_inner = Q_INNER, q_outer = Q_OUTER,
                               q_very_outer = Q_VERY_OUTER) {
  q_lo_vout  <- quantile(samples, 1 - q_very_outer)
  q_lo_outer <- quantile(samples, 1 - q_outer)
  q_lo_inner <- quantile(samples, 1 - q_inner)
  q_hi_inner <- quantile(samples, q_inner)
  q_hi_outer <- quantile(samples, q_outer)
  q_hi_vout  <- quantile(samples, q_very_outer)
  
  dens <- density(samples, n = 2048)
  df <- tibble(x = dens$x, y = dens$y) %>%
    mutate(
      tail_zone = case_when(
        x <= q_lo_outer ~ "left_strong",
        x <= q_lo_inner ~ "left_moderate",
        x >= q_hi_outer ~ "right_strong",
        x >= q_hi_inner ~ "right_moderate",
        TRUE            ~ "body"
      ),
      tail_zone = factor(tail_zone,
                         levels = c("left_strong", "left_moderate",
                                    "body",
                                    "right_moderate", "right_strong"))
    )
  
  pm <- mean(samples)
  
  list(
    df             = df,
    ci90           = c(q_lo_inner,  q_hi_inner),
    ci95           = c(q_lo_outer,  q_hi_outer),
    ci99           = c(q_lo_vout,   q_hi_vout),
    post_mean      = pm,
    post_med       = median(samples),
    p_pos          = mean(samples > 0),
    p_neg          = mean(samples < 0),
    mean_tail_zone = value_to_tail_zone(pm, q_lo_outer, q_lo_inner,
                                        q_hi_inner, q_hi_outer)
  )
}

evidence_flag <- function(ci90, ci95, ci99) {
  if (ci99[1] > 0 | ci99[2] < 0) return("***")
  if (ci95[1] > 0 | ci95[2] < 0) return("**")
  if (ci90[1] > 0 | ci90[2] < 0) return("*")
  return("")
}

# ==============================================================================
# INTERPRETATION TEXT GENERATOR
# ==============================================================================
make_interpretation <- function(roi_name, contrast_name,
                                post_mean, ci90, ci95, ci99,
                                p_pos, video_cat) {
  
  drug_full <- switch(contrast_name,
                      "drug_groupOT"    = "Oxytocin (OT vs PbOT, collapsed across DA condition)",
                      "drug_groupDA"    = "Dopamine agonist (DA vs PbDA, collapsed across OT condition)",
                      "drug_groupOTxDA" = "OT \u00d7 DA Interaction",
                      contrast_name
  )
  
  direction <- if (post_mean > 0) "higher" else "lower"
  exc90     <- ci90[1] > 0 | ci90[2] < 0
  exc95     <- ci95[1] > 0 | ci95[2] < 0
  exc99     <- ci99[1] > 0 | ci99[2] < 0
  p_dir     <- if (post_mean > 0) round(p_pos * 100, 1) else round((1 - p_pos) * 100, 1)
  
  conf_str <- if (exc99) {
    "The 99% credible interval excludes zero — very strong evidence of a drug effect."
  } else if (exc95) {
    "The 95% credible interval excludes zero — strong evidence of a drug effect."
  } else if (exc90) {
    "The 90% credible interval excludes zero — moderate evidence of a drug effect."
  } else {
    "The credible intervals include zero; no conclusive drug effect in this ROI."
  }
  
  interp <- if (exc90) {
    sprintf(
      paste0("Drug-active subjects showed %s ISC in the %s network during %s videos\n",
             "(posterior mean Fisher-z difference = %.3f).\n",
             "%s of posterior draws support this direction."),
      direction, roi_name, video_cat, abs(post_mean), paste0(p_dir, "%")
    )
  } else {
    sprintf(
      paste0("No clear drug effect on ISC in the %s network during %s videos\n",
             "(posterior mean = %.3f; CIs span zero)."),
      roi_name, video_cat, post_mean
    )
  }
  
  paste0(
    "Contrast : ", drug_full, "\n",
    "ROI      : ", roi_name, "\n",
    "Video    : ", video_cat, "\n\n",
    "Posterior mean  : ", sprintf("%.4f", post_mean), "  (Fisher z-units)\n",
    "90% CI          : [", sprintf("%.4f", ci90[1]), ", ", sprintf("%.4f", ci90[2]), "]\n",
    "95% CI          : [", sprintf("%.4f", ci95[1]), ", ", sprintf("%.4f", ci95[2]), "]\n",
    "99% CI          : [", sprintf("%.4f", ci99[1]), ", ", sprintf("%.4f", ci99[2]), "]\n",
    "P(effect > 0)   : ", sprintf("%.1f%%", p_pos * 100), "\n\n",
    conf_str, "\n\n",
    interp, "\n\n",
    "Note: Values are in Fisher z-transformed correlation units.\n",
    "      A difference of ~0.10 corresponds to a moderate ISC difference.\n",
    "      *** = 99% CI excl. zero   ** = 95% CI excl. zero   * = 90% CI excl. zero"
  )
}

# ==============================================================================
# PER-ROI DENSITY PAGE  (individual pages — density + interpretation text)
# ==============================================================================
make_roi_page <- function(samples, roi_code, contrast_name, video_cat) {
  
  roi_name  <- roi_label(roi_code)
  td        <- density_with_tails(samples)
  flag      <- evidence_flag(td$ci90, td$ci95, td$ci99)
  title_str <- sprintf("%s  \u2014  %s%s",
                       roi_name,
                       gsub("drug_group", "", contrast_name),
                       if (nchar(flag) > 0) paste0("  ", flag) else "")
  title_col <- STRIP_LABEL_COLOURS[td$mean_tail_zone]
  
  p_density <- ggplot(td$df, aes(x = x, y = y, fill = tail_zone)) +
    geom_area(colour = NA) +
    geom_vline(xintercept = 0,
               linetype = "dashed", colour = "black", linewidth = 0.6) +
    geom_vline(xintercept = td$post_mean,
               linetype = "solid", colour = "#37474F", linewidth = 0.8) +
    geom_vline(xintercept = td$ci95,
               linetype = "dotted", colour = "#37474F", linewidth = 0.5) +
    scale_fill_manual(
      values = TAIL_COLOURS,
      labels = c(
        left_strong    = sprintf("< %d%% (strong neg.)",    round((1 - Q_OUTER) * 100)),
        left_moderate  = sprintf("%d\u2013%d%% (moderate neg.)",
                                 round((1 - Q_OUTER) * 100),
                                 round((1 - Q_INNER) * 100)),
        body           = sprintf("%d\u2013%d%% (body)",
                                 round((1 - Q_INNER) * 100),
                                 round(Q_INNER * 100)),
        right_moderate = sprintf("%d\u2013%d%% (moderate pos.)",
                                 round(Q_INNER  * 100),
                                 round(Q_OUTER  * 100)),
        right_strong   = sprintf("> %d%% (strong pos.)",   round(Q_OUTER  * 100))
      ),
      name = "Posterior region"
    ) +
    annotate("text",
             x = Inf, y = Inf,
             hjust = 1.05, vjust = 1.5,
             label = sprintf("Mean = %.3f\n95%% CI [%.3f, %.3f]",
                             td$post_mean, td$ci95[1], td$ci95[2]),
             size = 3.2, colour = "#37474F") +
    labs(
      title   = title_str,
      x       = "\u0394 Fisher-z ISC  (drug \u2212 placebo)",
      y       = "Posterior density",
      caption = sprintf("P(effect > 0) = %.1f%%  |  Video: %s",
                        td$p_pos * 100, video_cat)
    ) +
    theme_classic(base_size = 11) +
    theme(
      legend.position  = "bottom",
      legend.key.size  = unit(0.4, "cm"),
      legend.text      = element_text(size = 8),
      plot.title       = element_text(face = "bold", size = 12,
                                      colour = title_col),
      plot.caption     = element_text(colour = "grey40", size = 8),
      panel.background = element_rect(fill = "white", colour = NA),
      plot.background  = element_rect(fill = "white", colour = NA)
    )
  
  interp_str <- make_interpretation(
    roi_name      = roi_name,
    contrast_name = contrast_name,
    post_mean     = td$post_mean,
    ci90          = td$ci90,
    ci95          = td$ci95,
    ci99          = td$ci99,
    p_pos         = td$p_pos,
    video_cat     = video_cat
  )
  
  p_text <- ggplot() +
    annotate("text",
             x = 0, y = 1,
             label  = interp_str,
             hjust  = 0, vjust = 1,
             size   = 3,
             family = "mono",
             colour = "#212121") +
    xlim(0, 1) + ylim(0, 1) +
    theme_void() +
    theme(
      plot.margin      = margin(10, 10, 10, 10),
      plot.background  = element_rect(fill = "white", colour = NA)
    )
  
  p_density / p_text + plot_layout(heights = c(3, 2))
}

# ==============================================================================
# ALL-ROIs SUMMARY PAGE
# ==============================================================================
make_all_rois_page <- function(draws_df, contrast_name, video_cat) {
  
  roi_codes <- sort(unique(draws_df$ROI))
  
  td_list <- map(roi_codes, function(rc) {
    samples <- draws_df %>% filter(ROI == rc) %>% pull(roi_effect)
    td      <- density_with_tails(samples)
    list(
      df             = td$df %>% mutate(ROI = rc),
      post_mean      = td$post_mean,
      ci95_lo        = td$ci95[1],
      ci95_hi        = td$ci95[2],
      flag           = evidence_flag(td$ci90, td$ci95, td$ci99),
      mean_tail_zone = td$mean_tail_zone
    )
  })
  names(td_list) <- roi_codes
  
  all_dens <- bind_rows(map(td_list, "df")) %>%
    mutate(network = roi_label(ROI)) %>%
    group_by(ROI) %>%
    mutate(y_norm = y / max(y)) %>%
    ungroup()
  
  summ_rows <- tibble(
    ROI            = roi_codes,
    network        = roi_label(roi_codes),
    post_mean      = map_dbl(td_list, "post_mean"),
    ci95_lo        = map_dbl(td_list, "ci95_lo"),
    ci95_hi        = map_dbl(td_list, "ci95_hi"),
    flag           = map_chr(td_list, "flag"),
    mean_tail_zone = map_chr(td_list, "mean_tail_zone")
  ) %>%
    mutate(
      strip_label  = if_else(flag != "",
                             paste0(network, "  ", flag),
                             network),
      strip_label  = factor(strip_label,
                            levels = strip_label[order(as.numeric(ROI))]),
      label_colour = STRIP_LABEL_COLOURS[mean_tail_zone],
      strip_bg     = case_when(
        mean_tail_zone == "right_strong"   ~ "#FFCDD2",
        mean_tail_zone == "right_moderate" ~ "#FFEBEE",
        mean_tail_zone == "left_strong"    ~ "#BBDEFB",
        mean_tail_zone == "left_moderate"  ~ "#E3F2FD",
        TRUE                               ~ "white"
      )
    )
  
  all_dens <- all_dens %>%
    left_join(summ_rows %>% select(ROI, strip_label, label_colour, strip_bg),
              by = "ROI") %>%
    mutate(strip_label = factor(strip_label,
                                levels = levels(summ_rows$strip_label)))
  
  summ_rows <- summ_rows %>%
    mutate(strip_label = factor(strip_label,
                                levels = levels(summ_rows$strip_label)))
  
  highlight_rows <- summ_rows %>%
    filter(mean_tail_zone != "body") %>%
    mutate(xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf)
  
  x_abs_max <- max(abs(all_dens$x)) * 1.05
  x_lim     <- c(-x_abs_max, x_abs_max)
  
  p <- ggplot(all_dens, aes(x = x, y = y_norm)) +
    
    # Highlight background for tail ROIs
    geom_rect(
      data        = highlight_rows,
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
          fill = mean_tail_zone),
      alpha       = 0.18,
      inherit.aes = FALSE,
      show.legend = FALSE
    ) +
    
    # Density areas (tail-coloured)
    geom_area(aes(fill = tail_zone), colour = NA, alpha = 0.90) +
    
    # Zero reference — only vertical line on this page
    geom_vline(xintercept = 0,
               linetype = "solid", colour = "black", linewidth = 0.5) +
    
    # Posterior mean numeric label (right edge of each strip)
    geom_text(
      data        = summ_rows,
      aes(x = x_abs_max * 0.98, y = 0.72,
          label  = sprintf("%.3f", post_mean),
          colour = mean_tail_zone),
      hjust       = 1, size = 2.6, fontface = "bold",
      inherit.aes = FALSE,
      show.legend = FALSE
    ) +
    
    scale_fill_manual(
      values = c(TAIL_COLOURS,
                 left_strong    = "#1565C0",
                 left_moderate  = "#1E88E5",
                 right_moderate = "#E53935",
                 right_strong   = "#B71C1C"),
      breaks = names(TAIL_COLOURS),
      labels = c(
        left_strong    = sprintf("< %d%%",  round((1 - Q_OUTER) * 100)),
        left_moderate  = sprintf("%d\u2013%d%%",
                                 round((1 - Q_OUTER) * 100),
                                 round((1 - Q_INNER) * 100)),
        body           = "body",
        right_moderate = sprintf("%d\u2013%d%%",
                                 round(Q_INNER * 100),
                                 round(Q_OUTER * 100)),
        right_strong   = sprintf("> %d%%",  round(Q_OUTER * 100))
      ),
      name = "Posterior region"
    ) +
    scale_colour_manual(
      values = STRIP_LABEL_COLOURS,
      guide  = "none"
    ) +
    scale_x_continuous(
      limits = x_lim,
      breaks = scales::pretty_breaks(7),
      expand = c(0, 0)
    ) +
    scale_y_continuous(breaks = NULL,
                       expand = expansion(mult = c(0, 0.15))) +
    
    facet_wrap(~ strip_label, ncol = 1, strip.position = "left") +
    
    labs(
      title    = sprintf("All ROIs \u2014 %s", gsub("drug_group", "", contrast_name)),
      subtitle = glue(
        "Video: {video_cat}  |  Shared x-axis centred on 0  |  ",
        "Coloured background + label = posterior mean in a tail  |  ",
        "*** 99% CI   ** 95% CI   * 90% CI  (all exclude zero)"
      ),
      x       = "\u0394 Fisher-z ISC  (drug \u2212 placebo)",
      y       = NULL,
      caption = paste0(
        "Each strip y-normalised independently (shapes comparable, not amplitudes).\n",
        "Number at right edge = posterior mean (Fisher-z)."
      )
    ) +
    
    theme_classic(base_size = 10) +
    theme(
      strip.placement    = "outside",
      strip.background   = element_rect(fill = "white", colour = NA),
      strip.text.y.left  = element_text(angle = 0, hjust = 1,
                                        face  = "bold", size = 9),
      panel.background   = element_rect(fill = "white", colour = NA),
      plot.background    = element_rect(fill = "white", colour = NA),
      panel.spacing.y    = unit(3, "pt"),
      axis.line.y        = element_blank(),
      axis.ticks.y       = element_blank(),
      legend.position    = "bottom",
      legend.key.size    = unit(0.4, "cm"),
      legend.text        = element_text(size = 8),
      plot.title         = element_text(face = "bold", size = 13),
      plot.subtitle      = element_text(size = 8,   colour = "grey40"),
      plot.caption       = element_text(size = 7.5, colour = "grey50"),
      plot.margin        = margin(8, 12, 8, 4)
    ) +
    guides(fill = guide_legend(nrow = 1,
                               override.aes = list(alpha = 1, colour = NA)))
  
  # Post-hoc: colour strip text labels via gtable manipulation
  gt <- ggplot_build(p)
  gt <- ggplot_gtable(gt)
  
  strip_grobs      <- grep("strip", gt$layout$name)
  label_colour_map <- setNames(summ_rows$label_colour,
                               as.character(summ_rows$strip_label))
  
  for (i in seq_along(strip_grobs)) {
    strip_grob <- gt$grobs[[strip_grobs[i]]]
    text_idx   <- grep("text|label", names(strip_grob$children),
                       ignore.case = TRUE)
    if (length(text_idx) == 0) next
    label_txt <- strip_grob$children[[text_idx[1]]]$label
    if (is.null(label_txt)) next
    matched_col <- label_colour_map[label_txt]
    if (!is.na(matched_col))
      gt$grobs[[strip_grobs[i]]]$children[[text_idx[1]]]$gp$col <- matched_col
  }
  
  class(gt) <- c("gtable_coloured", class(gt))
  gt
}

print.gtable_coloured <- function(x, ...) {
  grid::grid.newpage()
  grid::grid.draw(x)
}

# ==============================================================================
# PDF GENERATOR  (cover + all-ROIs page + one page per ROI)
# ==============================================================================
generate_pdf <- function(draws_df, contrast_name, out_file, video_cat) {
  
  cat(sprintf("\nGenerating PDF: %s\n", out_file))
  
  pdf(out_file, width = PAGE_W, height = PAGE_H, onefile = TRUE)
  
  # ── PAGE 1: cover ──────────────────────────────────────────────────────
  cover_text <- paste0(
    "Per-ROI Posterior Distributions\n\n",
    "Contrast  : ", gsub("drug_group", "", contrast_name), "\n",
    "Direction : drug-active minus placebo (positive = drug > placebo)\n",
    "Video     : ", video_cat, "\n\n",
    "Tail colouring (quantile-based):\n",
    "  Dark red   = right tail beyond ", round(Q_OUTER * 100), "th percentile\n",
    "  Light red  = right tail ", round(Q_INNER * 100), "\u2013",
    round(Q_OUTER * 100), "th percentile\n",
    "  Light blue = left tail  ", round((1 - Q_OUTER) * 100), "\u2013",
    round((1 - Q_INNER) * 100), "th percentile\n",
    "  Dark blue  = left tail below ", round((1 - Q_OUTER) * 100), "th percentile\n\n",
    "Strip label & background highlighting (all-ROIs page):\n",
    "  Red label + pink background  = posterior MEAN in positive tail\n",
    "  Blue label + blue background = posterior MEAN in negative tail\n",
    "  Black label + white background = posterior mean in body (no clear effect)\n",
    "  Darker shade = stronger tail (beyond ", round(Q_OUTER * 100), "th percentile)\n\n",
    "Evidence flags:\n",
    "  *** = 99% CI excludes zero  (very strong evidence)\n",
    "  **  = 95% CI excludes zero  (strong evidence)\n",
    "  *   = 90% CI excludes zero  (moderate evidence)\n",
    "  (none) = 90% CI includes zero (no conclusive effect)\n\n",
    "All-ROIs page (page 2):\n",
    "  Solid vertical line = zero (null) only.\n",
    "  No posterior mean or CI lines — tail colouring encodes this.\n",
    "  Number at right edge of each strip = posterior mean (Fisher-z).\n\n",
    "Individual ROI pages (pages 3+):\n",
    "  Solid line   = posterior mean.\n",
    "  Dotted lines = 95% CI bounds.\n",
    "  Dashed line  = zero (null)."
  )
  
  grid.newpage()
  grid.text(cover_text,
            x    = 0.08, y = 0.95,
            just = c("left", "top"),
            gp   = gpar(fontsize = 11, fontfamily = "mono"))
  
  # ── PAGE 2: all ROIs ───────────────────────────────────────────────────
  cat("  Building all-ROIs summary page...\n")
  p_all <- make_all_rois_page(draws_df, contrast_name, video_cat)
  print(p_all)
  cat("  All-ROIs page done.\n")
  
  # ── PAGES 3+: one page per ROI ─────────────────────────────────────────
  for (roi_code in sort(unique(draws_df$ROI))) {
    samples <- draws_df %>% filter(ROI == roi_code) %>% pull(roi_effect)
    
    if (length(samples) < 100) {
      warning(sprintf("  Skipping ROI %s — fewer than 100 draws.", roi_code))
      next
    }
    
    p <- make_roi_page(samples       = samples,
                       roi_code      = roi_code,
                       contrast_name = contrast_name,
                       video_cat     = video_cat)
    print(p)
    cat(sprintf("  ROI %s (%s) done.\n", roi_code, roi_label(roi_code)))
  }
  
  dev.off()
  cat(sprintf("  Saved -> %s\n", out_file))
}

# ==============================================================================
# LOAD MODEL
# ==============================================================================
cat(sprintf("\nLoading: %s\n", RDATA_FILE))
load(RDATA_FILE)

video_cat <- if (n_distinct(dat$VideoCategory) == 1) {
  as.character(unique(dat$VideoCategory))
} else {
  "all categories"
}
cat(sprintf("  Video category: %s\n", video_cat))

# ==============================================================================
# VERIFY CONTRAST TERM NAMES
# ==============================================================================
available_terms <- dimnames(coef(fit, summary = FALSE)$ROI)[[3]]
cat("\n  Available ROI coefficient names:\n")
cat(paste0("    ", available_terms, collapse = "\n"), "\n")

missing_terms <- setdiff(CONTRAST_TERMS, available_terms)
if (length(missing_terms) > 0) {
  stop(sprintf(
    paste0(
      "X Contrast term(s) not found in model: %s\n",
      "  Update CONTRAST_OT / CONTRAST_DA / CONTRAST_OTxDA at top of script.\n",
      "  Available terms: %s"
    ),
    paste(missing_terms, collapse = ", "),
    paste(available_terms, collapse = ", ")
  ))
}
cat("  Contrast terms verified.\n")

# ==============================================================================
# EXTRACT PER-ROI POSTERIOR DRAWS
# ==============================================================================
cat("\nExtracting per-ROI posterior draws...\n")
roi_array <- coef(fit, summary = FALSE)$ROI
roi_names <- dimnames(roi_array)[[2]]

draws_long <- map_dfr(CONTRAST_TERMS, function(term) {
  mat <- roi_array[, , term]
  as_tibble(mat, .name_repair = "minimal") %>%
    set_names(roi_names) %>%
    mutate(draw = row_number()) %>%
    pivot_longer(-draw, names_to = "ROI", values_to = "roi_effect") %>%
    mutate(contrast = term)
})

draws_OT    <- draws_long %>% filter(contrast == CONTRAST_OT)
draws_DA    <- draws_long %>% filter(contrast == CONTRAST_DA)
draws_OTxDA <- draws_long %>% filter(contrast == CONTRAST_OTxDA)

cat(sprintf("  Draws per ROI per contrast: ~%d\n",
            nrow(draws_OT) / length(roi_names)))

# ==============================================================================
# SUMMARY STATISTICS  (used by PNG overview plots)
# ==============================================================================
summary_stats <- draws_long %>%
  group_by(ROI, contrast) %>%
  summarise(
    network    = roi_label(first(ROI)),
    median_val = median(roi_effect),
    q_lo       = quantile(roi_effect, (1 - CI_WIDTH) / 2),
    q_hi       = quantile(roi_effect, 1 - (1 - CI_WIDTH) / 2),
    p_positive = mean(roi_effect > 0),
    p_negative = mean(roi_effect < 0),
    .groups    = "drop"
  ) %>%
  mutate(
    dominant_dir   = if_else(p_positive >= 0.5, "positive", "negative"),
    p_dir          = pmax(p_positive, p_negative),
    contrast_label = dplyr::recode(contrast, !!!CONTRAST_LABELS),
    strength = case_when(
      p_dir >= P_STRONG   ~ "strong",
      p_dir >= P_MODERATE ~ "moderate",
      TRUE                ~ "weak"
    ),
    interpretation = case_when(
      dominant_dir == "positive" & strength == "strong" ~
        glue("Drug \u2191 ISC\nP+ = {scales::percent(p_positive, accuracy=1)}"),
      dominant_dir == "positive" & strength == "moderate" ~
        glue("Likely \u2191 ISC\nP+ = {scales::percent(p_positive, accuracy=1)}"),
      dominant_dir == "positive" ~
        glue("Trend \u2191 ISC\nP+ = {scales::percent(p_positive, accuracy=1)}"),
      dominant_dir == "negative" & strength == "strong" ~
        glue("Drug \u2193 ISC\nP\u2212 = {scales::percent(p_negative, accuracy=1)}"),
      dominant_dir == "negative" & strength == "moderate" ~
        glue("Likely \u2193 ISC\nP\u2212 = {scales::percent(p_negative, accuracy=1)}"),
      TRUE ~
        glue("No direction\nP+ = {scales::percent(p_positive, accuracy=1)}")
    )
  )

# ==============================================================================
# SHARED THEME (PNG overview plots)
# ==============================================================================
theme_isc <- theme_minimal(base_size = 13) +
  theme(
    plot.title       = element_text(face = "bold", size = 14),
    plot.subtitle    = element_text(color = "grey40", size = 10),
    plot.caption     = element_text(color = "grey55", size = 8.5),
    panel.grid.minor = element_blank(),
    legend.position  = "top",
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white", colour = NA)
  )

# ==============================================================================
# PNG 1 — P(DIRECTION) HEATMAP
# ==============================================================================
p_heatmap <- summary_stats %>%
  mutate(
    signed_p = if_else(dominant_dir == "positive", p_dir, -p_dir),
    network  = reorder(network, signed_p)
  ) %>%
  ggplot(aes(x = contrast_label, y = network, fill = signed_p)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(
    aes(label = sprintf("%.0f%%", p_dir * 100),
        color = p_dir > 0.80),
    size = 3.8, fontface = "bold"
  ) +
  scale_fill_distiller(
    palette   = "RdBu",
    limits    = c(-1, 1),
    direction = -1,
    name      = "Signed P(direction)\n\u2190 placebo > drug  |  drug > placebo \u2192",
    labels    = function(x) sprintf("%+.0f%%", x * 100)
  ) +
  scale_color_manual(values = c("FALSE" = "grey65", "TRUE" = "black"),
                     guide = "none") +
  labs(
    title    = "Posterior Probability of Directional Drug Effect per ROI",
    subtitle = glue("Video: {video_cat}"),
    x = NULL, y = NULL,
    caption  = "Cell = P(dominant direction). Red = drug increases ISC; Blue = drug decreases ISC."
  ) +
  theme_isc +
  theme(panel.grid  = element_blank(),
        axis.text.x = element_text(face = "bold"),
        axis.text.y = element_text(face = "bold"))

ggsave(file.path(OUT_DIR, "png1_heatmap.png"),
       plot = p_heatmap, width = 9, height = 5, dpi = 180)
cat("  Saved: png1_heatmap.png\n")

# ==============================================================================
# PNG 2 — FOREST PLOT
# ==============================================================================
roi_order_ot <- summary_stats %>%
  filter(contrast == CONTRAST_OT) %>%
  arrange(median_val) %>%
  pull(network)

p_forest <- summary_stats %>%
  mutate(network = factor(network, levels = roi_order_ot)) %>%
  ggplot(aes(x = median_val, xmin = q_lo, xmax = q_hi,
             y = network, color = contrast_label)) +
  geom_vline(xintercept = 0, linetype = "dashed",
             color = "grey30", linewidth = 0.7) +
  geom_linerange(position = position_dodge(width = 0.55), linewidth = 1.1) +
  geom_point(position    = position_dodge(width = 0.55), size = 2.8) +
  scale_color_brewer(palette = "Set2", name = "Contrast") +
  scale_x_continuous(breaks = scales::pretty_breaks(6)) +
  labs(
    title    = "Forest Plot: ROI-specific Posterior Estimates",
    subtitle = glue("{CI_WIDTH*100}% credible intervals  |  Video: {video_cat}"),
    x        = expression(Delta~"Fisher-z ISC  (drug \u2212 placebo)"),
    y        = NULL,
    caption  = "Dot = posterior median. ROIs ordered by OT effect."
  ) +
  theme_isc +
  theme(panel.grid.major.y = element_blank(),
        axis.text.y        = element_text(face = "bold"))

ggsave(file.path(OUT_DIR, "png2_forest.png"),
       plot = p_forest, width = 9, height = 5.5, dpi = 180)
cat("  Saved: png2_forest.png\n")

# ==============================================================================
# PNG 3 — OT vs DA SCATTER
# ==============================================================================
scatter_dat <- summary_stats %>%
  select(ROI, network, contrast, median_val, p_dir) %>%
  pivot_wider(names_from  = contrast,
              values_from = c(median_val, p_dir))

ot_col  <- paste0("median_val_", CONTRAST_OT)
da_col  <- paste0("median_val_", CONTRAST_DA)
ixn_col <- paste0("median_val_", CONTRAST_OTxDA)
pot_col <- paste0("p_dir_", CONTRAST_OT)
pda_col <- paste0("p_dir_", CONTRAST_DA)

interaction_abs_max <- max(abs(scatter_dat[[ixn_col]]), na.rm = TRUE)

p_scatter <- scatter_dat %>%
  ggplot(aes(x = .data[[ot_col]], y = .data[[da_col]], label = network)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey30") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey30") +
  geom_point(
    aes(color = .data[[ixn_col]],
        size  = pmax(0, (.data[[pot_col]] + .data[[pda_col]]) / 2 - 0.5)),
    alpha = 0.85
  ) +
  ggrepel::geom_text_repel(size = 3.4, max.overlaps = 20, seed = 42,
                           segment.color = "grey70") +
  annotate("text", x =  Inf, y =  Inf, label = "OT \u2191 & DA \u2191",
           hjust = 1.1,  vjust = 1.5,  color = "grey40", fontface = "italic", size = 3) +
  annotate("text", x = -Inf, y =  Inf, label = "OT \u2193 & DA \u2191",
           hjust = -0.1, vjust = 1.5,  color = "grey40", fontface = "italic", size = 3) +
  annotate("text", x =  Inf, y = -Inf, label = "OT \u2191 & DA \u2193",
           hjust = 1.1,  vjust = -0.5, color = "grey40", fontface = "italic", size = 3) +
  annotate("text", x = -Inf, y = -Inf, label = "OT \u2193 & DA \u2193",
           hjust = -0.1, vjust = -0.5, color = "grey40", fontface = "italic", size = 3) +
  scale_color_distiller(
    palette = "PRGn",
    limits  = c(-interaction_abs_max, interaction_abs_max),
    name    = "OT\u00d7DA interaction\n(median Fisher-z)",
    guide   = guide_colorbar(barwidth = 8, barheight = 0.5,
                             title.position = "top", title.hjust = 0.5)
  ) +
  scale_size_continuous(
    range  = c(3, 9),
    name   = "Mean certainty (avg P_OT, P_DA)",
    labels = function(x) scales::percent(x, accuracy = 1)
  ) +
  labs(
    title    = "OT vs. DA Effect per ROI: Dissociating the Two Drug Systems",
    subtitle = glue("Video: {video_cat}"),
    x        = expression("OT effect   " * Delta * "Fisher-z"),
    y        = expression("DA effect   " * Delta * "Fisher-z"),
    caption  = paste0(
      "Color = OT\u00d7DA interaction (purple = reinforce; green = oppose).\n",
      "Size = average posterior certainty across OT and DA contrasts."
    )
  ) +
  coord_cartesian(clip = "off") +
  theme_isc +
  theme(legend.position = "bottom", legend.box = "horizontal")

ggsave(file.path(OUT_DIR, "png3_scatter_OT_vs_DA.png"),
       plot = p_scatter, width = 9, height = 8, dpi = 180)
cat("  Saved: png3_scatter_OT_vs_DA.png\n")

# ==============================================================================
# PDFs — OT, DA, and OT×DA
# ==============================================================================
generate_pdf(draws_OT,
             contrast_name = CONTRAST_OT,
             out_file      = file.path(OUT_DIR, "pdf1_ROI_posteriors_OT.pdf"),
             video_cat     = video_cat)

generate_pdf(draws_DA,
             contrast_name = CONTRAST_DA,
             out_file      = file.path(OUT_DIR, "pdf2_ROI_posteriors_DA.pdf"),
             video_cat     = video_cat)

generate_pdf(draws_OTxDA,
             contrast_name = CONTRAST_OTxDA,
             out_file      = file.path(OUT_DIR, "pdf3_ROI_posteriors_OTxDA.pdf"),
             video_cat     = video_cat)

cat(sprintf("\n\u2713 All outputs saved to: %s\n", OUT_DIR))
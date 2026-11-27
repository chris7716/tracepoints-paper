#!/usr/bin/env Rscript

library(tidyverse)
library(ggplot2)
library(patchwork)
library(cowplot)
library(ggh4x)

# Configuration: set directories via environment variables or use default relative paths
data_dir <- Sys.getenv("TRACEPOINTS_DATA_DIR", unset = "data")
fig_dir <- Sys.getenv("TRACEPOINTS_FIG_DIR", unset = "paper/figures")

# Read data
# Simulation table and its memory mode (paper: gap-affine2p v4, adaptive without Low)
sim_table <- Sys.getenv("TRACEPOINTS_SIM_TABLE", unset = "benchmark.results.gap-affine2p.tsv")
sim_mode <- Sys.getenv("TRACEPOINTS_SIM_MODE", unset = "high")
data <- read_tsv(file.path(data_dir, "simulated-data", sim_table), show_col_types = FALSE)
message("Simulation table: ", sim_table, ", memory mode ", sim_mode, ", ", nrow(data), " rows")
# Figure S14 (FASTGA .1aln) stays on the edit-distance table: ALNtoPAF is unit-cost only
data_edit <- read_tsv(file.path(data_dir, "simulated-data", "benchmark.results.edit.tsv"), show_col_types = FALSE)

# Byte-size axis labels: adaptive SI unit with one decimal, but drop a trailing ".0"
# (e.g. "1.0 MB" -> "1 MB", "500.0 kB" -> "500 kB"). This avoids ggplot's default
# whole-unit rounding, which repeated labels like "1 MB"/"2 MB" on narrow ranges.
bytes_lab <- function(x) sub("\\.0 ", " ", label_bytes(units = "auto_si", accuracy = 0.1)(x))

# Common theme (matching compression_ratios figure)
common_theme <- theme_bw(base_size = 15) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 13),
    axis.text.x = element_text(size = 13),
    axis.text.y = element_text(size = 13),
    axis.title = element_text(size = 15, face = "bold"),
    strip.text = element_text(size = 15, face = "bold"),
    plot.title = element_text(size = 15, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 14, hjust = 0.5),
    panel.grid.minor = element_blank(),
    legend.key.size = unit(0.5, "cm"),
    legend.margin = margin(t = -5, unit = "pt")
  )

# =============================================================================
# Figure S3: Effect of δ parameter on compression ratio
# =============================================================================

# Parameter sweeps: EB-TP/DB-TP vary the threshold (delta, b); FL-TP varies the
# trace spacing l. The value sets differ, so the two are given SEPARATE fill
# scales (and legends) via ggnewscale
library(ggnewscale)

delta_levels  <- c(32, 64, 128, 256, 512, 1024)     # EB-TP (delta), DB-TP (b)
fastga_levels <- c(100, 200, 300, 500, 1000, 2000)  # FL-TP (trace spacing l)
threshold_cols <- setNames(c("#9ecae1", "#4292c6", "#08519c",
                             "#253494", "#6a017a", "#2d004b"), as.character(delta_levels))
length_cols    <- setNames(c("#fdd0a2", "#fdae6b", "#fd8d3c",
                             "#f16913", "#d94801", "#7f2704"), as.character(fastga_levels))

df_delta <- data %>%
  filter(memory_mode == sim_mode) %>%
  filter((tp_type == "standard" & mc %in% delta_levels) |
         (tp_type == "fastga"   & mc %in% fastga_levels) |
         (tp_type == "fastga-no-diff" & mc %in% fastga_levels)) %>%
  filter(e %in% c(0.001, 0.01, 0.05, 0.10, 0.20)) %>%
  mutate(
    ratio_tpa = size_tpa_bytes / size_cigar_bytes,
    method = factor(
      case_when(
        tp_type == "fastga" ~ "FL-TP",
        tp_type == "fastga-no-diff" ~ "FL-TP nd",
        cm == "edit-distance" ~ "EB-TP",
        cm == "diagonal-distance" ~ "DB-TP"
      ),
      levels = c("FL-TP", "FL-TP nd", "EB-TP", "DB-TP")
    ),
    length_label = factor(
      case_when(
        l == 100 ~ "100 bp",
        l == 1000 ~ "1 Kbp",
        l == 10000 ~ "10 Kbp",
        l == 100000 ~ "100 Kbp"
      ),
      levels = c("100 bp", "1 Kbp", "10 Kbp", "100 Kbp")
    ),
    error_label = factor(paste0(e * 100, "%"), levels = c("0.1%", "1%", "5%", "10%", "20%")),
    threshold_label = factor(as.character(mc), levels = as.character(delta_levels)),
    spacing_label   = factor(as.character(mc), levels = as.character(fastga_levels))
  )

df_fltp <- df_delta %>% filter(method %in% c("FL-TP", "FL-TP nd"))
df_ebdb <- df_delta %>% filter(!method %in% c("FL-TP", "FL-TP nd"))

p_delta <- ggplot() +
  # FL-TP: trace spacing l -> "Length" legend (orange palette)
  geom_bar(data = df_fltp, aes(x = error_label, y = ratio_tpa, fill = spacing_label),
           stat = "identity", position = position_dodge(width = 0.9), width = 0.78) +
  scale_fill_manual(values = length_cols, name = "Length (l)",
                    guide = guide_legend(order = 1, nrow = 1)) +
  new_scale_fill() +
  # EB-TP / DB-TP: threshold delta, b -> "Threshold" legend (blue-purple palette)
  geom_bar(data = df_ebdb, aes(x = error_label, y = ratio_tpa, fill = threshold_label),
           stat = "identity", position = position_dodge(width = 0.9), width = 0.78) +
  scale_fill_manual(values = threshold_cols, name = "Threshold (t)",
                    guide = guide_legend(order = 2, nrow = 1)) +
  facet_grid2(method ~ length_label, scales = "free_y", independent = "y") +
  # Denser y ticks: ~0.1 on the large-range panels, finer on the small ones
  # (free_y panels range from ~0.08 to ~0.7, so a fixed 0.1 step would leave the
  # smallest panels with a single tick).
  scale_y_continuous(n.breaks = 8, expand = expansion(mult = c(0, 0.05))) +
  labs(
    x = "Error rate",
    y = "Compression ratio"
  ) +
  common_theme +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
        legend.box = "vertical", legend.spacing.y = unit(12, "pt"))

ggsave(file.path(fig_dir, "figS3_delta_effect.pdf"), p_delta, width = 10, height = 8.3, bg = "white")

message("Figure S3 saved: figS3_delta_effect.pdf")

# =============================================================================
# Figure S7: Number of tracepoints comparison
# =============================================================================

df_tp_counts <- data %>%
  filter(memory_mode == sim_mode) %>%
  filter((tp_type == "fastga" & mc == 100) | (tp_type == "standard" & mc == 32)) %>%
  filter(e %in% c(0.001, 0.01, 0.05, 0.10, 0.20)) %>%
  mutate(
    # FL-TP TPA and its no-diff variant share the SAME segmentation, hence the same
    # tracepoint count; they differ only in bytes per tracepoint. A single FL-TP bar
    # stands for both (the caption states the equality) rather than a duplicate bar.
    method = factor(
      case_when(
        tp_type == "fastga" ~ "FL-TP",
        cm == "edit-distance" ~ "EB-TP",
        cm == "diagonal-distance" ~ "DB-TP"
      ),
      levels = c("FL-TP", "EB-TP", "DB-TP")
    ),
    length_label = factor(
      case_when(
        l == 100 ~ "100 bp",
        l == 1000 ~ "1 Kbp",
        l == 10000 ~ "10 Kbp",
        l == 100000 ~ "100 Kbp"
      ),
      levels = c("100 bp", "1 Kbp", "10 Kbp", "100 Kbp")
    ),
    error_label = factor(paste0(e * 100, "%"), levels = c("0.1%", "1%", "5%", "10%", "20%"))
  )

message("Tracepoints per alignment range: ", paste(range(df_tp_counts$num_tracepoints / df_tp_counts$num_input_alignments), collapse = " - "))
stopifnot(all(df_tp_counts$num_input_alignments > 0))
# One plot per length, aligned by patchwork
library(patchwork)
y_label <- function(x) format(x, big.mark = ",", trim = TRUE, drop0trailing = TRUE, scientific = FALSE)
pseudo_y <- scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 0.1, base = 10),
                               breaks = c(0, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000),
                               labels = y_label, expand = expansion(mult = c(0, 0.05)))
linear_y <- scale_y_continuous(breaks = scales::breaks_pretty(), labels = y_label,
                               expand = expansion(mult = c(0, 0.05)))
linear_y_1kbp <- scale_y_continuous(breaks = 0:10, labels = y_label, expand = expansion(mult = c(0, 0.05)))
tp_panel <- function(len, sc, bottom, ytext = 1) {
  d <- df_tp_counts %>% filter(length_label == len)
  stopifnot(nrow(d) == 15)
  p <- ggplot(d, aes(x = error_label, y = num_tracepoints / num_input_alignments, fill = method)) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
    facet_wrap(~ length_label) + sc +
    scale_fill_manual(values = c("FL-TP" = "#7570b3", "EB-TP" = "#d95f02", "DB-TP" = "#377eb8"), name = "Method") +
    labs(x = "Error rate", y = "Tracepoints per alignment") + common_theme +
    theme(axis.text.y = element_text(size = rel(ytext))) + guides(fill = guide_legend(nrow = 1))
  if (!bottom) p <- p + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.x = element_blank())
  p
}
p_tp_counts <- wrap_plots(
  tp_panel("100 bp", linear_y, FALSE), tp_panel("1 Kbp", linear_y_1kbp, FALSE),
  tp_panel("10 Kbp", pseudo_y, TRUE), tp_panel("100 Kbp", pseudo_y, TRUE, ytext = 0.95),
  ncol = 2) +
  plot_layout(guides = "collect", axis_titles = "collect") & theme(legend.position = "bottom")

ggsave(file.path(fig_dir, "figS7_tracepoint_counts.pdf"), p_tp_counts, width = 10, height = 6, bg = "white")

message("Figure S7 saved: figS7_tracepoint_counts.pdf")

# =============================================================================
# Figure S11: Alignment score distributions, raw and length-normalized, by target
# =============================================================================

score_dir <- file.path(data_dir, "real-data")
RAW_LAB <- "|Alignment score|"
PB_LAB  <- "|Alignment score / alignment length|"

# Map PanSN target prefix to species. HPRCv2 is all human-vs-human, coloured "Human".
tgt_species <- function(t) case_when(
  t %in% c("chm13", "grch38", "hg002") ~ "Human",
  t == "mPanTro3" ~ "Chimpanzee",
  t == "mPanPan1" ~ "Bonobo",
  t == "mGorGor1" ~ "Gorilla",
  t == "mPonAbe1" ~ "B. Orangutan",
  t == "mPonPyg2" ~ "S. Orangutan",
  t == "mSymSyn1" ~ "Siamang",
  TRUE ~ NA_character_
)
species_levels <- c("Human", "Chimpanzee", "Bonobo", "Gorilla", "B. Orangutan", "S. Orangutan", "Siamang")
species_colors <- c("Human" = "#E41A1C", "Chimpanzee" = "#377EB8", "Bonobo" = "#4DAF4A",
                    "Gorilla" = "#984EA3", "B. Orangutan" = "#FF7F00",
                    "S. Orangutan" = "#FFD92F", "Siamang" = "#A65628")

# Four histograms: raw |score| and length-normalized |score|/length (per aligned
# base), for HPRCv2 (pooled, all "Human") and T2T apes (by target genome).
sc_hprc_raw <- read_tsv(file.path(score_dir, "hprcv2-25k.input-score-frequency.tsv"), show_col_types = FALSE) %>%
  transmute(neg = -score, frequency, dataset = "HPRCv2", metric = RAW_LAB, species = "Human")
sc_hprc_pb  <- read_tsv(file.path(score_dir, "hprcv2-25k.input-scorePerBase-frequency.tsv"), show_col_types = FALSE) %>%
  transmute(neg = -score_per_base, frequency, dataset = "HPRCv2", metric = PB_LAB, species = "Human")
sc_t2t_raw  <- read_tsv(file.path(score_dir, "t2t-ape-pangenome.input-score-frequency.by-target.tsv"), show_col_types = FALSE) %>%
  transmute(neg = -score, frequency, dataset = "T2T-Primates", metric = RAW_LAB, species = tgt_species(target))
sc_t2t_pb   <- read_tsv(file.path(score_dir, "t2t-ape-pangenome.input-scorePerBase-frequency.by-target.tsv"), show_col_types = FALSE) %>%
  transmute(neg = -score_per_base, frequency, dataset = "T2T-Primates", metric = PB_LAB, species = tgt_species(target))

df_scores <- bind_rows(sc_hprc_raw, sc_hprc_pb, sc_t2t_raw, sc_t2t_pb) %>% filter(neg > 0)

# Log-spaced bins per metric (shared across datasets so x is comparable within each
# column); then stack species within each bin.
df_scores_binned <- df_scores %>%
  group_by(metric) %>%
  group_modify(~{
    edges <- 10 ^ seq(log10(min(.x$neg)), log10(max(.x$neg)), length.out = 81)
    idx <- findInterval(.x$neg, edges, all.inside = TRUE)
    mutate(.x, bin_low = edges[idx], bin_high = edges[idx + 1])
  }) %>%
  ungroup() %>%
  group_by(metric, dataset, bin_low, bin_high, species) %>%
  summarise(frequency = sum(frequency), .groups = "drop") %>%
  mutate(species = factor(species, levels = species_levels)) %>%
  arrange(metric, dataset, bin_low, species) %>%
  group_by(metric, dataset, bin_low, bin_high) %>%
  mutate(ymax = cumsum(frequency), ymin = ymax - frequency) %>%
  ungroup() %>%
  mutate(dataset = factor(dataset, levels = c("HPRCv2", "T2T-Primates")),
         metric  = factor(metric,  levels = c(RAW_LAB, PB_LAB)))

p_scores <- ggplot(df_scores_binned,
                   aes(xmin = bin_low, xmax = bin_high, ymin = ymin, ymax = ymax, fill = species)) +
  geom_rect() +
  ggh4x::facet_grid2(dataset ~ metric, scales = "free", independent = "y") +
  scale_x_log10(breaks = scales::breaks_log(n = 6),
                labels = scales::label_number(scale_cut = scales::cut_short_scale(), drop0trailing = TRUE)) +
  scale_y_continuous(labels = scales::label_number(scale_cut = scales::cut_short_scale()),
                     expand = expansion(mult = c(0, 0.05))) +
  scale_fill_manual(values = species_colors, name = "Target genome") +
  labs(x = NULL, y = "Frequency") +
  common_theme +
  guides(fill = guide_legend(nrow = 1))

ggsave(file.path(fig_dir, "figS11_score_distributions.pdf"), p_scores, width = 12, height = 7, bg = "white")

message("Figure S11 saved: figS11_score_distributions.pdf")

# =============================================================================
# Figure S2: Absolute file sizes (simulated data) — complements main Fig 2
# =============================================================================
library(scales)

df_sizes <- data %>%
  filter(memory_mode == sim_mode) %>%
  filter((tp_type == "fastga" & mc == 100) |
         (tp_type == "fastga-no-diff" & mc == 100) |
         (tp_type == "standard" & mc == 32)) %>%
  filter(e %in% c(0.001, 0.01, 0.05, 0.10, 0.20)) %>%
  mutate(
    bgzip_bytes = size_cigar_bgzip_bytes,
    tpa_bytes   = size_tpa_bytes,
    method = case_when(tp_type == "fastga" ~ "FL-TP",
                       tp_type == "fastga-no-diff" ~ "FL-TP nd",
                       cm == "edit-distance" ~ "EB-TP",
                       cm == "diagonal-distance" ~ "DB-TP"),
    length_label = factor(
      case_when(l == 100 ~ "100 bp", l == 1000 ~ "1 Kbp",
                l == 10000 ~ "10 Kbp", l == 100000 ~ "100 Kbp"),
      levels = c("100 bp", "1 Kbp", "10 Kbp", "100 Kbp")),
    error_label = factor(paste0(e * 100, "%"), levels = c("0.1%", "1%", "5%", "10%", "20%"))
  )

fltp_s <- df_sizes %>% filter(method == "FL-TP") %>%
  select(l, e, length_label, error_label, bgzip_bytes, fltp_cigzip_tpa = tpa_bytes)
fltp_nodiff_s <- df_sizes %>% filter(method == "FL-TP nd") %>%
  select(l, e, length_label, error_label, fltp_nodiff_tpa = tpa_bytes)
ebtp_s <- df_sizes %>% filter(method == "EB-TP") %>%
  select(l, e, length_label, error_label, ebtp_tpa = tpa_bytes)
dbtp_s <- df_sizes %>% filter(method == "DB-TP") %>%
  select(l, e, length_label, error_label, dbtp_tpa = tpa_bytes)

sizes_wide <- fltp_s %>%
  left_join(fltp_nodiff_s, by = c("l", "e", "length_label", "error_label")) %>%
  left_join(ebtp_s, by = c("l", "e", "length_label", "error_label")) %>%
  left_join(dbtp_s, by = c("l", "e", "length_label", "error_label"))

sizes_long <- sizes_wide %>%
  pivot_longer(cols = c(bgzip_bytes, fltp_cigzip_tpa, fltp_nodiff_tpa, ebtp_tpa, dbtp_tpa),
               names_to = "format", values_to = "bytes") %>%
  mutate(format_label = factor(
    case_when(format == "bgzip_bytes" ~ "CG BGZIP",
              format == "fltp_cigzip_tpa" ~ "FL-TP",
              format == "fltp_nodiff_tpa" ~ "FL-TP nd",
              format == "ebtp_tpa" ~ "EB-TP",
              format == "dbtp_tpa" ~ "DB-TP"),
    levels = c("CG BGZIP", "FL-TP", "FL-TP nd", "EB-TP", "DB-TP")))

size_colors <- scale_fill_manual(
  values = c("CG BGZIP" = "#1b9e77", "FL-TP" = "#7570b3", "FL-TP nd" = "#54278f",
             "EB-TP" = "#d95f02", "DB-TP" = "#377eb8"),
  name = "Method"
)

# Row 1 (100 bp, 1 Kb): linear free_y, no break needed
p_sizes_100b <- ggplot(
    filter(sizes_long, length_label == "100 bp"),
    aes(x = error_label, y = bytes, fill = format_label)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  facet_wrap(~ length_label, nrow = 1) +
  size_colors +
  scale_y_continuous(labels = bytes_lab, n.breaks = 6,
                     expand = expansion(mult = c(0, 0.1)), minor_breaks = NULL) +
  labs(x = NULL, y = "File size") +
  common_theme +
  theme(legend.position = "none", axis.text.x = element_blank(),
        axis.ticks.x = element_blank(), axis.title.x = element_blank())

# Row 2 (10 Kb, 100 Kb): broken y-axis, per-panel break value
make_broken_size_panel <- function(df_panel, low_max, high_max,
                                   low_visual_end = 0.6, gap_visual = 0.03) {
  high_visual_start <- low_visual_end + gap_visual
  high_visual_end <- 1.0
  low_scale <- low_visual_end / low_max
  high_scale <- (high_visual_end - high_visual_start) / (high_max - low_max)
  tf <- function(y) ifelse(y <= low_max, y * low_scale,
                           high_visual_start + (y - low_max) * high_scale)

  df_plot <- df_panel %>% mutate(bytes_plot = tf(pmin(bytes, high_max)))

  # include low_max itself so the break value is labelled, and drop any
  # pretty() tick that would sit almost on top of it
  low_ticks  <- pretty(c(0, low_max), n = 4)
  # drop any tick within half a step of the break, so its label cannot collide with the break label
  low_step   <- if (length(low_ticks) > 1) diff(low_ticks)[1] else low_max
  low_ticks  <- low_ticks[low_ticks < low_max - low_step / 2]
  low_ticks  <- c(low_ticks, low_max)
  high_ticks <- pretty(c(low_max, high_max), n = 3); high_ticks <- high_ticks[high_ticks > low_max & high_ticks <= high_max]
  brks   <- c(tf(low_ticks), tf(high_ticks))
  labs_y <- bytes_lab(c(low_ticks, high_ticks))

  ggplot(df_plot, aes(x = error_label, y = bytes_plot, fill = format_label)) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
    annotate("rect", xmin = -Inf, xmax = Inf,
             ymin = low_visual_end, ymax = high_visual_start, fill = "white") +
    geom_hline(yintercept = low_visual_end,   linewidth = 0.4) +
    geom_hline(yintercept = high_visual_start, linewidth = 0.4) +
    facet_wrap(~ length_label, nrow = 1) +
    size_colors +
    scale_y_continuous(breaks = brks, labels = labs_y,
                       expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = "File size") +
    common_theme
}

# Peak values (bytes): 10 Kb ≈ 16 MB; 100 Kb ≈ 150 MB
p_sizes_1k <- make_broken_size_panel(filter(sizes_long, length_label == "1 Kbp"),
                                     low_max = 6.0e5, high_max = 1.8e6) +
  theme(axis.title.y = element_blank(), axis.text.x = element_blank(),
        axis.ticks.x = element_blank(), axis.title.x = element_blank())

# No guides="collect" here: the outer composition collects them, and a nested collect
# would emit a second legend under this row.
p_sizes_row1 <- p_sizes_100b + p_sizes_1k


p_sizes_10k  <- make_broken_size_panel(filter(sizes_long, length_label == "10 Kbp"),
                                       low_max = 1.5e6,  high_max = 1.7e7)
p_sizes_100k <- make_broken_size_panel(filter(sizes_long, length_label == "100 Kbp"),
                                       low_max = 1.1e7, high_max = 1.7e8) +
  theme(axis.title.y = element_blank())

library(patchwork)
p_sizes_row2 <- (p_sizes_10k + p_sizes_100k) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

p_sizes_row2 <- p_sizes_row2 & labs(x = "Error rate")

p_sizes <- p_sizes_row1 / p_sizes_row2 +
  plot_layout(heights = c(0.45, 0.55), guides = "collect") &
  theme(legend.position = "bottom") &
  guides(fill = guide_legend(nrow = 1))   # one row, matching Fig 2 (compression_ratios)

ggsave(file.path(fig_dir, "figS2_absolute_sizes.pdf"), p_sizes, width = 10, height = 6, bg = "white")
message("Figure S2 saved: figS2_absolute_sizes.pdf")

# =============================================================================
# Figure S14: FL-TP implementation/format comparison (cigzip TPA vs FASTGA .1aln)
# Both share the SAME FL-TP segmentation (trace spacing 100); they differ only in
# the storage format and the reconstruction tool (cigzip, Rust, TPA vs FASTGA, C,
# .1aln), with and without per-segment diffs. This isolates the implementation
# cost (apples-to-apples on segmentation), kept out of the main method comparison.
# =============================================================================
# Order pairs each cigzip TPA bar next to its FASTGA .1aln counterpart for the same
# setting (diff pair, then no-diff pair). Colour by implementation: purple = TPA
# (cigzip), orange = 1aln (FASTGA); darker = with diffs, lighter = no-diff.
impl_levels <- c("FL-TP TPA", "FL-TP 1aln", "FL-TP TPA nd", "FL-TP 1aln nd")
impl_colors <- c("FL-TP TPA"    = "#762a83", "FL-TP 1aln"    = "#d95f02",
                 "FL-TP TPA nd" = "#c2a5cf", "FL-TP 1aln nd" = "#fdae6b")
# Log-scale tick helpers (more ticks on the time/memory panels)
impl_log_major <- as.vector(outer(c(1, 2, 5), 10^(0:5)))
impl_log_minor <- as.vector(outer(1:9, 10^(0:5)))

df_impl <- data_edit %>%
  filter(memory_mode == "high", mc == 100,
         tp_type %in% c("fastga", "fastga-no-diff", "fastga-native", "fastga-native-nodiff")) %>%
  filter(e %in% c(0.001, 0.01, 0.05, 0.10, 0.20)) %>%
  mutate(
    method = factor(case_when(
      tp_type == "fastga"               ~ "FL-TP TPA",
      tp_type == "fastga-no-diff"        ~ "FL-TP TPA nd",
      tp_type == "fastga-native"         ~ "FL-TP 1aln",
      tp_type == "fastga-native-nodiff"  ~ "FL-TP 1aln nd"), levels = impl_levels),
    length_label = factor(case_when(l == 100 ~ "100 bp", l == 1000 ~ "1 Kbp",
                                    l == 10000 ~ "10 Kbp", l == 100000 ~ "100 Kbp"),
                          levels = c("100 bp", "1 Kbp", "10 Kbp", "100 Kbp")),
    error_label = factor(paste0(e * 100, "%"), levels = c("0.1%", "1%", "5%", "10%", "20%")),
    recon_ms   = (decompress_runtime_sec + decode_runtime_sec) * 1000,
    recon_mb   = pmax(decompress_memory_kb, decode_memory_kb) / 1024
  )

# A .1aln carries its random-access index in its own footer, so its file size already
# includes it; TPA keeps the index in a separate .tpa.idx. Add that index to the TPA
# series so the size panel compares like with like.
idx_sim <- read_tsv(file.path(data_dir, "simulated-data", "fltp-tpa-index-sizes.tsv"),
                    show_col_types = FALSE) %>%
  select(l, e, tp_type, idx_bytes)
df_impl <- df_impl %>%
  left_join(idx_sim, by = c("l", "e", "tp_type")) %>%
  mutate(size_bytes = size_tpa_bytes + coalesce(idx_bytes, 0))

impl_theme <- common_theme +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
        panel.grid.minor.y = element_line(colour = "grey92", linewidth = 0.3))

p_impl_size <- ggplot(df_impl, aes(error_label, size_bytes, fill = method)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  facet_wrap(~ length_label, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = impl_colors, name = "Method") +
  scale_y_continuous(labels = bytes_lab, n.breaks = 6,
                     expand = expansion(mult = c(0, 0.1))) +
  labs(x = NULL, y = "File size") + impl_theme +
  theme(legend.position = "none", axis.text.x = element_blank(), axis.ticks.x = element_blank())

p_impl_time <- ggplot(df_impl, aes(error_label, recon_ms, fill = method)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  facet_wrap(~ length_label, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = impl_colors, name = "Method") +
  scale_y_log10(expand = expansion(mult = c(0, 0.05)),
                breaks = impl_log_major, minor_breaks = impl_log_minor,
                labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  labs(x = NULL, y = "Reconstruction time (ms)") + impl_theme +
  theme(legend.position = "none", strip.text = element_blank(),
        axis.text.x = element_blank(), axis.ticks.x = element_blank())

p_impl_mem <- ggplot(df_impl, aes(error_label, recon_mb, fill = method)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  facet_wrap(~ length_label, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = impl_colors, name = "Method") +
  scale_y_log10(expand = expansion(mult = c(0.02, 0.05)),
                breaks = impl_log_major, minor_breaks = impl_log_minor,
                labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  labs(x = "Error rate", y = "Peak memory (MB)") + impl_theme +
  theme(strip.text = element_blank())

p_impl <- (p_impl_size / p_impl_time / p_impl_mem) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom") &
  guides(fill = guide_legend(nrow = 1))

ggsave(file.path(fig_dir, "figS14_fltp_implementation.pdf"), p_impl, width = 10, height = 9, bg = "white")
message("Figure S14 saved: figS14_fltp_implementation.pdf")

message("\nAll supplementary figures (S1, S2, S3, S7, S10) generated successfully!")

# Crop white margins of the paper PDFs
if (system2("bash", c("scripts/plotting/crop-pdf.sh", file.path(fig_dir, c("figS3_delta_effect.pdf", "figS7_tracepoint_counts.pdf", "figS11_score_distributions.pdf", "figS2_absolute_sizes.pdf", "figS14_fltp_implementation.pdf")))) != 0) stop("crop-pdf.sh failed")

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
# Simulation table and its memory mode (paper: gap-affine2p, high)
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

# Common theme
fs <- 1.25   # font scale: text in the included figure close to the text size
common_theme <- theme_bw(base_size = 15 * fs) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 14 * fs, face = "bold"),
    legend.text = element_text(size = 13 * fs),
    axis.text.x = element_text(size = 13 * fs),
    axis.text.y = element_text(size = 13 * fs),
    axis.title = element_text(size = 15 * fs, face = "bold"),
    strip.text = element_text(size = 15 * fs, face = "bold"),
    plot.title = element_text(size = 15 * fs, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 14 * fs, hjust = 0.5),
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

# Every tested value
delta_levels  <- c(16, 32, 48, 64, 80, 96, 112, 128, 256, 512, 1024)         # EB-TP (delta), DB-TP (b)
fastga_levels <- c(100, 200, 300, 400, 500, 1000, 1500, 2000, 2500, 3000)  # FL-TP (trace spacing l)
threshold_cols <- setNames(colorRampPalette(c("#c6dbef", "#4292c6", "#253494", "#2d004b"))(length(delta_levels)), as.character(delta_levels))
length_cols    <- setNames(colorRampPalette(c("#fdd0a2", "#fd8d3c", "#d94801", "#4d1702"))(length(fastga_levels)), as.character(fastga_levels))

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
    error_label = factor(paste0(e * 100), levels = c("0.1", "1", "5", "10", "20")),
    threshold_label = factor(as.character(mc), levels = as.character(delta_levels)),
    spacing_label   = factor(as.character(mc), levels = as.character(fastga_levels))
  )

stopifnot(all(table(df_delta$method) == c(200, 200, 220, 220)))
df_fltp <- df_delta %>% filter(method %in% c("FL-TP", "FL-TP nd"))
df_ebdb <- df_delta %>% filter(!method %in% c("FL-TP", "FL-TP nd"))

p_delta <- ggplot() +
  # FL-TP: trace spacing l -> "Length" legend (orange palette)
  geom_bar(data = df_fltp, aes(x = error_label, y = ratio_tpa, fill = spacing_label),
           stat = "identity", position = position_dodge(width = 0.9), width = 0.78) +
  scale_fill_manual(values = length_cols, name = "Length (l)",
                    guide = guide_legend(order = 1, nrow = 1, label.position = "bottom")) +
  new_scale_fill() +
  # EB-TP / DB-TP: threshold delta, b -> "Threshold" legend (blue-purple palette)
  geom_bar(data = df_ebdb, aes(x = error_label, y = ratio_tpa, fill = threshold_label),
           stat = "identity", position = position_dodge(width = 0.9), width = 0.78) +
  scale_fill_manual(values = threshold_cols, name = "Threshold (t)",
                    guide = guide_legend(order = 2, nrow = 1, label.position = "bottom")) +
  # One row per sequence length, one column per method: the panels of a row share the y-axis
  facet_grid(length_label ~ method, scales = "free_y") +
  scale_y_continuous(n.breaks = 8, expand = expansion(mult = c(0, 0.05))) +
  labs(
    x = "Error rate (%)",
    y = "Compression ratio"
  ) +
  common_theme +
  theme(
        legend.box = "vertical", legend.spacing.y = unit(12, "pt"))

ggsave(file.path(fig_dir, "figS3_delta_effect.pdf"), p_delta, width = 10.5, height = 10, bg = "white")

message("Figure S3 saved: figS3_delta_effect.pdf")

# =============================================================================
# Figure S8: Number of tracepoints comparison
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
linear_y_1kbp <- scale_y_continuous(breaks = seq(0, 10, by = 2), labels = y_label, expand = expansion(mult = c(0, 0.05)))
pseudo_y_100kbp <- scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 0.1, base = 10),
                                      breaks = c(0, 1, 10, 100, 1000),
                                      labels = y_label, expand = expansion(mult = c(0, 0.05)))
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
  tp_panel("10 Kbp", pseudo_y, TRUE), tp_panel("100 Kbp", pseudo_y_100kbp, TRUE),
  ncol = 2) +
  plot_layout(guides = "collect", axis_titles = "collect") & theme(legend.position = "bottom")

ggsave(file.path(fig_dir, "figS8_tracepoint_counts.pdf"), p_tp_counts, width = 10, height = 6, bg = "white")

message("Figure S8 saved: figS8_tracepoint_counts.pdf")

# =============================================================================
# Figure S12: Alignment score distributions, raw and length-normalized, by target
# =============================================================================

score_dir <- file.path(data_dir, "real-data")
RAW_LAB <- "|Alignment score|"
PB_LAB  <- "|Alignment score| / length"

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
  guides(fill = guide_legend(nrow = 2))

ggsave(file.path(fig_dir, "figS12_score_distributions.pdf"), p_scores, width = 11, height = 8, bg = "white")

message("Figure S12 saved: figS12_score_distributions.pdf")

# =============================================================================
# Figure S2: file sizes at every setting (layout of S3), BGZIP-compressed PAF as a green mark per error rate, log y axis
# =============================================================================
library(scales)
bg <- df_delta %>% distinct(length_label, error_label, method, .keep_all = TRUE)
stopifnot(nrow(bg) == 4 * 5 * 4)
p_sizes <- ggplot() +
  geom_col(data = df_fltp, aes(x = error_label, y = size_tpa_bytes, fill = spacing_label), position = position_dodge(width = 0.9), width = 0.78) +
  scale_fill_manual(values = length_cols, name = "Length (l)", guide = guide_legend(order = 1, nrow = 1, label.position = "bottom")) +
  new_scale_fill() +
  geom_col(data = df_ebdb, aes(x = error_label, y = size_tpa_bytes, fill = threshold_label), position = position_dodge(width = 0.9), width = 0.78) +
  scale_fill_manual(values = threshold_cols, name = "Threshold (t)", guide = guide_legend(order = 2, nrow = 1, label.position = "bottom")) +
  geom_errorbar(data = bg, aes(x = error_label, ymin = size_cigar_bgzip_bytes, ymax = size_cigar_bgzip_bytes, linetype = "BGZIP PAF"), width = 0.9, linewidth = 1, colour = "#1b9e77") +
  scale_linetype_manual(values = c(`BGZIP PAF` = "solid"), name = NULL, guide = guide_legend(order = 3, override.aes = list(colour = "#1b9e77"))) +
  facet_grid(length_label ~ method, scales = "free_y") +
  # Bars start below the 50 kB floor; squish keeps them instead of dropping them
  scale_y_log10(labels = label_bytes(units = "auto_si"), limits = c(5e4, NA), oob = squish_infinite, expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Error rate (%)", y = "File size") +
  common_theme +
  theme(legend.box = "vertical", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "pt"), legend.spacing.y = unit(4, "pt"))
ggsave(file.path(fig_dir, "figS2_absolute_sizes.pdf"), p_sizes, width = 10.5, height = 10.5, bg = "white")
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
    error_label = factor(paste0(e * 100), levels = c("0.1", "1", "5", "10", "20")),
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
  theme(
        panel.grid.minor.y = element_line(colour = "grey92", linewidth = 0.3))

p_impl_size <- ggplot(df_impl, aes(error_label, size_bytes, fill = method)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  facet_wrap(~ length_label, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = impl_colors, name = "Method") +
  scale_y_continuous(labels = scales::label_number(scale = 1e-6, drop0trailing = TRUE), n.breaks = 6,
                     expand = expansion(mult = c(0, 0.1))) +
  labs(x = NULL, y = "File size (MB)") + impl_theme +
  theme(legend.position = "none", axis.text.x = element_blank(), axis.ticks.x = element_blank())

p_impl_time <- ggplot(df_impl, aes(error_label, recon_ms, fill = method)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  facet_wrap(~ length_label, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = impl_colors, name = "Method") +
  scale_y_log10(expand = expansion(mult = c(0, 0.05)),
                breaks = impl_log_major, minor_breaks = impl_log_minor,
                labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  labs(x = NULL, y = "Time (ms)") + impl_theme +
  theme(legend.position = "none", strip.text = element_blank(),
        axis.text.x = element_blank(), axis.ticks.x = element_blank())

p_impl_mem <- ggplot(df_impl, aes(error_label, recon_mb, fill = method)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  facet_wrap(~ length_label, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = impl_colors, name = "Method") +
  scale_y_log10(expand = expansion(mult = c(0.02, 0.05)),
                breaks = impl_log_major, minor_breaks = impl_log_minor,
                labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  labs(x = "Error rate (%)", y = "Memory (MB)") + impl_theme +
  theme(strip.text = element_blank())

p_impl <- (p_impl_size / p_impl_time / p_impl_mem) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom") &
  guides(fill = guide_legend(nrow = 1))

ggsave(file.path(fig_dir, "figS14_fltp_implementation.pdf"), p_impl, width = 10, height = 10, bg = "white")
message("Figure S14 saved: figS14_fltp_implementation.pdf")

message("\nSupplementary figures generated")

# Crop white margins of the paper PDFs
if (system2("bash", c("scripts/plotting/crop-pdf.sh", file.path(fig_dir, c("figS3_delta_effect.pdf", "figS8_tracepoint_counts.pdf", "figS12_score_distributions.pdf", "figS2_absolute_sizes.pdf", "figS14_fltp_implementation.pdf")))) != 0) stop("crop-pdf.sh failed")

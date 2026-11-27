#!/usr/bin/env Rscript

library(tidyverse)
library(ggplot2)

# Configuration: set directories via environment variables or use default relative paths
data_dir <- Sys.getenv("TRACEPOINTS_DATA_DIR", unset = "data")
fig_dir <- Sys.getenv("TRACEPOINTS_FIG_DIR", unset = "paper/figures")

# Read data
# Simulation table and its memory mode (paper: gap-affine2p, high)
sim_table <- Sys.getenv("TRACEPOINTS_SIM_TABLE", unset = "benchmark.results.gap-affine2p.tsv")
sim_mode <- Sys.getenv("TRACEPOINTS_SIM_MODE", unset = "high")
data <- read_tsv(file.path(data_dir, "simulated-data", sim_table), show_col_types = FALSE)
message("Simulation table: ", sim_table, ", memory mode ", sim_mode, ", ", nrow(data), " rows")

# Filter for δ=32 (mc=32) and FL-TP trace spacing 100
df <- data %>%
  filter(memory_mode == sim_mode) %>%
  filter((tp_type == "fastga" & mc == 100) |
         (tp_type == "fastga-no-diff" & mc == 100) |
         (tp_type == "standard" & mc == 32))

# Calculate compression ratios (smaller = better compression)
df <- df %>%
  mutate(
    ratio_bgzip = size_cigar_bgzip_bytes / size_cigar_bytes,
    ratio_tpa = size_tpa_bytes / size_cigar_bytes,
    method = case_when(
      tp_type == "fastga" ~ "FL-TP",
      tp_type == "fastga-no-diff" ~ "FL-TP nd",
      cm == "edit-distance" ~ "EB-TP",
      cm == "diagonal-distance" ~ "DB-TP"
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
    error_label = factor(
      paste0(e * 100, "%"),
      levels = c("0.1%", "1%", "5%", "10%", "20%")
    )
  )

# Separate FL-TP data
fltp_data <- df %>%
  filter(method == "FL-TP") %>%
  select(l, e, length_label, error_label, ratio_bgzip, fltp_cigzip_tpa = ratio_tpa)

fltp_nodiff_data <- df %>%
  filter(method == "FL-TP nd") %>%
  select(l, e, length_label, error_label, fltp_nodiff_tpa = ratio_tpa)

# Get EB-TP and DB-TP data
ebtp_data <- df %>%
  filter(method == "EB-TP") %>%
  select(l, e, length_label, error_label, ebtp_tpa = ratio_tpa)

dbtp_data <- df %>%
  filter(method == "DB-TP") %>%
  select(l, e, length_label, error_label, dbtp_tpa = ratio_tpa)

# Join all data
plot_data <- fltp_data %>%
  left_join(fltp_nodiff_data, by = c("l", "e", "length_label", "error_label")) %>%
  left_join(ebtp_data, by = c("l", "e", "length_label", "error_label")) %>%
  left_join(dbtp_data, by = c("l", "e", "length_label", "error_label"))

# Pivot to long format with all 5 methods as bars
plot_long <- plot_data %>%
  pivot_longer(
    cols = c(ratio_bgzip, fltp_cigzip_tpa, fltp_nodiff_tpa, ebtp_tpa, dbtp_tpa),
    names_to = "format",
    values_to = "ratio"
  ) %>%
  mutate(
    format_label = factor(
      case_when(
        format == "ratio_bgzip" ~ "CG BGZIP",
        format == "fltp_cigzip_tpa" ~ "FL-TP",
        format == "fltp_nodiff_tpa" ~ "FL-TP nd",
        format == "ebtp_tpa" ~ "EB-TP",
        format == "dbtp_tpa" ~ "DB-TP"
      ),
      levels = c("CG BGZIP", "FL-TP", "FL-TP nd", "EB-TP", "DB-TP")
    )
  )

# Common theme
common_theme <- theme_bw(base_size = 15) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 13),
    axis.text.x = element_text(size = 13),
    axis.text.y = element_text(size = 13),
    axis.title = element_text(size = 15, face = "bold"),
    strip.text = element_text(size = 15, face = "bold"),
    panel.grid.minor = element_blank(),
    legend.key.size = unit(0.5, "cm"),
    legend.margin = margin(t = -5, unit = "pt")
  )

color_scale <- scale_fill_manual(
  values = c(
    "CG BGZIP" = "#1b9e77",
    "FL-TP" = "#7570b3",
    "FL-TP nd" = "#9e9ac8",
    "EB-TP" = "#d95f02",
    "DB-TP" = "#377eb8"
  ),
  name = "Method"
)

# =============================================================================
# Figure 1: Compression ratios (3 error rates: 0.1%, 1%, 10%)
# =============================================================================

library(grid)
library(gridExtra)

plot_long_3rates <- plot_long %>% filter(error_label %in% c("0.1%", "1%", "10%"))

plot_long_3r_row1 <- plot_long_3rates %>% filter(length_label %in% c("100 bp", "1 Kbp"))
plot_long_3r_row2 <- plot_long_3rates %>% filter(length_label %in% c("10 Kbp", "100 Kbp"))

p_3r_row1 <- ggplot(plot_long_3r_row1, aes(x = error_label, y = ratio, fill = format_label)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  facet_wrap(~ length_label, nrow = 1) +
  color_scale +
  scale_y_continuous(breaks = seq(0, 1.3, by = 0.1), limits = c(0, NA),
                     expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "Compression ratio") +
  common_theme +
  theme(legend.position = "none", axis.text.x = element_blank(), axis.ticks.x = element_blank())

# Pseudo-log y-axis for row 2 (10 Kb, 100 Kb)
# so small tracepoint ratios are legible.
brk_r2 <- c(0, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5)
message("Row 2 ratio range: ", signif(min(plot_long_3r_row2$ratio), 3), " - ", signif(max(plot_long_3r_row2$ratio), 3))
stopifnot(max(plot_long_3r_row2$ratio) <= 0.6)

p_3r_row2 <- ggplot(plot_long_3r_row2, aes(x = error_label, y = ratio, fill = format_label)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  facet_wrap(~ length_label, nrow = 1) +
  color_scale +
  scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 0.001, base = 10),
                     breaks = brk_r2, labels = as.character(brk_r2), limits = c(0, 0.6),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Error rate", y = "Compression ratio") +
  common_theme +
  guides(fill = guide_legend(nrow = 1))

# Stack with patchwork so the two rows' panel regions are aligned and equal
# height (grid.arrange split the height before the legend/x-axis, making the
# top panels taller than the bottom ones).
library(patchwork)
p_comp_3rates <- (p_3r_row1 / p_3r_row2) +
  plot_layout(heights = c(1, 1), guides = "collect") &
  theme(legend.position = "bottom")

ggsave(file.path(fig_dir, "compression_ratios.pdf"), p_comp_3rates, width = 10, height = 6, bg = "white")

message("Figure saved: compression_ratios.pdf")

# =============================================================================
# Supplementary Figures S5 (gap-affine2p) and S6 (edit): reconstruction cost (runtime + memory)
# =============================================================================

library(patchwork)
library(cowplot)

draw_cost <- function(data, out) {
message("Reconstruction cost figure: ", nrow(data), " rows -> ", out)
df_runtime <- data %>%
  filter(memory_mode == sim_mode) %>%
  filter((tp_type == "fastga" & mc == 100) |
         (tp_type == "fastga-no-diff" & mc == 100) |
         (tp_type == "standard" & mc == 32)) %>%
  mutate(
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
    error_label = factor(paste0(e * 100), levels = c("0.1", "1", "5", "10", "20"))
  )
# ORIGINAL is NA at 100 Kbp 10% and 20% (aligning from scratch exceeded the node memory): no bar there
stopifnot(nrow(df_runtime) == 4 * 5 * 4, !any(is.na(df_runtime$error_label)))

method_levels <- c("ORIGINAL", "CG BGZIP", "FL-TP", "FL-TP nd", "EB-TP", "DB-TP")
# Legend display labels carry the stored file format (TPA vs FASTGA .1aln)
method_display <- c("ORIGINAL", "CG BGZIP", "FL-TP", "FL-TP nd", "EB-TP", "DB-TP")

# Prepare runtime data for ORIGINAL (original alignment computation) - use FL-TP rows as reference
df_align_runtime <- df_runtime %>%
  filter(method == "FL-TP") %>%
  mutate(method = factor("ORIGINAL", levels = method_levels)) %>%
  select(l, e, method, length_label, error_label, runtime = align_runtime_sec)

# Prepare runtime data for CG BGZIP (bgzip decompression) - use FL-TP rows as reference
df_bgzip_runtime <- df_runtime %>%
  filter(method == "FL-TP") %>%
  mutate(method = factor("CG BGZIP", levels = method_levels)) %>%
  select(l, e, method, length_label, error_label, runtime = bgzip_decompress_runtime_sec)

# Prepare runtime data: TPA -> PAF = decompress + decode (cigzip FL-TP)
df_fltp_runtime <- df_runtime %>%
  filter(method == "FL-TP") %>%
  mutate(runtime = decompress_runtime_sec + decode_runtime_sec) %>%
  select(l, e, method, length_label, error_label, runtime)

# FASTGA native FL-TP: no separate compress/decompress stage, decode (ALNtoPAF -x) only
df_fltp_nodiff_runtime <- df_runtime %>%
  filter(method == "FL-TP nd") %>%
  mutate(runtime = decompress_runtime_sec + decode_runtime_sec) %>%
  select(l, e, method, length_label, error_label, runtime)

df_ebdb_runtime <- df_runtime %>%
  filter(method %in% c("EB-TP", "DB-TP")) %>%
  mutate(runtime = decompress_runtime_sec + decode_runtime_sec) %>%
  select(l, e, method, length_label, error_label, runtime)

df_combined_runtime <- bind_rows(df_align_runtime, df_bgzip_runtime, df_fltp_runtime,
                                 df_fltp_nodiff_runtime, df_ebdb_runtime) %>%
  mutate(method = factor(method, levels = method_levels, labels = method_display))

# Prepare memory data for ORIGINAL
df_align_memory <- df_runtime %>%
  filter(method == "FL-TP") %>%
  mutate(method = factor("ORIGINAL", levels = method_levels)) %>%
  select(l, e, method, length_label, error_label, memory_kb = align_memory_kb) %>%
  mutate(memory_mb = memory_kb / 1024)

# Prepare memory data for CG BGZIP
df_bgzip_memory <- df_runtime %>%
  filter(method == "FL-TP") %>%
  mutate(method = factor("CG BGZIP", levels = method_levels)) %>%
  select(l, e, method, length_label, error_label, memory_kb = bgzip_decompress_memory_kb) %>%
  mutate(memory_mb = memory_kb / 1024)

# Prepare memory data: TPA -> PAF = max(decompress, decode) for peak memory (cigzip FL-TP)
df_fltp_memory <- df_runtime %>%
  filter(method == "FL-TP") %>%
  mutate(memory_kb = pmax(decompress_memory_kb, decode_memory_kb)) %>%
  select(l, e, method, length_label, error_label, memory_kb) %>%
  mutate(memory_mb = memory_kb / 1024)

df_fltp_nodiff_memory <- df_runtime %>%
  filter(method == "FL-TP nd") %>%
  mutate(memory_kb = pmax(decompress_memory_kb, decode_memory_kb)) %>%
  select(l, e, method, length_label, error_label, memory_kb) %>%
  mutate(memory_mb = memory_kb / 1024)

df_ebdb_memory <- df_runtime %>%
  filter(method %in% c("EB-TP", "DB-TP")) %>%
  mutate(memory_kb = pmax(decompress_memory_kb, decode_memory_kb)) %>%
  select(l, e, method, length_label, error_label, memory_kb) %>%
  mutate(memory_mb = memory_kb / 1024)

df_combined_memory <- bind_rows(df_align_memory, df_bgzip_memory, df_fltp_memory,
                                df_fltp_nodiff_memory, df_ebdb_memory) %>%
  mutate(method = factor(method, levels = method_levels, labels = method_display))

method_colors_5 <- c("ORIGINAL" = "#e41a1c", "CG BGZIP" = "#1b9e77",
                      "FL-TP" = "#7570b3", "FL-TP nd" = "#9e9ac8",
                      "EB-TP" = "#d95f02", "DB-TP" = "#377eb8")

# --- Supplementary Figures S5 and S6: log-scale time in milliseconds ---
# Reviewer requested log time axes; ms keeps all values >1 so log bars grow upward.
log_ticks_major <- as.vector(outer(c(1, 3), 10^(0:6)))
log_ticks_minor <- as.vector(outer(c(2, 5), 10^(0:6)))

df_runtime_ms <- df_combined_runtime %>% mutate(runtime_ms = runtime * 1000)

p_dc_runtime_log <- ggplot(df_runtime_ms, aes(x = error_label, y = runtime_ms, fill = method)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  facet_wrap(~ length_label, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = method_colors_5, name = "Method") +
  scale_y_log10(expand = expansion(mult = c(0, 0.05)),
                breaks = log_ticks_major, minor_breaks = log_ticks_minor,
                labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  labs(x = NULL, y = "Time (ms)") +
  common_theme +
  theme(legend.position = "none", axis.text.x = element_blank(), axis.ticks.x = element_blank())

p_dc_memory_log <- ggplot(df_combined_memory, aes(x = error_label, y = memory_mb, fill = method)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  facet_wrap(~ length_label, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = method_colors_5, name = "Method") +
  scale_y_log10(expand = expansion(mult = c(0.02, 0.05)),
                breaks = log_ticks_major, minor_breaks = log_ticks_minor,
                labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  labs(x = "Error rate (%)", y = "Peak memory (MB)") +
  common_theme +
  theme(strip.text = element_blank()) +
  guides(fill = guide_legend(nrow = 1))

# Stack with patchwork so runtime and memory panels are aligned and equal height.
# Apply the legend spec via `&` so both plots carry an identical guide and
# patchwork collects them into a single legend.
p_decoding_cost_log <- (p_dc_runtime_log / p_dc_memory_log) +
  plot_layout(heights = c(1, 1), guides = "collect") &
  theme(legend.position = "bottom") &
  guides(fill = guide_legend(nrow = 1))

ggsave(file.path(fig_dir, out), p_decoding_cost_log, width = 10, height = 6, bg = "white")
message("Figure saved: ", out)
}
draw_cost(data, "figS5_decoding_cost.pdf")
data_edit <- read_tsv(file.path(data_dir, "simulated-data", "benchmark.results.edit.tsv"), show_col_types = FALSE)
draw_cost(data_edit, "figS6_decoding_cost_edit.pdf")

# Crop white margins of the paper PDFs
if (system2("bash", c("scripts/plotting/crop-pdf.sh", file.path(fig_dir, c("compression_ratios.pdf", "figS5_decoding_cost.pdf", "figS6_decoding_cost_edit.pdf")))) != 0) stop("crop-pdf.sh failed")

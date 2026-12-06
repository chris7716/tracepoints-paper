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

# Common theme
fs <- 1.4   # font scale: text in the included figure close to the text size
common_theme <- theme_bw(base_size = 15 * fs) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 14 * fs, face = "bold"),
    legend.text = element_text(size = 13 * fs),
    axis.text.x = element_text(size = 13 * fs),
    axis.text.y = element_text(size = 13 * fs),
    axis.title = element_text(size = 15 * fs, face = "bold"),
    strip.text = element_text(size = 15 * fs, face = "bold"),
    panel.grid.minor = element_blank(),
    legend.key.size = unit(0.5, "cm"),
    legend.margin = margin(t = -5, unit = "pt")
  )

# =============================================================================
# Supplementary Figures S6 (gap-affine2p) and S7 (edit): reconstruction cost (runtime + memory)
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

method_levels <- c("ORIGINAL", "BGZIP PAF", "FL-TP", "FL-TP nd", "EB-TP", "DB-TP")
# Legend display labels carry the stored file format (TPA vs FASTGA .1aln)
method_display <- c("ORIGINAL", "BGZIP PAF", "FL-TP", "FL-TP nd", "EB-TP", "DB-TP")

# Prepare runtime data for ORIGINAL (original alignment computation) - use FL-TP rows as reference
df_align_runtime <- df_runtime %>%
  filter(method == "FL-TP") %>%
  mutate(method = factor("ORIGINAL", levels = method_levels)) %>%
  select(l, e, method, length_label, error_label, runtime = align_runtime_sec)

# Prepare runtime data for BGZIP PAF (bgzip decompression) - use FL-TP rows as reference
df_bgzip_runtime <- df_runtime %>%
  filter(method == "FL-TP") %>%
  mutate(method = factor("BGZIP PAF", levels = method_levels)) %>%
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

# Prepare memory data for BGZIP PAF
df_bgzip_memory <- df_runtime %>%
  filter(method == "FL-TP") %>%
  mutate(method = factor("BGZIP PAF", levels = method_levels)) %>%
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

method_colors_5 <- c("ORIGINAL" = "#e41a1c", "BGZIP PAF" = "#1b9e77",
                      "FL-TP" = "#7570b3", "FL-TP nd" = "#9e9ac8",
                      "EB-TP" = "#d95f02", "DB-TP" = "#377eb8")

# --- Supplementary Figures S6 and S7: log-scale time in milliseconds ---
# Log time axes; ms keeps all values >1 so log bars grow upward. Ticks 1-3 per decade, or one per decade on panels over 4 decades.
log_ticks_major <- function(l) if (log10(l[2] / l[1]) > 4) 10^(0:6) else as.vector(outer(c(1, 3), 10^(0:6)))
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
  guides(fill = guide_legend(nrow = 2))

# Stack with patchwork so runtime and memory panels are aligned and equal height.
# Apply the legend spec via `&` so both plots carry an identical guide and
# patchwork collects them into a single legend.
p_decoding_cost_log <- (p_dc_runtime_log / p_dc_memory_log) +
  plot_layout(heights = c(1, 1), guides = "collect") &
  theme(legend.position = "bottom") &
  guides(fill = guide_legend(nrow = 2))

ggsave(file.path(fig_dir, out), p_decoding_cost_log, width = 11, height = 7.5, bg = "white")
message("Figure saved: ", out)
}
draw_cost(data, "figS6_decoding_cost.pdf")
data_edit <- read_tsv(file.path(data_dir, "simulated-data", "benchmark.results.edit.tsv"), show_col_types = FALSE)
draw_cost(data_edit, "figS7_decoding_cost_edit.pdf")

# Crop white margins of the paper PDFs
if (system2("bash", c("scripts/plotting/crop-pdf.sh", file.path(fig_dir, c("figS6_decoding_cost.pdf", "figS7_decoding_cost_edit.pdf")))) != 0) stop("crop-pdf.sh failed")

#!/usr/bin/env Rscript

# Space-time tradeoff figure:
#   x = stored file size (bytes, log), y = reconstruction time (stored format -> PAF),
#   one connected line per tracepoint method across its parameter sweep
#   (FL-TP spacing l, EB-TP delta, DB-TP b), faceted by sequence length x error rate.
#   No BGZIP baseline, so each panel spans the tracepoint range. FASTGA .1aln (l=100, edit table only) is a single
#   point per panel, left out of the four-panel main-text version. Log y-axis with at least four ticks per panel.
#   A four-panel version (10 and 100 Kbp at 1% and 10%) is Figure 2 of the main text.
#
# Input:  data/simulated-data/$TRACEPOINTS_SIM_TABLE (default benchmark.results.gap-affine2p.tsv)
# Output: paper/figures/figS4_space_time_tradeoff.pdf (dual affine-gap), figS5_space_time_tradeoff_edit.pdf (edit distance),
#         paper/figures/space_time_tradeoff.pdf (Figure 2: dual affine-gap, four panels)
# Deps:   tidyverse, ggplot2, scales, ggrepel, ggh4x

suppressPackageStartupMessages({
  library(tidyverse)
  library(scales)
  library(ggrepel)
  library(ggh4x)
})

data_dir <- Sys.getenv("TRACEPOINTS_DATA_DIR", unset = "data")
fig_dir  <- Sys.getenv("TRACEPOINTS_FIG_DIR", unset = "paper/figures")

# Simulation table and its memory mode (paper: gap-affine2p, high); the edit table gives the edit-distance figure
sim_table <- Sys.getenv("TRACEPOINTS_SIM_TABLE", unset = "benchmark.results.gap-affine2p.tsv")
sim_mode <- Sys.getenv("TRACEPOINTS_SIM_MODE", unset = "high")
tsv <- file.path(data_dir, "simulated-data", sim_table)
if (!file.exists(tsv)) {
  stop("Simulated TSV not found: ", tsv,
       "\nRun the simulated-data benchmark block in code.md first.")
}
message("Reading: ", tsv)
data <- read_tsv(tsv, show_col_types = FALSE)

# Colors/shapes match the other paper figures.
lev  <- c("FL-TP TPA", "FL-TP TPA nd", "FL-TP 1aln", "FL-TP 1aln nd", "EB-TP TPA", "DB-TP TPA")
cols <- c("FL-TP TPA" = "#7570b3", "FL-TP TPA nd" = "#54278f", "FL-TP 1aln" = "#9e9ac8", "FL-TP 1aln nd" = "#bcbddc",
          "EB-TP TPA" = "#d95f02", "DB-TP TPA" = "#377eb8")
shp  <- c("FL-TP TPA" = 15, "FL-TP TPA nd" = 0, "FL-TP 1aln" = 17, "FL-TP 1aln nd" = 2, "EB-TP TPA" = 16, "DB-TP TPA" = 16)

mk_labels <- function(d) d %>% mutate(
  length_label = factor(case_when(
    l == 100 ~ "100 bp", l == 1000 ~ "1 Kbp",
    l == 10000 ~ "10 Kbp", l == 100000 ~ "100 Kbp"),
    levels = c("100 bp", "1 Kbp", "10 Kbp", "100 Kbp")),
  error_label = factor(paste0(e * 100, "%"),
                       levels = c("0.1%", "1%", "5%", "10%", "20%")))

# Tracepoint parameter sweeps (l 100-3000, delta/b 16-1024). recon_time = stored-format -> PAF (decompress + decode).
# y ticks: at least four per panel; a narrow range (under 3x) gets linear steps, a wide one 1-2-3-5 per decade
ybrk <- function(l) { if (l[2] / l[1] < 3) return(pretty(l, n = 4)); m <- if (l[2] / l[1] < 10) c(1, 1.5, 2, 3, 4, 5, 7) else c(1, 2, 3, 5)
  b <- as.vector(outer(m, 10^(-2:3))); b[b >= l[1] & b <= l[2]] }
# x ticks (bytes): at most three, 1-2-5 per decade, adding 3 and 7 on narrow ranges; short SI labels (500k, 1M)
xbrk <- function(l) { for (m in list(c(1, 2, 5), c(1, 2, 3, 5, 7), c(1, 1.5, 2, 3, 4, 5, 6, 7, 8, 9))) {
  b <- as.vector(outer(m, 10^(2:9))); b <- b[b >= l[1] & b <= l[2]]
  if (length(b) >= 3) return(b[seq(1, length(b), by = ceiling(length(b) / 3))]) }; b <- pretty(l, n = 3); b <- b[b >= l[1] & b <= l[2]]; b[seq(1, length(b), by = ceiling(length(b) / 3))] }
xlab <- scales::label_number(scale_cut = scales::cut_si(""), drop0trailing = TRUE)
draw_tradeoff <- function(data, out, w = 14, h = 19, base = 22, keep = function(d) d, dir = fig_dir, aln1 = TRUE, xflat = FALSE, lrow = 2) {
message("Trade-off figure: ", nrow(data), " rows -> ", out)
tp <- data %>%
  filter(decompress_correct == TRUE | decompress_correct == "true") %>%
  filter(!(tp_type %in% c("fastga-native", "fastga-native-nodiff"))) %>%
  mutate(method = case_when(
           tp_type == "fastga"         ~ "FL-TP TPA",
           tp_type == "fastga-no-diff" ~ "FL-TP TPA nd",
           cm == "edit-distance"       ~ "EB-TP TPA",
           cm == "diagonal-distance"   ~ "DB-TP TPA"),
         size = size_tpa_bytes,
         time = decompress_runtime_sec + decode_runtime_sec) %>%
  mk_labels() %>% arrange(method, mc) %>%
  transmute(l, e, length_label, error_label, method, mc, size, time, kind = "sweep")

aln <- data %>% filter(tp_type %in% c("fastga-native", "fastga-native-nodiff")) %>%
  mutate(method = if_else(tp_type == "fastga-native", "FL-TP 1aln", "FL-TP 1aln nd"),
         size = size_tpa_bytes, time = decompress_runtime_sec + decode_runtime_sec) %>%
  mk_labels() %>% transmute(l, e, length_label, error_label, method, mc, size, time, kind = "single")
allpts  <- keep(bind_rows(tp, if (aln1) aln)) %>% mutate(method = factor(method, levels = lev))
# Guard: an unmapped tp_type would render as an unlabelled grey point
stopifnot(!any(is.na(allpts$method)))
sweep   <- filter(allpts, kind == "sweep")
# Label only the two ends of each sweep. Labelling every
# parameter value drowns the short-length panels, where all settings land on nearly the same
# (size, time) and ggrepel throws twenty labels outward on long leader lines.
labeled <- allpts %>% filter(!is.na(mc)) %>%
  group_by(length_label, error_label, method) %>%
  filter(kind == "single" | mc == min(mc) | mc == max(mc)) %>%
  ungroup()

p <- ggplot(allpts, aes(x = size, y = time, color = method, shape = method)) +
  geom_line(data = sweep, aes(group = method), linewidth = 0.5, alpha = 0.8) +
  geom_point(size = base / 7) +
  ggrepel::geom_text_repel(data = labeled, aes(label = mc), size = base / 4.5, show.legend = FALSE,
                           min.segment.length = 0, segment.size = 0.2, segment.alpha = 0.4,
                           box.padding = 0.45, point.padding = 0.25,
                           force = 4, force_pull = 0.4,
                           max.overlaps = Inf, max.iter = 100000, max.time = 3, seed = 42) +
  ggh4x::facet_grid2(error_label ~ length_label, scales = "free", independent = "all") +
  scale_x_log10(breaks = xbrk, labels = xlab) +
  scale_y_log10(breaks = ybrk, labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE, trim = TRUE)) +
  scale_color_manual(values = cols, name = "Method", limits = intersect(lev, as.character(allpts$method)), labels = function(x) if (aln1) x else sub(" TPA", "", x)) +
  scale_shape_manual(values = shp, name = "Method", limits = intersect(lev, as.character(allpts$method)), labels = function(x) if (aln1) x else sub(" TPA", "", x)) +
  labs(x = "File size (bytes)", y = "Reconstruction time (sec)") +
  guides(color = guide_legend(nrow = lrow), shape = guide_legend(nrow = lrow)) +
  theme_bw(base_size = base) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    axis.title = element_text(face = "bold"),
    legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "pt"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text()
  )

dir.create(dir, showWarnings = FALSE, recursive = TRUE)
ggsave(file.path(dir, out), p, width = w, height = h, bg = "white")
message("Figure saved: ", file.path(dir, out))
if (system2("bash", c("scripts/plotting/crop-pdf.sh", file.path(dir, out))) != 0) stop("crop-pdf.sh failed")
}
draw_tradeoff(data, "figS4_space_time_tradeoff.pdf")
draw_tradeoff(read_tsv(file.path(data_dir, "simulated-data", "benchmark.results.edit.tsv"), show_col_types = FALSE), "figS5_space_time_tradeoff_edit.pdf")
four <- function(d) filter(d, l %in% c(10000, 100000), abs(e - 0.01) < 1e-9 | abs(e - 0.10) < 1e-9)
draw_tradeoff(data, "space_time_tradeoff.pdf", w = 8, h = 6.5, base = 21, keep = four, aln1 = FALSE, xflat = TRUE, lrow = 1)

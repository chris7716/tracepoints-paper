#!/usr/bin/env Rscript

# Shows how reconstruction (TPA -> PAF) time splits into its two
# stages for each case: decompression (reading/decoding the tracepoint streams) and
# re-alignment (per-segment WFA to rebuild the CIGAR). Stacked bars, default params
# (FL-TP l=100, EB-TP delta=32, DB-TP b=32), faceted method x sequence length.
#
# Input:  data/simulated-data/$TRACEPOINTS_SIM_TABLE (default benchmark.results.gap-affine2p.tsv)
# Output: paper/figures/figS9_reconstruction_breakdown.pdf
# Deps:   tidyverse, ggh4x

suppressPackageStartupMessages({ library(tidyverse); library(ggh4x) })

data_dir <- Sys.getenv("TRACEPOINTS_DATA_DIR", unset = "data")
fig_dir  <- Sys.getenv("TRACEPOINTS_FIG_DIR", unset = "paper/figures")
# Simulation table and its memory mode (paper: gap-affine2p, high)
sim_table <- Sys.getenv("TRACEPOINTS_SIM_TABLE", unset = "benchmark.results.gap-affine2p.tsv")
sim_mode <- Sys.getenv("TRACEPOINTS_SIM_MODE", unset = "high")
data <- read_tsv(file.path(data_dir, "simulated-data", sim_table), show_col_types = FALSE)
message("Simulation table: ", sim_table, ", memory mode ", sim_mode, ", ", nrow(data), " rows")

mk <- function(d) d %>% mutate(
  length_label = factor(case_when(l==100~"100 bp", l==1000~"1 Kbp", l==10000~"10 Kbp", l==100000~"100 Kbp"),
                        levels = c("100 bp","1 Kbp","10 Kbp","100 Kbp")),
  error_label = factor(paste0(e*100,"%"), levels = c("0.1%","1%","5%","10%","20%")))

# Re-alignment time = decode (FL-TP) / banded heuristic decode (EB-TP, DB-TP), matching
# the reconstruction reported in Figure 3.
df <- data %>% filter(memory_mode == sim_mode) %>%
  filter((tp_type == "fastga" & mc == 100) | (tp_type == "fastga-no-diff" & mc == 100) | (tp_type == "standard" & mc == 32)) %>%
  mutate(method = factor(case_when(tp_type == "fastga" ~ "FL-TP TPA",
                                   tp_type == "fastga-no-diff" ~ "FL-TP TPA nd",
                                   cm == "edit-distance" ~ "EB-TP TPA",
                                   cm == "diagonal-distance" ~ "DB-TP TPA"),
                         levels = c("FL-TP TPA","FL-TP TPA nd","EB-TP TPA","DB-TP TPA")),
         Decompression  = decompress_runtime_sec,
         # Single banded decode for every method (FL-TP no-diff falls back to exact WFA internally).
         `Re-alignment` = decode_runtime_sec) %>%
  mk()

long <- df %>% select(method, length_label, error_label, Decompression, `Re-alignment`) %>%
  pivot_longer(c(Decompression, `Re-alignment`), names_to = "stage", values_to = "t") %>%
  mutate(stage = factor(stage, levels = c("Re-alignment","Decompression")))

p <- ggplot(long, aes(error_label, t, fill = stage)) +
  geom_col(width = 0.7) +
  ggh4x::facet_grid2(method ~ length_label, scales = "free_y", independent = "y") +
  scale_fill_manual(values = c("Decompression" = "#bdbdbd", "Re-alignment" = "#4575b4"),
                    name = NULL, breaks = c("Decompression","Re-alignment")) +
  labs(x = "Error rate", y = "Reconstruction time (sec)") +
  theme_bw(base_size = 18) +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold"), strip.text.y = element_text(face = "bold", size = rel(0.75)),
        panel.grid.minor = element_blank(),
        axis.text.x = element_text(size = rel(0.8)))

dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
ggsave(file.path(fig_dir, "figS9_reconstruction_breakdown.pdf"), p, width = 11, height = 7.5, bg = "white")
message("Figure saved: ", file.path(fig_dir, "figS9_reconstruction_breakdown.pdf"))

# Crop white margins of the paper PDFs
if (system2("bash", c("scripts/plotting/crop-pdf.sh", file.path(fig_dir, "figS9_reconstruction_breakdown.pdf"))) != 0) stop("crop-pdf.sh failed")

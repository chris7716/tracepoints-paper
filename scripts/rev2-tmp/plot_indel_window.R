#!/usr/bin/env Rscript
# Simulated vs real alignments, from the exact counts of indel_window_stats.py (one TSV per input: input, kind, value, count).
# A: cumulative share of indel bases in indels up to a given length (every input one line).
# B: cumulative share of 100 bp windows with up to a given number of edit bases (every input one line).
# Table: per input and group, mean and standard deviation of edit bases per 100 bp window, share of windows without edits, share of
# edit bases in the 1% of windows with most edits, share of indel bases in indels >= 50 bp.
# Usage: plot_indel_window.R <dir with *.tsv> <out prefix>
suppressPackageStartupMessages({ library(tidyverse); library(patchwork) })
a <- commandArgs(TRUE)
d <- list.files(a[1], "\\.tsv$", full.names = TRUE) %>% map_dfr(~ read_tsv(.x, col_names = c("input", "kind", "value", "count"), col_types = "ccdd"))
grp <- function(x) case_when(startsWith(x, "sim_gap_") ~ paste0("Simulated ", c("0001" = "0.1", "001" = "1", "005" = "5", "010" = "10", "020" = "20")[sub("sim_gap_", "", x)], "%"),
                             startsWith(x, "hum_") ~ "Human", startsWith(x, "pri_") ~ "Primates", TRUE ~ NA_character_)
d <- d %>% mutate(group = grp(input)) %>% filter(!is.na(group))   # edit-distance sims have the same structure as the gap sims and are left out
lev <- c(paste0("Simulated ", c("0.1", "1", "5", "10", "20"), "%"), "Primates", "Human")
cols <- setNames(c("#c6dbef", "#9ecae1", "#6baed6", "#3182bd", "#08519c", "#eb6834", "#eda100"), lev)
d$group <- factor(d$group, lev)
message("inputs per group: ", paste(names(table(distinct(d, input, group)$group)), table(distinct(d, input, group)$group), collapse = ", "))
L <- d %>% filter(kind == "len") %>% group_by(input, group) %>% arrange(value) %>% mutate(share = cumsum(value * count) / sum(value * count)) %>% ungroup()
W <- d %>% filter(kind == "win_bases") %>% group_by(input, group) %>% arrange(value) %>% mutate(share = cumsum(count) / sum(count)) %>% ungroup()
th <- theme_bw(base_size = 13) + theme(legend.position = "bottom", panel.grid.minor = element_blank())
pA <- ggplot(L, aes(value, share, colour = group, group = input)) + geom_step(linewidth = 0.4) + scale_x_log10(labels = scales::label_number(big.mark = ",")) +
  scale_y_continuous(labels = scales::percent) + scale_colour_manual(values = cols, name = NULL) + geom_vline(xintercept = 50, linetype = "dashed") +
  labs(x = "Indel length (bp)", y = "Share of indel bases in indels\nup to this length", tag = "A") + th
pB <- ggplot(W, aes(value + 1, share, colour = group, group = input)) + geom_step(linewidth = 0.4) + scale_x_log10(breaks = c(1, 2, 3, 6, 11, 21, 51, 101, 1001, 10001), labels = function(x) x - 1) +
  scale_y_continuous(labels = scales::percent) + scale_colour_manual(values = cols, name = NULL) +
  labs(x = "Edit bases in a 100 bp window", y = "Share of windows with\nup to this many edit bases", tag = "B") + th
ggsave(paste0(a[2], ".pdf"), (pA | pB) + plot_layout(guides = "collect") & theme(legend.position = "bottom"), width = 12, height = 5.5)
top1 <- function(v, n) { o <- order(-v); v <- v[o]; n <- n[o]; k <- 0.01 * sum(n); c <- cumsum(n); take <- pmin(n, pmax(0, k - (c - n))); sum(v * take) / sum(v * n) }
T <- d %>% filter(kind == "win_bases") %>% group_by(input, group) %>%
  summarise(windows = sum(count), mean = sum(value * count) / windows, sd = sqrt(sum(count * (value - mean)^2) / windows), zero = 100 * sum(count[value == 0]) / windows,
            top1pct = 100 * top1(value, count), .groups = "drop") %>%
  left_join(d %>% filter(kind == "len") %>% group_by(input) %>% summarise(indel50 = 100 * sum(value * count * (value >= 50)) / sum(value * count)), by = "input")
write_tsv(T %>% mutate(across(where(is.numeric), ~ signif(.x, 4))), paste0(a[2], ".per_input.tsv"))
S <- T %>% group_by(group) %>% summarise(files = n(), across(c(mean, sd, zero, top1pct, indel50), list(min = min, max = max)), .groups = "drop")
write_tsv(S %>% mutate(across(where(is.numeric), ~ signif(.x, 3))), paste0(a[2], ".per_group.tsv"))
print(as.data.frame(S %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))))
message("saved ", a[2], ".pdf")

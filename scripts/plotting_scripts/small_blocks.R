source("theme_tikz.R")

suppressPackageStartupMessages({
    library(tidyverse)
    library(ggplot2)
    library(RColorBrewer)
    library(dotenv)
})

DISPLAY_NAMES <- c(
    "sb_0" = "$\\tau = 0$",
    "sb_1" = "$\\tau = 1$",
    "sb_2" = "$\\tau = 2$",
    "sb_5" = "$\\tau = 5$",
    "sb_10" = "$\\tau = 10$",
    "sb_20" = "$\\tau = 20$",
    "sb_100" = "$\\tau = 100$",
    "sb_inf" = "$\\tau = \\infty$"
)

DISPLAY_NAMES_SHORT <- c(
    "sb_0" = "0",
    "sb_1" = "1",
    "sb_2" = "2",
    "sb_5" = "5",
    "sb_10" = "10",
    "sb_20" = "20",
    "sb_100" = "100",
    "sb_inf" = "$\\infty$"
)

STRATEGY_COLORS <- c(
  "sb_0" = KITColors[["KITdarkblue"]],
  "sb_1" = KITColors[["KITgreen"]],
  "sb_2" = KITColors[["KITcyan"]],
  "sb_5" = KITColors[["KITorange"]],
  "sb_10" = KITColors[["KITred"]],
  "sb_20" = KITColors[["KITpurple"]],
  "sb_100" = KITColors[["KITpurple70"]],
  "sb_inf" = KITColors[["KITyellow"]]
)

STRATEGY_LEGEND_ORDER <- c(
    "sb_0",
    "sb_1",
    "sb_2",
    "sb_5",
    "sb_10",
    "sb_20",
    "sb_100",
    "sb_inf"
)

plot_jitter <- function(df) {

    df <- df %>%
        mutate(strategy = factor(strategy, levels = STRATEGY_LEGEND_ORDER))

    # --- Compute gmeans for the labels ---
    gmeans <- df %>%
        group_by(strategy) %>%
        summarise(gmean = geometric_mean(time)) %>%
        pull(gmean) %>%
        round(2) %>%
        format(nsmall = 2)

    label_y <- max(min(df$time, na.rm = TRUE) / 2, 1e-6) # Safe label Y position
    strategy_positions <- seq_along(levels(df$strategy))

    p <- ggplot(df, aes(x = strategy, y = time)) +
        geom_boxplot(outlier.shape = NA, alpha = 0.5) +
        geom_jitter(aes(color = strategy), width = 0.2, alpha = 0.7, size = 0.75) +
        scale_color_algo() +
        theme_paper() +
        theme(
            legend.position = "none",
            axis.title.x = element_text(size = AXIS_TITLE_SIZE - 1),
        ) +
        labs(
            x = "Small Block Size ($\\tau$)",
            y = "Time [s]"
        ) +
        annotate(
            "text",
            x = strategy_positions,
            y = label_y,
            label = gmeans,
            size = 4,
            hjust = 0.5
        ) +
        scale_y_log10(expand = expansion(mult = c(0.1, 0.05))) +
        scale_x_discrete(labels = DISPLAY_NAMES_SHORT)
    p
}

plot_connectivity <- function(df) {

    p <- ggplot(df, aes(x = changes_processed_pct, y = km1, color = strategy)) +
        geom_line(linewidth = 0.75) +
        scale_color_algo() +
        xlab("Change [\\%]") +
        ylab("Rel. Connectivity") +
        theme_paper() + 
        theme(
            axis.title.x = element_text(size = AXIS_TITLE_SIZE - 1),
        )
    p
}

plot_combined <- function(p1, p2) {
    library(patchwork)

     p1 <- p1 + theme(
        legend.position = "bottom",
        plot.margin = margin(0, 5, 5, 0)
    ) + guides(color = guide_legend(
        nrow = 1,
        byrow = TRUE,
        title = NULL,
        title.position = "bottom",
        title.hjust = 0.5
    ))

    p2 <- p2 + theme(legend.position = "none", plot.margin = margin(0, 5, 5, 0)) +
        guides(color = "none", fill = "none")

    combined_plot <- (p1 + p2 + plot_layout(nrow = 1, widths = c(1, 1.5), guides = "collect")) &
        theme(legend.position = "bottom")

    save(file_name = "parameter-tuning_small_blocks_combined", plot_dir = plot_dir, plot = combined_plot, width = 7, height = 2.2)
}

# =============================================================================

data_dir <- "../../benchmark_results/data/small_blocks"
plot_dir <- "../../benchmark_results/plots/latex"
dir.create(plot_dir, showWarnings = FALSE)

df <- get_df_processed(file.path(data_dir, "random_mixed_changelists"))

# average all values over the runs and seeds
df <- df %>%
    filter(k != 128) %>%
    group_by(strategy, graph, changes_processed_pct, k) %>%
    summarise(km1 = mean(km1), time = mean(time), .groups = "drop")

# ─── Connectivity Plot ──────────────────────────────────────────────────────

df_mean <- df %>%
    filter(changes_processed_pct <= 100) %>%
    group_by(changes_processed_pct, strategy) %>%
    summarise(km1 = geometric_mean(km1), .groups = "drop")

# normalize km1 values by the km1 value of the sb_inf strategy for each changes_processed_pct
df_mean <- df_mean %>%
    group_by(changes_processed_pct) %>%
    mutate(km1 = (km1 / km1[strategy == "sb_inf"])) %>%
    ungroup()


p1 <- plot_connectivity(df_mean)

# ─── Jittered Timing Plot ───────────────────────────────────────────────────

df_timings <- df

# aggregate k values via geometric mean
df_timings <- df_timings %>%
    group_by(changes_processed_pct, strategy, graph) %>%
    summarise(time = geometric_mean(time), .groups = "drop")

df_timings <- df_timings %>%
    filter(changes_processed_pct == 100) %>%
    group_by(strategy, graph)

p2 <- plot_jitter(df = df_timings)

# ─── Combined Plot ───────────────────────────────────────────────────

p3 <- plot_combined(p1, p2)
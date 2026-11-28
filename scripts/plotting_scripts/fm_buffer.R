source("theme_tikz.R")

suppressPackageStartupMessages({
    library(tidyverse)
    library(ggplot2)
    library(RColorBrewer)
    library(dotenv)
})

DISPLAY_NAMES <- c(
    "fm_buffer_0" = "t = \\num{0}",
    "fm_buffer_5" = "t = \\num{5}",
    "fm_buffer_10" = "t = \\num{10}",
    "fm_buffer_100" = "t = \\num{100}",
    "fm_buffer_1000" = "t = \\num{1000}",
    "fm_buffer_10000" = "t = \\num{10000}"
)

DISPLAY_NAMES_SHORT <- c(
    "fm_buffer_0" = "\\num{0}",
    "fm_buffer_5" = "\\num{5}",
    "fm_buffer_10" = "\\num{10}",
    "fm_buffer_100" = "\\num{100}",
    "fm_buffer_1000" = "\\num{1000}",
    "fm_buffer_10000" = "\\num{10000}"
)

STRATEGY_COLORS <- c(
    "fm_buffer_10000" = KITColors[["KITdarkblue"]],
    "fm_buffer_1000" = KITColors[["KITgreen"]],
    "fm_buffer_100" = KITColors[["KITcyan"]],
    "fm_buffer_10" = KITColors[["KITorange"]],
    "fm_buffer_5" = KITColors[["KITred"]],
    "fm_buffer_0" = KITColors[["KITpurple"]]
)

STRATEGY_LEGEND_ORDER <- c(
    "fm_buffer_10000",
    "fm_buffer_1000",
    "fm_buffer_100",
    "fm_buffer_10",
    "fm_buffer_5",
    "fm_buffer_0"
)

plot_jitter <- function(df, output_path) {

    df <- df %>%
        mutate(strategy = factor(strategy, levels = STRATEGY_LEGEND_ORDER))

    # --- Compute gmeans for the labels ---
    gmeans <- df %>%
        group_by(strategy) %>%
        summarise(gmean = geometric_mean(time)) %>%
        pull(gmean) %>%
        round(2) %>%
        # format the numbers to have 2 decimal places including trailing zeros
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
        ) +
        labs(
            x = "FM Buffer Size (t)",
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

plot_connectivity <- function(df, output_path) {

    # normalize the km1 values by the minimum km1 value of the fm buffer 0 strategy for each changes_processed_pct
    df <- df %>%
        group_by(changes_processed_pct) %>%
        mutate(km1 = km1 / min(km1[strategy == "fm_buffer_0"])) %>%
        ungroup()

    p <- ggplot(df, aes(x = changes_processed_pct, y = km1, color = strategy)) +
        geom_line(linewidth = 0.75) +
        scale_color_algo() +
        xlab("Change [\\%]") +
        ylab("Rel. Connectivity") +
        theme_paper() +
        theme(
            legend.position = "right",
            axis.title.x = element_text(size = AXIS_TITLE_SIZE - 1),
            plot.margin = margin(0, 5, 5, 0),
        )
    p
}

plot_combined <- function(p1, p2, output_path) {
    library(patchwork)

    p1 <- p1 + theme(
        legend.position = "bottom"
    ) + guides(color = guide_legend(
        nrow = 1,
        byrow = TRUE,
        # title = "FM Buffer Size (t)",
        title = NULL,
        title.position = "bottom",
        title.hjust = 0.5
    ))

    p2 <- p2 + theme(legend.position = "none", plot.margin = margin(0, 5, 0, 0))

    combined_plot <- p1 + p2 + plot_layout(nrow = 1, widths = c(1, 1.5), guides = "collect")

    save(file_name = "parameter-tuning_fm_buffer_combined", plot_dir = plot_dir, plot = combined_plot, width = 7, height = 2.2)
    combined_plot
}

# =============================================================================

data_dir <- "../../benchmark_results/data/fm_buffer"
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
    summarise(km1 = geometric_mean(km1), time = geometric_mean(time), .groups = "drop")


p1 <- plot_connectivity(df_mean)

# ─── Jittered Timing Plot ───────────────────────────────────────────────────

# aggregate k values via geometric mean
df <- df %>%
    group_by(changes_processed_pct, strategy, graph) %>%
    summarise(time = geometric_mean(time), .groups = "drop")

# filter to only changes_processed_pct 100 for the jitter plot, but keep all strategies and graphs
df_timings <- df %>%
    filter(changes_processed_pct == 100) %>%
    group_by(strategy, graph)

p2 <- plot_jitter(df = df_timings)

# ─── Combined Plot ───────────────────────────────────────────────────

p3 <- plot_combined(p1, p2)

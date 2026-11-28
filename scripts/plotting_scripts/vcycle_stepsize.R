source("theme_tikz.R")

suppressPackageStartupMessages({
    library(tidyverse)
    library(ggplot2)
    library(RColorBrewer)
    library(dotenv)
})

DISPLAY_NAMES <- c(
    "repartition" = "Static Repartitioning",
    "vcycle_1" = "$\\alpha = 1\\%$",
    "vcycle_5" = "$\\alpha = 5\\%$",
    "vcycle_10" = "$\\alpha = 10\\%$",
    "vcycle_20" = "$\\alpha = 20\\%$"
)

STRATEGY_COLORS <- c(
  "vcycle_1" = KITColors[["KITdarkblue"]],
  "vcycle_5" = KITColors[["KITgreen"]],
  "vcycle_10" = KITColors[["KITcyan"]],
  "vcycle_20" = KITColors[["KITorange"]],
  "repartition" = KITColors[["KITred"]]
)

STRATEGY_LEGEND_ORDER <- c(
    "vcycle_1",
    "vcycle_5",
    "vcycle_10",
    "vcycle_20",
    "repartition"
)

plot_jitter <- function(df) {

    df <- df %>%
        mutate(strategy = factor(strategy, levels = unique(strategy)))

    # order strategies by the orderof geometric mean of time, from lowest to highest
    strategy_order <- df %>%
        group_by(strategy) %>%
        summarise(gmean = geometric_mean(time)) %>%
        arrange(gmean) %>%
        pull(strategy)

    df <- df %>%
        mutate(strategy = factor(strategy, levels = strategy_order))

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
            # axis.text.x = element_text(size = 6),
            axis.title.x = element_text(size = AXIS_TITLE_SIZE - 1),
            plot.margin = margin(0, 10, 0, 0)
        ) +
        labs(
            x = "V-Cycle Stepsize ($\\alpha$)",
            y = "Time [s]"
        ) +
        annotate(
            "text",
            x = strategy_positions,
            y = label_y,
            label = gmeans,
            size = 3,
            hjust = 0.5
        ) +
        scale_x_discrete(labels = DISPLAY_NAMES) +
        scale_y_log10()
    p
}

# Plot km1
plot_connectivity <- function(df) {

    color_var <- if ("strategy" %in% names(df)) "strategy" else "graph"

    p <- ggplot(df, aes(x = changes_processed_pct, y = km1, color = .data[[color_var]])) +
        geom_line(linewidth = 0.75) +
        scale_color_algo() +
        xlab("Change [\\%]") +
        ylab("Connectivity") +
        theme_paper() +
        theme(plot.margin = margin(0, 15, 0, 0)) +
        guides(color = guide_legend(ncol = 2))
    p
}


plot_combined <- function(p1, p2) {
    library(patchwork)

    p1 <- p1 + theme(
        legend.position = "right",
        plot.margin = margin(0, 5, 5, 0)
    ) + guides(color = guide_legend(
        nrow = 1,
        byrow = TRUE,
        title = NULL,
        title.position = "bottom",
        title.hjust = 0.5
    ))

    p2 <- p2 + theme(legend.position = "none", plot.margin = margin(0, 5, 0, 0))

    combined_plot <- p1 + p2 + plot_layout(nrow = 1, widths = c(1.3, 1), guides = "collect")

    save(file_name = "parameter-tuning_vcycle_stepsize_combined", plot_dir = plot_dir, plot = combined_plot, width = 7, height = 2.2)
}


# =============================================================================


data_dir <- "../../benchmark_results/data/vcycle_stepsize"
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


p1 <- plot_connectivity(df_mean)

# aggregate k values via geometric mean
df <- df %>%
    group_by(changes_processed_pct, strategy, graph) %>%
    summarise(time = geometric_mean(time), .groups = "drop")

# filter to only changes_processed_pct 100 for the jitter plot, but keep all strategies and graphs
df_timings <- df %>%
    filter(changes_processed_pct == 100) %>%
    group_by(strategy, graph)

df_timings <- df_timings %>%
    filter(strategy != "repartition") # remove the repartition strategy from the jitter plot

p2 <- plot_jitter(df = df_timings)

# ─── Combined Plot ───────────────────────────────────────────────────

p3 <- plot_combined(p1, p2)

source("theme_tikz.R")

suppressPackageStartupMessages({
    library(tidyverse)
    library(ggplot2)
    library(RColorBrewer)
    library(dotenv)
})

STRATEGY_LEGEND_ORDER <- c(
  "repartition",
  "greedy_vcycle_5",
  "greedy_vcycle_10",
  "vcycle_5",
  "vcycle_10",
  "no_localFM",
  "only_localFM",
  "greedy"
)

plot_time <- function(df) {

    df <- df %>%
        filter(changes_processed_pct == 100)

    p <- ggplot(df, aes(x = hypernodes, y = time / pins, color = strategy)) +
        geom_point(size = 0.5) +
        scale_color_algo() +
        xlab("\\#Pins") +
        ylab("Runtime per Change") +
        # use 10^-5 instead of e-05 in the axis labels
        scale_y_continuous(trans = "log10", labels = scales::trans_format("log10", scales::math_format(10^.x))) +
        theme_paper() +
        theme(
            legend.key.spacing.y = unit(-0.1, "cm"),
        ) +
        guides(color = guide_legend(
            nrow = 3,
        )) +
        theme(
            legend.position = "bottom",
            plot.margin = margin(5, 5, 5, 5),
        )
    save(file_name = "parameter-tuning_random_mixed_time_vs_n", plot_dir = plot_dir, plot = p, width = 3.3, height = 2.2)
}

# =============================================================================

data_dir <- "../../benchmark_results/data/main_benchmark"
plot_dir <- "../../benchmark_results/plots/latex"

# ─── time plot ──────────────────────────────────────────────────────

df_time <- get_df_processed(file.path(data_dir, "random_mixed_changelists"))

df_time <- df_time %>%
    filter(strategy != "repartition") %>%
    filter(strategy != "greedy_vcycle_5") %>%
    filter(strategy != "greedy_vcycle_10")

# average all values over the runs and seeds
df_time <- df_time %>%
    group_by(strategy, graph, changes_processed_pct, k) %>%
    summarise(km1 = mean(km1), time = mean(time), localFM_duration_sum = mean(localFM_duration_sum), .groups = "drop")

# read csv file with graph properties 
df_graph_properties <- read.csv(file.path("graphs.csv"), sep = " ", header = TRUE)
# append .hgr to the graph names to match the graph names in df
df_graph_properties$graph <- paste0(df_graph_properties$graph, ".hgr")

df_time <- df_time %>%
    left_join(df_graph_properties, by = "graph")

df_graph_stats_large <- read.csv(file.path("graph_stats_large.csv"), sep = " ", header = TRUE)
df_time <- df_time %>%
    left_join(df_graph_stats_large, by = "graph")

df_time <- df_time %>%
    filter(k != 128) %>%
    group_by(strategy, graph, changes_processed_pct) %>%
    summarise(km1 = geometric_mean(km1), time = geometric_mean(time), localFM_duration_sum = geometric_mean(localFM_duration_sum), hypernodes = mean(hypernodes), pins = mean(pins), .groups = "drop")


plot_time(df_time)

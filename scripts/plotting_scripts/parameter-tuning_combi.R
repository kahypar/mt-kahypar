source("theme_tikz.R")

suppressPackageStartupMessages({
    library(tidyverse)
    library(ggplot2)
    library(RColorBrewer)
    library(dotenv)
})

plot_connectivity <- function(df) {

    p <- ggplot(df, aes(x = changes_processed_pct, y = km1, color = strategy)) +
        geom_line(linewidth = 0.75) +
        scale_color_algo() +
        xlab("Change [\\%]") +
        ylab("Connectivity") +
        theme_paper() +
        theme(
            plot.margin = margin(2, 5, 2, 2),
        ) +
        guides(color = guide_legend(nrow = 1)) +
        facet_wrap(~changelist, scales = "free", nrow = 1)

    save(file_name = "fig_3_parameter-tuning_combi_km1", plot_dir = plot_dir, plot = p, width = 7, height = 2)
}

data_dir <- "../../benchmark_results/data/main_benchmark"
plot_dir <- "../../benchmark_results/plots/latex"
dir.create(plot_dir, showWarnings = FALSE)

df_rta <- get_df_processed(file.path(data_dir, "rta_changelists"))
df_rta <- df_rta %>%
    mutate(changelist = "\\texttt{Remove then Add}")

df_mixed <- get_df_processed(file.path(data_dir, "random_mixed_changelists"))
df_mixed <- df_mixed %>%
    mutate(changelist = "\\texttt{Mixed}")

df_random_walk <- get_df_processed(file.path(data_dir, "random_walk_changelists"))
df_random_walk <- df_random_walk %>%
    mutate(changelist = "\\texttt{Random Walk}")

df <- bind_rows(df_rta, df_mixed, df_random_walk)

# average all values over the runs and seeds
df <- df %>%
    group_by(changelist, strategy, graph, changes_processed_pct, k) %>%
    summarise(km1 = mean(km1), time = mean(time), .groups = "drop")

df_mean <- df %>%
    filter(changes_processed_pct <= 100) %>%
    filter(strategy != "greedy") %>% 
    filter(strategy != "no_localFM") %>%
    filter(strategy != "greedy_vcycle_10") %>%
    filter(strategy != "greedy_vcycle_5") %>%
    group_by(changelist, changes_processed_pct, strategy, k) %>%
    summarise(km1 = geometric_mean(km1), .groups = "drop")

# average all values over k
df_mean <- df_mean %>%
    filter(k != 128) %>%
    group_by(changelist, strategy, changes_processed_pct) %>%
    summarise(km1 = geometric_mean(km1), .groups = "drop")

plot_connectivity(df_mean)
source("theme_tikz.R")

suppressPackageStartupMessages({
    library(tidyverse)
    library(ggplot2)
    library(RColorBrewer)
    library(dotenv)
    library(ggbreak)
})

plot_pareto <- function(df) {

    p <- ggplot(df, aes(x = time, y = km1, color = strategy)) +
        geom_point(size = 3) +
        labs(
            x = "Time [s]",
            y = "Connectivity",
            color = "Strategy"
        ) +
        theme_paper() +
        theme(
            legend.key.spacing.y = unit(0.01, "cm"),
            legend.position = "bottom",
            plot.margin = margin(t = 0, r = 5, b = 0, l = 0),
            legend.margin = margin(t = 2, r = 30, b = 0, l = 0),
            axis.title.y = element_text(hjust = 0.85),
        ) +
        scale_color_algo() + 
        scale_x_continuous(
            breaks = c(0.01, 1, 2, 3, 4, 5, 10, 100, 1000, 10000, 20000, 30000, 40000, 50000),
            labels = c("0.01", "1", "2", "3", "4", "5", "10", "100", "1k", "10k", "20k", "30k", "40k", "50k")
        ) +
        scale_x_break(c(3.5, 10000), scales = 0.5) +
        scale_y_log10() +
        guides(color = guide_legend(ncol = 2), shape = guide_legend(ncol = 1))

    save(file_name = "parameter-tuning_combi_pareto", plot_dir = plot_dir, plot = p, width = 3.2, height = 2.5)
    p
}


data_dir <- "../../benchmark_results/data/main_benchmark"
plot_dir <- "../../benchmark_results/plots/latex"
dir.create(plot_dir, showWarnings = FALSE)


df_rta <- get_df_processed(file.path(data_dir, "rta_changelists"))
df_rta <- df_rta %>%
    mutate(changelist = "Remove then Add")

df_mixed <- get_df_processed(file.path(data_dir, "random_mixed_changelists"))
df_mixed <- df_mixed %>%
    mutate(changelist = "Mixed")

df_random_walk <- get_df_processed(file.path(data_dir, "random_walk_changelists"))
df_random_walk <- df_random_walk %>%
    mutate(changelist = "Random Walk")

df <- bind_rows(df_rta, df_mixed, df_random_walk)

plot_pareto <- function(df) {

    p <- ggplot(df, aes(x = time, y = km1, color = strategy)) +
        geom_point(size = 3) +
        labs(
            x = "Time [s]",
            y = "Connectivity",
            color = "Strategy"
        ) +
        theme_paper() +
        theme(
            legend.key.spacing.y = unit(0.01, "cm"),
            legend.position = "bottom",
            plot.margin = margin(t = 0, r = 5, b = 0, l = 0),
            legend.margin = margin(t = 2, r = 30, b = 0, l = 0),
            axis.title.y = element_text(hjust = 0.85),


        ) +
        scale_color_algo() + 
        scale_x_continuous(
            breaks = c(0.01, 1, 2, 3, 4, 5, 10, 100, 1000, 10000, 20000, 30000, 40000, 50000),
            labels = c("0.01", "1", "2", "3", "4", "5", "10", "100", "1k", "10k", "20k", "30k", "40k", "50k")
        ) +
        scale_x_break(c(3.5, 10000), scales = 0.5) +
        scale_y_log10() +
        guides(color = guide_legend(ncol = 2), shape = guide_legend(ncol = 1))

    save(file_name = "parameter-tuning_combi_pareto", plot_dir = plot_dir, plot = p, width = 3.2, height = 2.5)
    p
}

# average all values over the runs and seeds
df <- df %>%
    filter(changes_processed_pct == 100) %>%
    group_by(changelist, strategy, graph, k) %>%
    summarise(km1 = mean(km1), time = mean(time), .groups = "drop")

df <- df %>%
    group_by(changelist, strategy) %>%
    summarise(km1 = geometric_mean(km1), time = geometric_mean(time), .groups = "drop")
    
output_path <- file.path("parameter-tuning_combi_table.csv")
print(paste("Saving combined table to:", output_path))
write.csv(df, output_path, row.names = FALSE)


STRATEGY_LEGEND_ORDER <- c(
  "greedy",
  "greedy_vcycle_10",
  "greedy_vcycle_5",
  "repartition",
  "no_localFM",
  "only_localFM",
  "vcycle_10",
  "vcycle_5"
)

df <- df %>%
    group_by(strategy) %>%
    summarise(km1 = geometric_mean(km1), time = geometric_mean(time), .groups = "drop")
 

plot_pareto(df)
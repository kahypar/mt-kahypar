source("theme_tikz.R")

suppressPackageStartupMessages({
    library(tidyverse)
    library(ggplot2)
    library(RColorBrewer)
    library(dotenv)
})

plot_other_timings <- function(df) {

    df <- df %>%
        filter(strategy == "only_localFM") %>%
        filter(changes_processed_pct == 100)

    df_bar_timings <- df %>%
        select(graph, localFM, hypernodes,  add_pins, remove_pins, other) %>%
        pivot_longer(cols = -graph, names_to = "timing", values_to = "duration") %>%
        mutate(timing = factor(timing, levels = c("add_pins", "remove_pins", "localFM", "hypernodes", "other")))

    # divide duration by total duration per graph to get relative duration
    # keep hypernodes for ordering, normalize only actual timing components
    df_bar_timings <- df_bar_timings %>%
        group_by(graph) %>%
        mutate(duration = if_else(
            timing == "hypernodes",
            duration,
            duration / sum(duration[timing != "hypernodes"])
        )) %>%
        ungroup()

    # order graphs by relative localFM duration after normalization
    graph_order <- df_bar_timings %>%
        filter(timing == "hypernodes") %>%
        arrange(duration) %>%
        pull(graph)

    df_bar_timings <- df_bar_timings %>%
        filter(timing != "hypernodes") # remove hypernodes from the bar plot
        
    df_bar_timings$graph <- factor(df_bar_timings$graph, levels = graph_order)

    colors <- c(
        "add_pins" = KITColors[["KITorange"]],
        "remove_pins" = KITColors[["KITpurple"]],
        "vcycle" = KITColors[["KITblue"]],
        "Dynamic Refinement" = KITColors[["KITorange"]],
        "localFM" = KITColors[["KITgreen"]],
        "processing" = KITColors[["KITdarkblue"]],
        "sorting" = KITColors[["KITpurple70"]],
        "add_nodes" = KITColors[["KITyellow"]],
        "add_hyperedges" = KITColors[["KITred"]],
        "remove_nodes" = KITColors[["KITiceblue"]],
        "remove_hyperedges" = KITColors[["KITgreen70"]],
        "gain_cache_update" = KITColors[["KITpinegreen"]],
        "other" = KITColors[["KITdarkblue"]]
    )

    DISPLAY_NAMES <- c(
        "add_pins" = "Add Pins",
        "remove_pins" = "Remove Pins",
        "vcycle" = "V-Cycle",
        "Dynamic Refinement" = "Dynamic Refinement",
        "localFM" = "Localized FM",
        "processing" = "Processing",
        "sorting" = "Sorting",
        "add_nodes" = "Add Nodes",
        "add_hyperedges" = "Add Hyperedges",
        "remove_nodes" = "Remove Nodes",
        "remove_hyperedges" = "Remove Hyperedges",
        "gain_cache_update" = "Gain Cache Update",
        "other" = "Other"
    )

    color_order <- c(
        "add_pins", 
        "remove_pins", 
        "vcycle", 
        "Dynamic Refinement", 
        "localFM", 
        "processing", 
        "sorting", 
        "add_nodes", 
        "add_hyperedges", 
        "remove_nodes", 
        "remove_hyperedges", 
        "gain_cache_update",
        "other")

    p <- ggplot(df_bar_timings, aes(x = graph, y = duration, fill = timing)) +
        geom_bar(stat = "identity", position = "stack") +
        scale_fill_manual(values = colors, breaks = color_order, labels = DISPLAY_NAMES) +
        labs(x = "Hypergraph Instance", y = "Relative Time", fill = "Timing") +
        theme_paper() +
        theme(
            axis.text.x = element_blank(),
            axis.ticks.x = element_blank(),
            legend.key.size = unit(0.2, "cm"),
            plot.margin = margin(0, 5, 5, 0),
        ) +
        guides(fill = guide_legend(nrow = 1, byrow = TRUE))

    save(file_name = "parameter-tuning_random_mixed_subtimings", plot_dir = plot_dir, plot = p, width = 3.3, height = 2)
}

# =============================================================================

data_dir <- "../../benchmark_results/data/main_benchmark"
plot_dir <- "../../benchmark_results/plots/latex"

# ─── LocalFM plot ──────────────────────────────────────────────────────

df <- get_df_processed(file.path(data_dir, "random_mixed_changelists"))

# # average, combine and rename timings
df <- df %>%
    group_by(strategy, graph, changes_processed_pct, k) %>%
    summarise(
        km1 = mean(km1),
        add_pins = mean(add_pin_duration_sum),
        remove_pins = mean(remove_pin_duration_sum),
        localFM = mean(localFM_duration_sum + update_after_localFM_duration_sum),
        other = mean(time * 1000 - (localFM_duration_sum + update_after_localFM_duration_sum + add_pin_duration_sum + remove_pin_duration_sum)),   
        time = mean(time),
        .groups = "drop"
    )

# read csv file with graph properties 
df_graph_properties <- read.csv(file.path("graphs.csv"), sep = " ", header = TRUE)
# append .hgr to the graph names to match the graph names in df
df_graph_properties$graph <- paste0(df_graph_properties$graph, ".hgr")

df <- df %>%
    left_join(df_graph_properties, by = "graph")


df <- df %>%
    filter(k != 128) %>%
    group_by(strategy, graph, changes_processed_pct) %>%
    summarise(
        km1 = geometric_mean(km1),
        time = geometric_mean(time),
        add_pins = geometric_mean(add_pins),
        remove_pins = geometric_mean(remove_pins),
        localFM = geometric_mean(localFM),
        hypernodes = mean(hypernodes),
        other = geometric_mean(other),
        .groups = "drop"
    )


plot_other_timings(df)
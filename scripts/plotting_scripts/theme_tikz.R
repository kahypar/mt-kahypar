suppressPackageStartupMessages({
    library(tidyverse)
    library(ggplot2)
    library(showtext)
    library(tikzDevice)
    library(dplyr)
})

args <- commandArgs(trailingOnly = TRUE)


# =============================================================================
# Exporting Plots
# =============================================================================

TEX_CLASS <- "acmart"
TEX_INPUT <- "preamble.tex"

if (!exists("tikz_device_loaded")) {
    options(tikzDocumentDeclaration = paste0(
        "\\documentclass[a4paper, ngerman, english, cleveref, pdfa, algpseudocode]{", 
        TEX_CLASS, "}"
    ))
    options(tikzLatexPackages = c(
        getOption("tikzLatexPackages"),
        paste0("\\input{", TEX_INPUT, "}")
    ))
    options(tikzMetricsDictionary = ".cache.db")
    tikz_device_loaded <- TRUE
}

save <- function(file_name, plot_dir =  "", plot, width = 3.5, height = 2.5, dpi = 300) {

    output_path <- file.path(plot_dir, paste0(file_name, ".tex"))
    tikz(file = output_path, width = width, height = height, timestamp = FALSE, standAlone = TRUE)
    print(plot)
    dev.off()
    message(paste("Saved TikZ plot to:", output_path))
  
}


# =============================================================================
# Plot Dimensions
# =============================================================================

PLOT_WIDTH_SINGLE <- 2.5 # inches (for 0.45\textwidth figures)
PLOT_WIDTH_FULL <- 5 # inches (for full-width figures)
PLOT_HEIGHT <- 2.5 # inches (maintains good aspect ratio)
PLOT_DPI <- 300 # publication quality
PLOT_RATIO <- 0.7 # Height/Width ratio 

# =============================================================================
# Font Sizes
# =============================================================================
BASE_SIZE <- 10
TITLE_SIZE <- 10
AXIS_TITLE_SIZE <- 12
AXIS_TEXT_SIZE <- 10
LEGEND_TEXT_SIZE <- 10
LEGEND_TITLE_SIZE <- 12
STRIP_TEXT_SIZE <- 10

# =============================================================================
# Colors
# =============================================================================

DISPLAY_NAMES <- c(
    "repartition" = "Static Repartitioning",
    "vcycle_5" = "Localized FM + V-Cycle $5\\%$",
    "vcycle_10" = "Localized FM + V-Cycle $10\\%$",
    "greedy_vcycle_5" = "Greedy + V-Cycle $5\\%$",
    "greedy_vcycle_10" = "Greedy + V-Cycle $10\\%$",
    "only_localFM" = "Localized FM",
    "greedy" = "Greedy",
    "no_localFM" = "Incremental Refiner"
)

FILENAME_TO_STRATEGY <- c(
    "localFM_rebalance_vcycle_kway_fm_1_1_-1_1_diffie" = "no_localFM",
    "localFM_rebalance_vcycle_kway_fm_1_1_100_1_diffie" = "only_localFM",
    "localFM_rebalance_vcycle_kway_fm_1_5_100_1_diffie" = "vcycle_5",
    "localFM_rebalance_vcycle_kway_fm_1_10_100_1_diffie" = "vcycle_10",
    "greedy_vcycle_kway_fm_1_5_100_1_diffie" = "greedy_vcycle_5",
    "greedy_vcycle_kway_fm_1_10_100_1_diffie" = "greedy_vcycle_10",
    "repartition_kway_fm_1_1_100_1_diffie" = "repartition",
    "greedy_kway_fm_1_1_100_1_diffie" = "greedy"
)

KITColors <- c(
  "KITgreen" = "#009682",
  "KITgreen70" = "#3cbab1",
  "KITgreen50" = "#7fd1c0",
  "KITgreen30" = "#b3e7d0",
  "KITgreen15" = "#e6f3e0",
  "KITwhite" = "#ffffff",
  "KITwhite70" = "#ffffff",
  "KITwhite50" = "#ffffff",
  "KITwhite30" = "#ffffff",
  "KITwhite15" = "#ffffff",
  "KITdarkblue" = "#002d4c",
  "KITdarkblue70" = "#3b5c7e",
  "KITdarkblue50" = "#7f8db0",
  "KITdarkblue30" = "#c2bfe0",
  "KITdarkblue15" = "#e6d9f0",
  "KITiceblue" = "#a8b9c4",
  "KITiceblue70" = "#c2d1d9",
  "KITiceblue50" = "#d9e1ec",
  "KITiceblue30" = "#e6ebf0",
  "KITiceblue15" = "#f2f5f8",
  "KITicegray" = "#dae1e6",
  "KITicegray70" = "#e6ebf0",
  "KITicegray50" = "#f2f5f8",
  "KITicegray30" = "#f9fbfc",
  "KITicegray15" = "#fcfdfe",
  "KITpinegreen" = "#005a50",
  "KITpinegreen70" = "#3b7f74",
  "KITpinegreen50" = "#7f9f9e",
  "KITpinegreen30" = "#c2d0c9",
  "KITpinegreen15" = "#e6e8e4",
  "KITcyan" = "#23a1e0",
  "KITcyan70" = "#5ab7e8",
  "KITcyan50" = "#8fd0ed",
  "KITcyan30" = "#c2e0f2",
  "KITcyan15" = "#e6f0f5",
  "KITblue" = "#0c537e",
  "KITblue70" = "#3b7f9e",
  "KITblue50" = "#7f9fbe", 
  "KITblue30" = "#c2d0e9",
  "KITblue15" = "#e6e8f4",
  "KITlightgreen" = "#8cb63c",
  "KITlightgreen70" = "#b3d16e",
  "KITlightgreen50" = "#d9e8a0",
  "KITlightgreen30" = "#e6f0c2",
  "KITlightgreen15" = "#f2f5e1",
  "KITforestgreen" = "#276738",
  "KITforestgreen70" = "#5ab77e",
  "KITforestgreen50" = "#8fd0a5",
  "KITforestgreen30" = "#c2e0cb",
  "KITforestgreen15" = "#e6f0e5",
  "KITblack" = "#000000",
  "KITblack70" = "#4d4d4d",
  "KITblack50" = "#7f7f7f",
  "KITblack30" = "#b3b3b3",
  "KITblack15" = "#e6e6e6",
  "KITpurple" = "#a3107c",
  "KITpurple70" = "#d16eb9",
  "KITpurple50" = "#e8b5d6",
  "KITpurple30" = "#f0d9e5",
  "KITpurple15" = "#f7ebf2",
  "KITorange" = "#df9b1b",
  "KITorange70" = "#f2c27b",
  "KITorange50" = "#f7e0c2",
  "KITorange30" = "#f9f0e1",
  "KITorange15" = "#fcf8f0",
  "KITyellow" = "#fce500",
  "KITyellow70" = "#fef2a6",
  "KITyellow50" = "#fef9d1",
  "KITyellow30" = "#fefcf0",
  "KITyellow15" = "#fefef8",
  "KITred" = "#d30015",
  "KITred70" = "#f2a1a1",
  "KITred50" = "#f7c2c2",
  "KITred30" = "#f9e0e0",
  "KITred15" = "#fcf0f0",
  "KITbrown" = "#a7822e",
  "KITbrown70" = "#d1b36e",
  "KITbrown50" = "#e8d1a5",
  "KITbrown30" = "#f0e8c2",
  "KITbrown15" = "#f7f0e1",
  "KITUndefined" = "#B7FFF5",
  "KITUndefined70" = "#d9fff8",
  "KITUndefined50" = "#e8fffb",
  "KITUndefined30" = "#f0fff8",
  "KITUndefined15" = "#f7fffc"
)

STRATEGY_COLORS <- c(
  "repartition" = KITColors[["KITred"]],
  "greedy_vcycle_5" = KITColors[["KITblack"]],
  "greedy_vcycle_10" = KITColors[["KITblack50"]],
  "vcycle_5" = KITColors[["KITblue"]],
  "vcycle_10" = KITColors[["KITcyan"]],
  "only_localFM" = KITColors[["KITgreen"]],
  "no_localFM" = KITColors[["KITorange"]],
  "greedy" = KITColors[["KITpurple"]]
)

STRATEGY_SHAPES <- c(
  "repartition" = 16, # solid circle
  "greedy_vcycle_5" = 17,   # solid triangle
  "greedy_vcycle_10" = 15,  # solid square
  "vcycle_5" = 17,   # solid triangle
  "vcycle_10" = 15,  # solid square
  "only_localFM" = 18,    # solid diamond
  "no_localFM" = 19,    # solid circle (larger)
  "greedy" = 19    # solid circle (larger)
)

STRATEGY_LEGEND_ORDER <- c(
  "repartition",
  "greedy_vcycle_5",
  "greedy_vcycle_10",
  "vcycle_5",
  "vcycle_10",
  "only_localFM",
  "no_localFM",
  "greedy"
)

theme_paper <- function(base_size = BASE_SIZE) {
  theme_bw(base_size = base_size) %+replace%
    theme(
      plot.title = element_text(
        size = TITLE_SIZE,
        face = "bold",
        hjust = 0.5,
        margin = margin(b = 10)
      ),
      plot.subtitle = element_text(
        size = AXIS_TITLE_SIZE,
        hjust = 0.5,
        margin = margin(b = 10)
      ),

      # Axis titles
      axis.title = element_text(size = AXIS_TITLE_SIZE),
      axis.title.x = element_text(margin = margin(t = 2)),
      axis.title.y = element_text(angle = 90, margin = margin(r = 2)),

      # Axis text
      axis.text = element_text(size = AXIS_TEXT_SIZE, color = "black"),

      # Legend
      legend.title = element_blank(),
      legend.text = element_text(size = LEGEND_TEXT_SIZE),
      legend.position = "bottom",
      legend.background = element_rect(fill = "white", color = NA),
      legend.key = element_rect(fill = "white", color = NA),
      legend.margin = margin(t = -5),

      # Panel
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),

      strip.background = element_blank(),
      strip.text = element_text(size = STRIP_TEXT_SIZE, face = "plain", margin = margin(b = 5, t = 1)),

      # Margins
      plot.margin = margin(t = 5, 0, 0, 0) # prevent clipping of top plot border when no title is present
    )
}

# Consistent scale for algorithms
scale_color_algo <- function(...) {
  scale_color_manual(values = STRATEGY_COLORS, labels = DISPLAY_NAMES, breaks = STRATEGY_LEGEND_ORDER, ...)
}

# Consistent scale for algorithms
scale_shape_algo <- function(...) {
  scale_shape_manual(values = STRATEGY_SHAPES,labels = DISPLAY_NAMES, breaks = STRATEGY_LEGEND_ORDER, ...)
}

# Consistent fill scale for algorithms (if needed)
scale_fill_algo <- function(...) {
  scale_fill_manual(values = STRATEGY_COLORS, labels = DISPLAY_NAMES, breaks = STRATEGY_LEGEND_ORDER, ...)
}

# Log scale with better formatting
scale_x_log10_nice <- function(...) {
  scale_x_log10(
    labels = scales::label_number(scale_cut = scales::cut_short_scale()),
    ...
  )
}

scale_y_log10_nice <- function(...) {
  scale_y_log10(
    labels = scales::label_number(scale_cut = scales::cut_short_scale()),
    ...
  )
}

scale_y_log10_nanoseconds <- function(...) {
  scale_y_log10(
    labels = scales::label_number(scale_cut = scales::cut_si("s")),
    ...
  )
}

theme_set(theme_paper())

# Geometric mean with NA handling
geometric_mean <- function(x) {
    exp(mean(log(x[x > 0]), na.rm = TRUE))
}

# Load CSVs from a directory into a df
# This version expects a directory structure like: dir/graph/graph.hgr.changelist/run_1_seed_1.csv
read_strategy_csvs <- function(dir_path) {
  df_all <- NULL
  graphs <- list.dirs(dir_path, recursive = FALSE, full.names = FALSE)
  if (length(graphs) == 0) stop(paste("No graph directories found in", dir_path))

  for (graph in graphs) {
      graph_path <- file.path(dir_path, graph)
      changelist_dirs <- list.dirs(graph_path, recursive = FALSE, full.names = TRUE)
      if (length(changelist_dirs) == 0) stop(paste("No changelist directories found in", graph_path))
      if (length(changelist_dirs) > 1) stop(paste("Multiple changelist directories found in", graph_path))
      changelist_dir <- changelist_dirs[1]

      files <- list.files(changelist_dir, pattern = "\\.csv$", full.names = TRUE)
      if (length(files) == 0) stop(paste("No CSV files found in", changelist_dir))

      file_names <- tools::file_path_sans_ext(basename(files))
      file_names <- str_replace(file_names, "\\.csv$", "")

      df_graph <- bind_rows(
          setNames(
              lapply(files, function(file_path) {
                  data <- read.csv(file_path, header = TRUE)
                  data$row_number <- seq_len(nrow(data))
                  data
              }),
              file_names
          ),
          .id = "strategy"
      ) %>%
      mutate(run = str_extract(strategy, "run_\\d+"),
              seed = str_extract(strategy, "seed_\\d+")) %>%
      mutate(run = str_replace(run, "run_", ""),
              seed = str_replace(seed, "seed_", "")) %>%
      mutate(k = str_extract(strategy, "\\d+k")) %>%
      mutate(k = as.numeric(str_replace(k, "k", ""))) %>%
      mutate(strategy = str_replace(strategy, "run_\\d+_seed_\\d+_", "")) %>%
      mutate(strategy = FILENAME_TO_STRATEGY[str_replace(strategy, "^\\d+k_v\\d+_", "")]) %>%
      mutate(graph = graph) %>%
      mutate(time = time / 1000) # Convert ms to seconds

      if (is.null(df_all)) {
          df_all <- df_graph
      } else {
          df_all <- bind_rows(df_all, df_graph)
      }
  }
  df_all
}

get_df <- function(csv_path) {
  print("Reading CSVs...")
  df <- read_strategy_csvs(csv_path)
  return(df)
}

get_df_processed <- function(csv_path) {
  print("Reading CSVs...")
  files <- list.files(csv_path, pattern = "\\.csv$", full.names = TRUE)
  if (length(files) == 0) stop(paste("No CSV files found in", csv_path))
  bind_rows(map_dfr(files, ~ read_csv(.x, show_col_types = FALSE)))
}

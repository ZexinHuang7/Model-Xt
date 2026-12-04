# Figure 3, Figures F.1-F.2, and Tables F.1-F.2.
# Run Rscript analyze_macroeconomic_rolling_windows.R from the repository root.
# Put the quarterly workbook at realdata/outdata2407_hz_quarterly.xlsx.
# The original analysis and plotting files are evaluated without editing them.
# The replication count below is passed to the analysis and plotting at runtime.
repetitions <- 100L
output_directory <- "results/macroeconomic"

local({
  here::i_am("analyze_macroeconomic_rolling_windows.R")
  analysis <- new.env(parent = globalenv())
  run_original <- function(path, after_expression = function(expr) NULL) {
    for (expr in parse(path, keep.source = FALSE)) {
      is_repetition_setting <- is.call(expr) && identical(expr[[1L]], as.name("<-")) &&
        identical(expr[[2L]], as.name("R"))
      if (is_repetition_setting) {
        analysis$R <- repetitions
      } else {
        eval(expr, envir = analysis)
        after_expression(expr)
      }
    }
  }
  if (!file.exists("realdata/outdata2407_hz_quarterly.xlsx")) stop("See README.md for quarterly data access.")
  dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
  if (file.exists("experiment_results.RData")) {
    stop("Move the existing experiment_results.RData before running this analysis.")
  }
  run_original("empirical_original/realdata_quarter.R")
  plot_files <- c("figure_3_rolling_selection.pdf", "figure_F1_selection_by_category.pdf",
                  "figure_F2_standardized_series.pdf")
  plot_index <- 0L
  run_original("empirical_original/plotting.R", function(expr) {
    if (is.call(expr) && identical(expr[[1L]], as.name("print")) &&
        length(expr) == 2L && is.symbol(expr[[2L]]) &&
        as.character(expr[[2L]]) %in% c("combined_plot", "plot_combined")) {
      plot_index <<- plot_index + 1L
      ggplot2::ggsave(file.path(output_directory, plot_files[plot_index]),
                     plot = get(as.character(expr[[2L]]), envir = analysis),
                     width = 11, height = c(7, 10, 6)[plot_index])
    }
  })
  stopifnot(plot_index == length(plot_files))
  categories <- analysis$variable_categories_named
  write.csv(data.frame(Variable = names(categories), Category = unname(categories)),
            file.path(output_directory, "table_F1.csv"), row.names = FALSE)
  write.csv(analysis$result_table_top, file.path(output_directory, "table_F2.csv"),
            row.names = FALSE)
})

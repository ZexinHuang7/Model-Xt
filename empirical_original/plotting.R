library(ggplot2)
library(dplyr)
library(patchwork)
library(tidyr)
library(cowplot)
set.seed(123)


load('experiment_results.RData')

freq_TSKI0  <- rowSums(counter0.R.covariate)
freq_TSKI1  <- rowSums(counter1.R.covariate)
freq_ModelXt <- rowSums(counter.R.covariate.modelxt)


result_table <- data.frame(
  Variable = colnames(X),
  ModelXt = freq_ModelXt,
  TSKI_q0 = freq_TSKI0,
  TSKI_q1 = freq_TSKI1
)
# ---Table D.2---
result_table <- result_table[order(-result_table$ModelXt), ]

result_table_top <- head(result_table, 10)  #Top 10
print(result_table_top)


# ---Figure 3---

R <- 100
n <- length(frequency.modelxt)
p <- 67

frTSKI0 <- colSums(counter0) / R / p
frTSKI1 <- colSums(counter1) / R / p
frModelXt <- colSums(counter.modelxt) / R / p


df <- data.frame(
  time = 1:n,
  frequency.modelxt = frequency.modelxt / R,
  frequency0 = frequency0 / R,
  frequency1 = frequency1 / R
)


timestamp_positions <- c(1, ceiling(n/2), n)
timestamp_labels <- c("2010Q2", "2016Q1", "2021Q4")


method_colors <- c(
  "Model-Xt" = "#377EB8",
  "TSKI0" = "#E41A1C",
  "TSKI1" = "#4DAF4A"
)

arrow_spec <- arrow(length = unit(0.2, "cm"), type = "closed")


plot_frequency_bar <- function(data, y_col, method_name, color, show_y_title = FALSE, 
                               gray_regions = NULL, annotations = NULL) {
  
  p <- ggplot(data, aes(x = time, y = .data[[y_col]])) +
    geom_col(fill = color, width = 0.2, alpha = 0.8)
  

  if (!is.null(gray_regions)) {
    for (region in gray_regions) {
      p <- p + annotate("rect", 
                        xmin = region$xmin, xmax = region$xmax, 
                        ymin = -Inf, ymax = Inf, 
                        alpha = region$alpha %||% 0.3, 
                        fill = region$fill %||% "gray")
    }
  }
  
  if (!is.null(annotations)) {
    for (ann in annotations) {
      p <- p + 
        annotate("segment", 
                 x = ann$x_start, xend = ann$x_end, 
                 y = ann$y, yend = ann$y, 
                 arrow = ann$arrow %||% arrow_spec, 
                 color = ann$line_color %||% "black", 
                 linewidth = ann$linewidth %||% 0.5) +
        annotate("text", 
                 x = ann$x_text, y = ann$y_text, 
                 label = ann$label, 
                 size = ann$text_size %||% 5, 
                 hjust = ann$hjust,
                 color = ann$text_color %||% "black")
    }
  }
  
  p <- p +
    scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, 0.2),
      labels = seq(0, 1, 0.2)
    ) +
    scale_x_continuous(
      breaks = timestamp_positions,
      labels = timestamp_labels,
      limits = c(0.5, n + 0.5)
    ) +
    labs(
      title = method_name,
      x = NULL,
      y = if(show_y_title) "Selection Frequency" else NULL
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 22, face = "bold"),
      axis.title.y = if(show_y_title) element_text(size = 18, face = "bold") else element_blank(),
      axis.text.y = element_text(size = 18),
      axis.text.x = element_text(size = 18, face = "bold"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_line(color = "gray85", linewidth = 0.5),
      plot.margin = margin(t = 30, r = 5, b = 10, l = if(show_y_title) 10 else 5)
    )
  
  return(p)
}

`%||%` <- function(a, b) if (!is.null(a)) a else b

gray_regions_1 <- list(
  list(xmin = 3, xmax = 7, alpha = 0.3, fill = "gray"),
  list(xmin = 24, xmax = 27, alpha = 0.3, fill = "gray"),
  list(xmin = 39, xmax = 45, alpha = 0.3, fill = "gray")
)

annotations_1 <- list(
  # tightening cycle
  list(x_start = 10, x_end = 7.3, y = 0.6, 
       x_text = 10.5, y_text = 0.6, 
       label = "Tightening cycle", hjust = 0,
       text_size = 6, linewidth = 0.5),
  # supply-side structural reforms
  list(x_start = 21, x_end = 23.7, y = 0.95, 
       x_text = 20.5, y_text = 0.92, 
       label = "Supply-side\nstructural reforms", hjust = 1,
       text_size = 5.5, linewidth = 0.5),
  # COVID-19
  list(x_start = 36, x_end = 38.7, y = 0.95, 
       x_text = 35.7, y_text = 0.95, 
       label = "COVID-19", hjust = 1,
       text_size = 5.3, linewidth = 0.5)
)

gray_regions_2 <- list(
  list(xmin = 3, xmax = 7, alpha = 0.3, fill = "gray"),
  list(xmin = 39, xmax = 45, alpha = 0.3, fill = "gray")
)

annotations_2 <- list(
  # tightening cycle
  list(x_start = 13.3, x_end = 7.3, y = 0.97, 
       x_text = 13.5, y_text = 0.97, 
       label = "Tightening cycle", hjust = 0,
       text_size = 6, linewidth = 0.5),
  # structural reforms
  list(x_start = 37, x_end = 40, y = 0.94, 
       x_text = 36.5, y_text = 0.94, 
       label = "COVID-19", hjust = 1,
       text_size = 6, linewidth = 0.5)
)

gray_regions_3 <- list(
  list(xmin = 3, xmax = 7, alpha = 0.3, fill = "gray")
)

annotations_3 <- list(
  # tightening cycle
  list(x_start = 10, x_end = 5.6, y = 0.91, 
       x_text = 10.5, y_text = 0.91, 
       label = "Tightening cycle", hjust = 0,
       text_size = 6, linewidth = 0.5)
)

p1 <- plot_frequency_bar(df, "frequency.modelxt", "Model-Xt", 
                         method_colors["Model-Xt"], 
                         show_y_title = TRUE,
                         gray_regions = gray_regions_1,
                         annotations = annotations_1)

p2 <- plot_frequency_bar(df, "frequency0", "TSKI (q=0)", 
                         method_colors["TSKI0"], 
                         show_y_title = FALSE,
                         gray_regions = gray_regions_2,
                         annotations = annotations_2)

p3 <- plot_frequency_bar(df, "frequency1", "TSKI (q=1)", 
                         method_colors["TSKI1"], 
                         show_y_title = FALSE,
                         gray_regions = gray_regions_3,
                         annotations = annotations_3)

combined_plot <- (p1 | p2 | p3) +
  plot_annotation(
    theme = theme(plot.title = element_blank())
  ) +
  plot_layout(guides = "collect")


# ggsave("fig/frequency_window.pdf", combined_plot,
#        width = 22, height = 7, dpi = 350)

print(combined_plot)




# ---Figure 4---

R <- 100
freq_modelxt <- rowSums(counter.R.covariate.modelxt) / R
freq_tski0 <- rowSums(counter0.R.covariate) / R
freq_tski1 <- rowSums(counter1.R.covariate) / R


library(ggplot2)
library(dplyr)
library(forcats)
library(patchwork)

category_colors <- c(
  "Prices" = "#E41A1C",           
  "Money and Credit" = "#377EB8",  
  "Interest and Exchange Rates" = "#4DAF4A",  
  "Nominal and Real Macroeconomic Aggregates" = "#984EA3",  
  "Employment, Wages and Population" = "#FF7F00"
)
category_order <- c(
  "Prices",
  "Money and Credit",
  "Interest and Exchange Rates",
  "Nominal and Real Macroeconomic Aggregates",
  "Employment, Wages and Population"
)

# ==================== Define categories for every variable ====================

variable_categories_named <- c(
  # Prices
  "RetailPriceIndex" = "Prices",
  "PPI" = "Prices",
  "GDPDeflator" = "Prices",
  "CPriceExHousing" = "Prices",
  "FAIPriceIndex" = "Prices",
  "GFCFPriceIndex" = "Prices",
  "RatioGFCFPrice2CPI" = "Prices",
  "FAInvPrice" = "Prices",
  "GFCFPrice" = "Prices",

  # Money and Credit
  "ReserveMoney" = "Money and Credit",
  "M0" = "Money and Credit",
  "M2" = "Money and Credit",
  "logM2" = "Money and Credit",
  "BankLoansMLT" = "Money and Credit",
  "NewBankLoansNFEST" = "Money and Credit",
  "NewBankLoansNFESTBF" = "Money and Credit",
  "NewBankLoansNFEMLT" = "Money and Credit",
  "BankLoansTotal" = "Money and Credit",
  "BankLoansST" = "Money and Credit",
  "NonFinBusinessLoans" = "Money and Credit",
  "EntrustedLoans" = "Money and Credit",
  "TrustedLoans" = "Money and Credit",
  "BankAccts" = "Money and Credit",
  "ShowdowBanking" = "Money and Credit",
  "AggFinancing" = "Money and Credit",
  "ratioNewLoansNFEST2GDP" = "Money and Credit",
  "ratioNewLoansNFESTBF2GDP" = "Money and Credit",
  "ratioNewLoansNFEMLT2GDP" = "Money and Credit",

  # Interest and Exchange Rates
  "RRR" = "Interest and Exchange Rates",
  "ARR" = "Interest and Exchange Rates",
  "ERR" = "Interest and Exchange Rates",
  "R3mDeposit" = "Interest and Exchange Rates",
  "R1dRepo" = "Interest and Exchange Rates",
  "R7dRepo" = "Interest and Exchange Rates",
  "LendingRatePBC1year" = "Interest and Exchange Rates",
  "DepositRatePBC1year" = "Interest and Exchange Rates",

  # Nominal and Real Macroeconomic Aggregates
  "NominalRetailGoodsC" = "Nominal and Real Macroeconomic Aggregates",
  "NominalFAI" = "Nominal and Real Macroeconomic Aggregates",
  "NominalGDP" = "Nominal and Real Macroeconomic Aggregates",
  "NominalNetExports" = "Nominal and Real Macroeconomic Aggregates",
  "NominalExportsGoods" = "Nominal and Real Macroeconomic Aggregates",
  "NominalImportsGoods" = "Nominal and Real Macroeconomic Aggregates",
  "NominalHHC" = "Nominal and Real Macroeconomic Aggregates",
  "NominalGovtC" = "Nominal and Real Macroeconomic Aggregates",
  "NominalGCF" = "Nominal and Real Macroeconomic Aggregates",
  "NominalInvty" = "Nominal and Real Macroeconomic Aggregates",
  "NominalGFCF" = "Nominal and Real Macroeconomic Aggregates",
  "NominalGovtGFCF" = "Nominal and Real Macroeconomic Aggregates",
  "NominalHHGFCF" = "Nominal and Real Macroeconomic Aggregates",
  "NominalGDPva" = "Nominal and Real Macroeconomic Aggregates",
  "logrealHHC" = "Nominal and Real Macroeconomic Aggregates",
  "logrealHHC_nipa" = "Nominal and Real Macroeconomic Aggregates",
  "logrealGDP_nipa" = "Nominal and Real Macroeconomic Aggregates",
  "logrealGDP_va" = "Nominal and Real Macroeconomic Aggregates",
  "RealGDPva" = "Nominal and Real Macroeconomic Aggregates",
  "RealEstateDomesticLoanFAI" = "Nominal and Real Macroeconomic Aggregates",
  "ResidentialInvestment" = "Nominal and Real Macroeconomic Aggregates",
  "InvRETotal" = "Nominal and Real Macroeconomic Aggregates",

  # Employment, Wages and Population
  "AvgNominalWage" = "Employment, Wages and Population",
  "Employment" = "Employment, Wages and Population",
  "pop" = "Employment, Wages and Population",
  "NonConstrEmp" = "Employment, Wages and Population",
  "ConstrEmp" = "Employment, Wages and Population",
  "NonConstrWage" = "Employment, Wages and Population",
  "ConstrWage" = "Employment, Wages and Population",
  "NSTRGFCF" = "Employment, Wages and Population",
  "NRESSTRGFCF" = "Employment, Wages and Population"
)


var_names_list <- names(variable_categories_named)

n_vars <- length(freq_modelxt)

category_names <- c(
  "Prices" = "Prices",
  "Money and Credit" = "Money and Credit",
  "Interest and Exchange Rates" = "Interest and Exchange Rates",
  "Nominal and Real Macroeconomic Aggregates" = "Nominal and Real\nMacroeconomic Aggregates",
  "Employment, Wages and Population" = "Employment,\nWages and Population"
)

df_original <- data.frame(
  var_name = var_names_list,
  modelxt = freq_modelxt,
  tski0 = freq_tski0,
  tski1 = freq_tski1,
  category = variable_categories_named
)

df_sorted_base <- df_original %>%
  mutate(category = factor(category, levels = category_order)) %>%
  group_by(category) %>%
  arrange(desc(modelxt), .by_group = TRUE) %>%
  ungroup() %>%
  mutate(
    sorted_id = row_number(),
    category = factor(category, levels = category_order) 
  )

sorted_var_order <- df_sorted_base$var_name
sorted_categories <- df_sorted_base$category


df_tski0_sorted <- df_original %>%
  mutate(
    var_name = factor(var_name, levels = sorted_var_order),
    category = factor(variable_categories_named, levels = category_order)
  ) %>%
  arrange(var_name) %>%
  mutate(
    sorted_id = row_number(),
    category = sorted_categories,
    category = factor(category, levels = category_order)
  )

df_tski1_sorted <- df_original %>%
  mutate(
    var_name = factor(var_name, levels = sorted_var_order),
    category = factor(variable_categories_named, levels = category_order)
  ) %>%
  arrange(var_name) %>%
  mutate(
    sorted_id = row_number(),
    category = sorted_categories,
    category = factor(category, levels = category_order)
  )

plot_frequency_bar <- function(data, y_col, method_name, show_y_title = FALSE) {

  max_id <- max(data$sorted_id)

  p <- ggplot(data, aes(x = sorted_id, y = .data[[y_col]], fill = category)) +
    geom_col(width = 0.8, alpha = 0.8) +
    scale_fill_manual(
      values = category_colors,
      labels = category_names,
      guide = "none"
    ) +
    scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, 0.2),
      labels = seq(0, 1, 0.2)
    ) +
    scale_x_continuous(
      breaks = NULL,
      limits = c(0.5, max_id + 0.5)
    ) +
    labs(
      title = method_name,
      x = NULL,
      y = if(show_y_title) "Selection Frequency" else NULL
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 22, face = "bold"),
      axis.title.y = if(show_y_title) element_text(size = 18, face = "bold") else element_blank(),
      axis.text.y = element_text(size = 18),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(color = "gray85", linewidth = 0.5),
      panel.grid.minor = element_blank(),
      panel.background = element_blank(),
      plot.margin = margin(t = 10, r = 5, b = 10, l = if(show_y_title) 10 else 5)
    )

  return(p)
}

p1 <- plot_frequency_bar(df_sorted_base, "modelxt", "Model-Xt", show_y_title = TRUE)
p2 <- plot_frequency_bar(df_tski0_sorted, "tski0", "TSKI (q=0)", show_y_title = FALSE)
p3 <- plot_frequency_bar(df_tski1_sorted, "tski1", "TSKI (q=1)", show_y_title = FALSE)

legend_data <- data.frame(
  category = factor(category_order, levels = category_order)
)

legend_plot <- ggplot(legend_data, aes(x = 1, y = 1, fill = category)) +
  geom_col() +
  scale_fill_manual(
    values = category_colors,
    labels = category_names,
    name = "Variable Category"
  ) +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 24, face = "bold"),
    legend.text = element_text(size = 24, lineheight = 1.2),
    legend.spacing.x = unit(0.5, "cm"),
    legend.key.size = unit(0.8, "cm")
  )

legend_only <- get_legend(legend_plot)

combined_plot <- (p1 | p2 | p3) / legend_only +
  plot_layout(heights = c(5, 0.8))

# ggsave("fig/frequencies.pdf", combined_plot,
#        width = 22, height = 8, dpi = 350)

print(combined_plot)



# ---Figure D.1---
start_idx <- 43
end_idx <- 86

time_breaks_sub <- c(1, 24, 44)
time_labels_sub <- c("2010Q2", "2016Q1", "2021Q4")

var_names <- final_data_list$metadata$selected_vars
var_index1 <- which(var_names %in% "NominalGDPva")
nominal_gdp_va <- X[, var_index1]

var_index2 <- which(var_names %in% "BankLoansTotal")
bank_loans_total <- X[, var_index2]

y_sub <- y[start_idx:end_idx]
nominal_gdp_va_sub <- nominal_gdp_va[start_idx:end_idx]
bank_loans_total_sub <- bank_loans_total[start_idx:end_idx]

df_plot <- data.frame(
  index = 1:length(y_sub),
  NominalGDPva = nominal_gdp_va_sub,
  BankLoansTotal = bank_loans_total_sub,
  Inflation = y_sub
)

df_long <- df_plot %>%
  pivot_longer(cols = c("NominalGDPva", "BankLoansTotal", "Inflation"),
               names_to = "variable",
               values_to = "value") %>%
  mutate(variable = factor(variable, levels = c("Inflation", "NominalGDPva", "BankLoansTotal")))

plot_combined <- ggplot(df_long, aes(x = index, y = value, color = variable)) +
  geom_line(linewidth = 0.8) +
  theme_minimal() +
  coord_cartesian(ylim = c(-7, 7)) +
  theme(
    axis.text.x = element_text(size = 18, face = 'bold'),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title = element_blank(),
    legend.position = "top",
    legend.title = element_blank(),
    legend.text = element_text(size = 20, face = 'bold'),
    legend.key.size = unit(1.2, "cm"),
    legend.spacing.x = unit(0.3, "cm")
  ) +
  scale_color_manual(values = c("Inflation" = "black",
                                "NominalGDPva" = "firebrick",
                                "BankLoansTotal" = "#377EB8")) +
  scale_x_continuous(
    breaks = time_breaks_sub,
    labels = time_labels_sub
  )

# ggsave('fig/addition_variable.pdf', plot_combined,
#        width = 12, height = 5, dpi = 350)

print(plot_combined)
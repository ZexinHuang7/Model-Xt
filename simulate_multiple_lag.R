# Tables E.2-E.6. Run from the repository root.
# Rscript simulate_multiple_lag.R [reps] [seed] [cores] [output-directory]
# Change the sample sizes, correlations, or t5 ASDP mode in the block below.
args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1L) as.integer(args[1L]) else 100L
seed <- if (length(args) >= 2L) as.integer(args[2L]) else 2026L
cores <- if (length(args) >= 3L) as.integer(args[3L]) else 1L
out_root <- if (length(args) >= 4L) args[4L] else "results/multiple_lag"
sample_sizes <- c(200L, 500L, 1000L)
correlations <- c(0.2, 0.5, 0.8)
rho_start <- 0.2
rho_end <- 0.8
t_asdp_mode <- "template"
fdr <- 0.2

stopifnot(all(is.finite(c(reps, seed, cores))), min(reps, seed, cores) > 0L)
designs <- data.frame(model = c("ARX", "SETARX", "SETARX"), iota = c(0, 0, 5))
scenarios <- rbind(
  expand.grid(family = "stationary", innovation = c("gaussian", "student_t5"),
              n = sample_sizes, eta = correlations, stringsAsFactors = FALSE),
  expand.grid(family = "locally_stationary", innovation = "gaussian",
              n = sample_sizes, eta = rho_start, stringsAsFactors = FALSE)
)
settings <- merge(scenarios, designs, by = NULL)
settings$table <- with(settings, ifelse(family == "locally_stationary", "E.4",
  ifelse(innovation == "gaussian", ifelse(model == "ARX", "E.2", "E.3"),
         ifelse(model == "ARX", "E.5", "E.6"))))
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
out_root <- normalizePath(out_root, winslash = "/")
rscript <- file.path(R.home("bin"), "Rscript")

tables <- lapply(seq_len(nrow(settings)), function(i) {
  row <- settings[i, ]
  oracle <- switch(row$table, E.2 = "approx_gaussian_oracle", E.5 = "approx_t_oracle", NULL)
  methods <- c("approx_isee", oracle, "tski_q0", "tski_q1", "tski_q2", "modelx", "modelx_plus")
  options <- c(family = row$family, innovation = row$innovation, model = row$model,
               n = row$n, eta = row$eta, iota = row$iota, reps = reps, seed = seed,
               cores = cores, fdr = fdr, "rho-start" = rho_start, "rho-end" = rho_end,
               "t-asdp-mode" = t_asdp_mode, "out-root" = out_root,
               methods = paste(methods, collapse = ","))
  arguments <- as.vector(rbind(paste0("--", names(options)), shQuote(unname(options))))
  status <- system2(rscript, c("functions/multiple_lag_asdp.R", arguments))
  if (status != 0L) stop("Multiple-lag setting failed at row ", i)
  fmt <- function(x) gsub(".", "p", as.character(x), fixed = TRUE)
  rho <- if (row$family == "stationary") paste0("rho", fmt(row$eta)) else
    paste0("rho", fmt(rho_start), "to", fmt(rho_end))
  parts <- c(row$family, row$model, row$innovation, paste0("n", row$n), rho)
  if (row$model == "SETARX") parts <- c(parts, paste0("iota", row$iota))
  summary <- read.csv(file.path(out_root, paste(parts, collapse = "_"), "summary.csv"))
  if (nrow(summary) != length(methods) || any(summary$R != reps)) {
    stop("Incomplete or incompatible summary for setting ", i, ". Check reps and output directory.")
  }
  cbind(row[rep(1L, nrow(summary)), c("table", "family", "innovation", "model", "n", "eta", "iota")],
        summary)
})
for (table in unique(settings$table)) {
  rows <- settings$table == table
  write.csv(do.call(rbind, tables[rows]), file.path(out_root, paste0("table_", table, ".csv")),
            row.names = FALSE)
}

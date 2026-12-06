#!/usr/bin/env Rscript
# Rebuild verified inputs and plots in a NEW directory, preserving this delivery.
options(stringsAsFactors = FALSE)
stopifnot(as.character(getRversion()) == "4.4.1")
arg_full <- commandArgs(trailingOnly = FALSE)
script_file <- sub("^--file=", "", arg_full[grepl("^--file=", arg_full)])
stopifnot(length(script_file) == 1L)
script_dir <- dirname(normalizePath(script_file, mustWork = TRUE))
args <- commandArgs(trailingOnly = TRUE)
project <- if (length(args) >= 1L) args[1L] else "G:/2026_ME/codex_result2"
destination <- if (length(args) >= 2L) args[2L] else file.path(
  script_dir, paste0("reproduction_", format(Sys.time(), "%Y%m%d_%H%M%S")))
if (dir.exists(destination) && length(list.files(destination, all.files = TRUE,
                                                no.. = TRUE)) > 0L) {
  stop("Refusing to overwrite a non-empty directory: ", destination)
}
dir.create(destination, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(destination, "qa"), showWarnings = FALSE)
rscript <- file.path(R.home("bin"), "Rscript.exe")
stopifnot(file.exists(rscript))
run <- function(script, arguments, log_file) {
  status <- system2(rscript, c(shQuote(file.path(script_dir, script)),
                              vapply(arguments, shQuote, character(1))),
                    stdout = log_file, stderr = log_file)
  if (!identical(status, 0L)) stop("R execution failed; inspect ", log_file)
}
run("Figure7_prepare_verified_inputs.R", c(project, destination),
    file.path(destination, "qa", "Preparation_run_log.txt"))
run("Figure7_integrated_ecology.R",
    c(file.path(destination, "verified_inputs"), file.path(destination, "results")),
    file.path(destination, "qa", "Plotting_run_log.txt"))
message("Rebuilt data and figures: ", normalizePath(destination))
message("The automated source audit is complete. A new reproduction still requires ",
        "independent checks and visual review; do not copy a prior visual-QC claim.")

# Renders Main Figures 1-6 and Supplementary Figures S1-S6 (PDF + SVG + 600 dpi PNG)

resolve_root <- function() {
  env_r <- Sys.getenv("R1_FIG_ROOT", unset = "")
  if (nzchar(env_r) && dir.exists(env_r)) return(normalizePath(env_r, winslash = "/"))
  cmd <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(cmd) > 0) return(dirname(dirname(normalizePath(sub("^--file=", "", cmd[1]), winslash = "/"))))
  normalizePath(".", winslash = "/")
}

root_dir <- resolve_root()
Sys.setenv(R1_FIG_ROOT = root_dir)
code_dir <- file.path(root_dir, "scripts")

scripts <- c(
  "fig1_global_architecture.R",
  "fig2_pain_construct.R",
  "fig3_clinical_grid.R",
  "fig4_source_robustness.R",
  "fig5_local_lava.R",
  "fig6_functional_context.R",
  "figS1_precision_cfa_marginal1M.R",
  "figS2_mr_mrlap.R",
  "figS3_lava_full_coverage.R",
  "figS4_cortex_gtex_nsens.R",
  "figS5_coloc_cartilage.R",
  "figS6_scdrs_transparency.R",
  "figS7_gwas_manhattan_locuszoom.R"
)

cat("Rendering manuscript figures\n")
cat("Root:", root_dir, "\n")
t0 <- Sys.time()

for (sc in scripts) {
  sp <- file.path(code_dir, sc)
  cat(sprintf("\n[%s] Running %s ...\n", format(Sys.time(), "%H:%M:%S"), sc))
  t_s <- Sys.time()
  status <- system2(
    command = file.path(R.home("bin"), "Rscript"),
    args = c("--vanilla", shQuote(sp)),
    stdout = "", stderr = ""
  )
  dt <- as.numeric(difftime(Sys.time(), t_s, units = "secs"))
  if (status != 0L) stop(sprintf("FAILED: %s (exit code %d)", sc, status))
  cat(sprintf("  OK (%.1fs)\n", dt))
}

# Capture complete R & package dependency versions
pkgs <- c("ggplot2","data.table","dplyr","tidyr","scales","patchwork","cowplot",
          "svglite","ragg","grid","ggrepel","ComplexHeatmap","circlize",
          "ggalluvial","ggdist","distributional","ggridges","ggraph","igraph",
          "tibble","tidyverse","magrittr")
pkg_ver <- sapply(pkgs, function(p) if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "NOT_INSTALLED")
si_lines <- c(
  "R session and package versions",
  paste("Timestamp:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  paste("R version:", R.version.string),
  paste("Platform:", R.version$platform),
  paste("Root:", root_dir),
  "",
  "--- Package Versions ---",
  sprintf("%-18s %s", names(pkg_ver), unname(pkg_ver)),
  "",
  "--- sessionInfo() ---",
  capture.output(sessionInfo())
)
writeLines(si_lines, file.path(code_dir, "SESSION_INFO.txt"))
cat(sprintf("\n=== ALL 12 FIGURES BUILT SUCCESSFULLY in %.1fs ===\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))

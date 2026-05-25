# install_deps.R
#
# Install all R-package dependencies required to reproduce PERSIST.
# Tested on R 4.3.2 (macOS / Linux).
#
# Usage:
#   Rscript install_deps.R
#
# After this completes, sessionInfo() should report all of the packages listed
# under `pkgs_required` below.

# ---- CRAN packages ---------------------------------------------------------
pkgs_required <- c(
  "Matrix",       # sparse matrices, core linear algebra
  "data.table",   # large-table I/O and aggregation
  "ggplot2",      # plotting
  "ggrepel",      # labelled scatter plots
  "scales",       # ggplot scales
  "cowplot",      # multi-panel figures
  "survival",     # Cox proportional hazards / Kaplan-Meier
  "survminer",    # ggsurvplot
  "Seurat",       # single-cell object handling (>= 5.0)
  "SeuratObject"  # Seurat S4 class
)

missing_cran <- setdiff(pkgs_required, rownames(installed.packages()))
if (length(missing_cran) > 0) {
  message("Installing CRAN packages: ", paste(missing_cran, collapse = ", "))
  install.packages(missing_cran, repos = "https://cloud.r-project.org")
}

# ---- scFOCAL (upstream) ----------------------------------------------------
# scFOCAL is the upstream framework (Suter et al., Nat. Commun. 2026).
# PERSIST builds on it. Install from the official scFOCAL repository.
#
# If the package is on CRAN:
#   install.packages("scFOCAL")
# Otherwise install from GitHub:
#   remotes::install_github("<scfocal-author>/scFOCAL")
#
# Currently we expect the user to install scFOCAL manually following the
# upstream project's instructions. We do NOT vendor the L1000 bundle here.
if (!"scFOCAL" %in% rownames(installed.packages())) {
  message("\nNOTE: scFOCAL is not installed.")
  message("  Install it from the upstream project (Suter et al. 2026) before running")
  message("  any experiments/*/run*.R script. See README.md for guidance.\n")
}

# ---- Done ------------------------------------------------------------------
message("\nDependency check complete. Loaded R: ", R.version.string)
message("Run `sessionInfo()` to verify your environment.")

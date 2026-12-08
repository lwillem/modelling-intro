##############################################################################
# Setup check for the Health Economics course
#
# Run this script before the course to verify that your R version and all
# required packages are correctly installed.
##############################################################################

# ---- R version check --------------------------------------------------------

r_version_required = "4.1.0"

if (getRversion() < r_version_required) {
  stop(paste("R version", r_version_required, "or higher is required.",
             "You are running", getRversion(),
             "- please update R at https://cran.r-project.org"))
} else {
  message("R version OK: ", getRversion())
}

# ---- Package installation and check -----------------------------------------

# these packages are really required
required_packages = c(
  "rmarkdown",    # knitting R Markdown files
  "knitr",        # knitting engine
  "mgcv",         # gam-function for EVPPI
  "EpiDynamics"   # epidemic dynamics utilities
)

# if this package cannot be installed, we provide a workaround
optional_packages = c(
  'BCEA' # for cost-effectiveness calculations with uncertainty
)

install_if_missing = function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message("Installing: ", pkg)
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

invisible(lapply(required_packages, install_if_missing))

invisible(lapply(optional_packages, install_if_missing))

# ---- Verify required packages load ------------------------------------------

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Package '", pkg, "' could not be loaded after installation. ",
         "Please install it manually: install.packages('", pkg, "')")
  }
}
message("All required packages OK.")

# ---- Pandoc check -----------------------------------------------------------

if (!rmarkdown::pandoc_available("2.8")) {
  stop("Pandoc (>= 2.8) not found. Knit from RStudio, install pandoc, ",
       "or set RSTUDIO_PANDOC in ~/.Renviron to the pandoc folder of RStudio.")
}
message("Pandoc OK: ", rmarkdown::pandoc_version())

message("Check passed.")

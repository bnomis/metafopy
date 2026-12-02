# Installs the R side of the audit into a private library and writes the installed versions.
#
#   Rscript src/audit/r/setup.R <library-dir> <versions-json> [<packages>]
#
# With <packages> (comma-separated names), only those packages and their recursive Depends, Imports and LinkingTo (from the CRAN index) are
# installed, each at its pinned version, in the pin file's order: the fixture generators' packages are listed in src/tests/r/packages.txt.
#
# Every package is installed at the version pinned in src/audit/data/r-versions.json: metafor, metadat and gsl first, then each other package whose
# installed version differs, in the pin file's order. R itself is not installed: `audit check-r` refuses a library that differs from the pin, and the
# pin is changed by copying a run's r-versions.json over it after reviewing what the new versions change.
args <- commandArgs(trailingOnly = TRUE)
lib <- args[1]
out <- args[2]
subset <- if (length(args) >= 3 && nzchar(args[3])) strsplit(args[3], ",", fixed = TRUE)[[1]] else NULL
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = 4L)

have <- rownames(installed.packages(lib.loc = .libPaths()))
install.packages(setdiff(c("jsonlite", "remotes"), have))
pin <- jsonlite::fromJSON(file.path(here, "..", "data", "r-versions.json"), simplifyVector = FALSE)
pin[c("R", "R_platform", "R_fma")] <- NULL
first <- c("metafor", "metadat", "gsl")
# jsonlite names a package found in two library paths (a private and a system one) "name.1" for the second copy; that copy is not a package
shadow <- grepl("\\.[0-9]+$", names(pin)) & sub("\\.[0-9]+$", "", names(pin)) %in% names(pin)
pin <- pin[!shadow]
wanted <- c(intersect(first, names(pin)), setdiff(names(pin), first))
if (!is.null(subset)) {
  deps <- tools::package_dependencies(subset, db = available.packages(), which = c("Depends", "Imports", "LinkingTo"), recursive = TRUE)
  needed <- unique(c(subset, unlist(deps)))
  wanted <- wanted[wanted %in% needed]
  for (p in setdiff(needed, c(names(pin), rownames(installed.packages(priority = "base"))))) cat("NOT IN PIN:", p, "\n")
}
# install each package after the packages it needs: install_version() below does not install dependencies, so on an empty library the pin file's
# alphabetical order would put lme4 before Rcpp. Packages outside `wanted` (base ones) are ignored.
direct <- tools::package_dependencies(wanted, db = available.packages(), which = c("Depends", "Imports", "LinkingTo"), recursive = FALSE)
ordered <- character()
seen <- character()
visit <- function(p) {
  if (p %in% seen) return(invisible())
  seen <<- c(seen, p)  # marked before its dependencies, so a dependency cycle ends
  for (d in intersect(direct[[p]], wanted)) visit(d)
  ordered <<- c(ordered, p)
}
for (p in wanted) visit(p)
wanted <- ordered
installed_version <- function(p) {
  inst <- installed.packages(lib.loc = .libPaths())
  if (p %in% rownames(inst)) inst[p, "Version"] else NA_character_
}
for (p in wanted) {
  version <- pin[[p]]
  if (!identical(installed_version(p), version)) {
    try(remotes::install_version(p, version = version, upgrade = "never", dependencies = FALSE), silent = TRUE)
  }
}
inst <- installed.packages(lib.loc = .libPaths())
vers <- as.list(setNames(inst[, "Version"], inst[, "Package"]))
vers <- vers[!(names(vers) %in% rownames(installed.packages(priority = "base")))]
source(file.path(here, "common.R"))
vers <- c(vers, r_identity())
writeLines(jsonlite::toJSON(vers[order(names(vers))], auto_unbox = TRUE, pretty = TRUE), out)
failed <- Filter(function(p) !identical(installed_version(p), pin[[p]]), wanted)
for (p in failed) cat("NOT INSTALLED:", p, pin[[p]], "\n")

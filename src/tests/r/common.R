# Shared by every fixture generator in src/tests/r/: refuse to write a fixture under any R library but the pinned one, and record the library in
# the fixture's `meta`.
#
#   source("src/tests/r/common.R")
#   require_pin(c("metafor", "metadat", "jsonlite"))   # before computing anything
#   out$meta <- fixture_meta()                         # the packages given to require_pin()
#
# The pin is src/audit/data/r-versions.json, the file the audit harness checks its R library against; bin/regenerate-fixtures.sh runs the generators
# under the library src/audit/r/setup.R installs from it. Run from the repository root.

# The repository root: three levels above the generator that was run (they sit in src/tests/r/), or the working directory when R was not started
# on a script.
fixtures_script <- grep("^--file=", commandArgs(FALSE), value = TRUE)
fixtures_root <- if (length(fixtures_script) > 0L) normalizePath(file.path(dirname(sub("^--file=", "", fixtures_script[1])), "..", "..", "..")) else getwd()

# r_identity() (R's version, its platform and its fused multiply-add probe) is the audit's own; it is taken from a private environment because
# src/audit/r/common.R also defines write_json() and other names that would replace the ones the generators use.
audit_common <- new.env()
sys.source(file.path(fixtures_root, "src", "audit", "r", "common.R"), envir = audit_common)

# Packages `require_pin()` has checked in this session, in order; `fixture_meta()` records them.
fixture_packages <- character()

# Packages the caller does not want compared with the pin (a weekly run against the newest metafor): comma-separated in the environment.
unpinned_packages <- function() {
  raw <- Sys.getenv("METAFOPY_FIXTURES_UNPINNED", "")
  if (!nzchar(raw)) return(character())
  trimws(strsplit(raw, ",", fixed = TRUE)[[1]])
}

pinned_versions <- function() jsonlite::fromJSON(file.path(fixtures_root, "src", "audit", "data", "r-versions.json"), simplifyVector = FALSE)

installed_version <- function(package) {
  if (requireNamespace(package, quietly = TRUE)) utils::packageDescription(package)$Version else "not installed"
}

# The BLAS this R calls, as a path: extSoftVersion() names it, and sessionInfo() does where that is empty.
blas_path <- function() {
  path <- unname(extSoftVersion()["BLAS"])
  if (is.na(path) || !nzchar(path)) path <- sessionInfo()$BLAS
  if (is.null(path) || length(path) == 0L || is.na(path)) "" else as.character(path)
}

# The basename of the BLAS library, recorded in a fixture's `meta` as `R_blas`.
blas_name <- function() basename(blas_path())

# Stops unless R uses its own reference BLAS (libRblas), whatever the pin: an optimised BLAS (OpenBLAS, Accelerate) sums in another order and moves
# optimiser-driven results by 1e-6 to 1e-3, so fixtures from one BLAS cannot be compared with fixtures from another. Also stops unless R's version,
# its fused multiply-add probe and the version of each of `packages` equal the pin, naming every difference. The platform is not compared.
require_pin <- function(packages) {
  pin <- pinned_versions()
  identity <- audit_common$r_identity()
  skip <- unpinned_packages()
  problems <- character()
  if (!startsWith(blas_name(), "libRblas")) problems <- c(problems, sprintf("BLAS %s, the oracle uses R's reference BLAS (libRblas)", blas_path()))
  for (name in c("R", "R_fma")) {
    if (!identical(identity[[name]], pin[[name]])) problems <- c(problems, sprintf("%s %s, pin %s", name, identity[[name]], pin[[name]]))
  }
  for (package in setdiff(packages, skip)) {
    have <- installed_version(package)
    want <- pin[[package]]
    if (is.null(want)) problems <- c(problems, sprintf("%s %s, not in the pin", package, have))
    else if (!identical(have, want)) problems <- c(problems, sprintf("%s %s, pin %s", package, have, want))
  }
  if (length(problems) > 0L) {
    stop("not writing a fixture under a library that differs from src/audit/data/r-versions.json:\n  ", paste(problems, collapse = "\n  "),
         "\nbin/regenerate-fixtures.sh runs the generators under the pinned library installed by src/audit/r/setup.R", call. = FALSE)
  }
  fixture_packages <<- union(fixture_packages, packages)
  invisible(NULL)
}

# list(R, R_platform, R_fma, R_blas, <package> = <version> for each package given to require_pin()) for a fixture's `meta`, plus `unpinned` (a list of the
# packages that were not compared) when METAFOPY_FIXTURES_UNPINNED is set.
fixture_meta <- function(packages = fixture_packages) {
  meta <- audit_common$r_identity()
  meta$R_blas <- blas_name()
  for (package in packages) meta[[package]] <- installed_version(package)
  skip <- unpinned_packages()
  if (length(skip) > 0L) meta$unpinned <- as.list(skip)
  meta
}

# fixture_meta() for a generator that writes without auto_unbox: every scalar unboxed, and `unpinned` a flat JSON array of scalars (jsonlite::unbox() refuses
# a list, so unboxing every element stops the scheduled run, which sets METAFOPY_FIXTURES_UNPINNED).
fixture_meta_unboxed <- function(packages = fixture_packages) {
  lapply(fixture_meta(packages), function(value) if (is.list(value)) lapply(value, jsonlite::unbox) else jsonlite::unbox(value))
}

# PRIMARY2 cost-effectiveness model, R re-implementation
# Location of the reference results of the original implementation (Python model v6), used by the tests and
# by run_psa.R --python-draws. Searched in this order:
#   1. environment variable PRIMARY2_REFERENCE_DIR (one folder with all files)
#   2. tests/reference_python_v6/ (repository layout; draws stored gzip-compressed)
#   3. project layout: ../02_Modell_v6/primary2_cea/results/ and reference/python_v6/

reference_dirs <- function(root = ".") {
  env <- Sys.getenv("PRIMARY2_REFERENCE_DIR", unset = "")
  repo <- file.path(root, "tests", "reference_python_v6")
  if (nzchar(env)) {
    d <- list(results = env, draws = env)
  } else if (file.exists(file.path(repo, "summary.json"))) {
    d <- list(results = repo, draws = repo)
  } else {
    d <- list(results = file.path(root, "..", "02_Modell_v6", "primary2_cea", "results"),
              draws = file.path(root, "reference", "python_v6"))
  }
  if (!file.exists(file.path(d$results, "summary.json")))
    stop("Reference results of the Python model v6 not found; set PRIMARY2_REFERENCE_DIR")
  lapply(d, normalizePath, mustWork = FALSE)
}

# Read `name` (e.g. "psa_draws.csv") from `dir`, also if stored as `name.gz`
read_ref_csv <- function(dir, name, ...) {
  f <- file.path(dir, name)
  if (!file.exists(f) && file.exists(paste0(f, ".gz"))) f <- paste0(f, ".gz")
  if (!file.exists(f)) stop("reference file not found: ", file.path(dir, name))
  utils::read.csv(f, ...)
}

has_ref_draws <- function(dir) {
  any(file.exists(file.path(dir, c("psa_draws.csv", "psa_draws.csv.gz"))))
}

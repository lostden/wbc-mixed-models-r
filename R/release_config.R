# Public input plumbing. Real data and exclusion membership are never bundled.
public_exclusions <- function() {
  p <- Sys.getenv("WBC_EXCLUSION_FILE")
  if (!nzchar(p) || !file.exists(p)) {
    stop("Set WBC_EXCLUSION_FILE to an authorized local CSV with an id column; an empty CSV is allowed.")
  }
  x <- read.csv(p, colClasses = "character")
  stopifnot("id" %in% names(x), !anyNA(x$id), !anyDuplicated(x$id))
  x$id
}

public_expected <- function(name) {
  key <- paste0("WBC_EXPECTED_", toupper(name))
  x <- suppressWarnings(as.numeric(Sys.getenv(key)))
  if (length(x) != 1L || !is.finite(x) || x < 0) {
    stop("Supply the verified local count via ", key)
  }
  x
}

# Future assignment: rank membership alone cannot restore an unsuitable zone.
# Keep reference-period reconstruction independent of this future-only rule.
eco_topk_rule_version <- "future-topk-own-suitability-v1"
eco_topk_threshold <- 0.4

eco_topk_eligible <- function(reference, ranked_zone, ranked_suitability, k,
                              threshold = eco_topk_threshold) {
  if (length(k) != 1L || is.na(k) || k < 1L || k != as.integer(k) ||
      k > terra::nlyr(ranked_zone) || k > terra::nlyr(ranked_suitability) ||
      !terra::compareGeom(reference, ranked_zone, stopOnError = FALSE) ||
      !terra::compareGeom(reference, ranked_suitability, stopOnError = FALSE)) {
    stop("Incompatible future Top-k ranks, suitability or reference raster.")
  }
  hit <- terra::ifel(is.na(reference), FALSE, FALSE)
  for (j in seq_len(k)) {
    zone <- ranked_zone[[j]]
    suit <- ranked_suitability[[j]]
    one <- terra::ifel(is.na(reference) | is.na(zone) | is.na(suit), FALSE,
                       zone == reference & suit >= threshold)
    hit <- hit | one
  }
  hit
}

eco_topk_milestone <- function(stage, detail = "") {
  line <- sprintf("[%s] [%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
                  stage, detail)
  cat(line, "\n"); flush.console()
  progress_file <- Sys.getenv("ECOCHINA2_PROGRESS_FILE", unset = "")
  if (nzchar(progress_file)) {
    dir.create(dirname(progress_file), recursive = TRUE, showWarnings = FALSE)
    cat(line, "\n", file = progress_file, append = TRUE)
  }
  invisible(line)
}

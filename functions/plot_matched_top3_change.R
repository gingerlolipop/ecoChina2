# Plot the primary matched Top-3 area results from script 8.
plot_matched_top3_change <- function(change_table, output_pdf, rule_version) {
  change <- as.data.frame(change_table)
  required <- c("ssp", "period", "k", "change_class", "area_km2", "future_assignment_rule")
  if (!all(required %in% names(change))) {
    stop("The matched change table must include the future assignment rule from script 8.")
  }
  change <- change[change$k == 3L, , drop = FALSE]
  periods <- c("2011-2040", "2041-2070", "2071-2100")
  scenarios <- c("SSP245", "SSP585")
  classes <- c("stable", "changed", "novel")
  indices <- cbind(match(change$change_class, classes), match(change$period, periods),
                   match(change$ssp, scenarios))
  dims <- c(length(classes), length(periods), length(scenarios))
  if (nrow(change) != prod(dims) || anyNA(indices) || anyDuplicated(as.data.frame(indices)) ||
      !all(change$future_assignment_rule %in% rule_version) ||
      any(!is.finite(change$area_km2) | change$area_km2 < 0)) {
    stop("Expected one area per class, period and SSP under the current Top-3 rule.")
  }
  area <- array(NA_real_, dim = dims)
  area[indices] <- change$area_km2
  # Columns correspond to the three periods for each SSP, in the order printed.
  dim(area) <- c(length(classes), length(periods) * length(scenarios))
  totals <- colSums(area)
  if (any(totals <= 0)) stop("Empty Top-3 comparison area.")
  pct <- 100 * sweep(area, 2, totals, "/")
  dir.create(dirname(output_pdf), recursive = TRUE, showWarnings = FALSE)
  grDevices::cairo_pdf(output_pdf, width = 7.3, height = 3.6, pointsize = 10,
                       family = "sans")
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mar = c(3.5, 0.3, 0.4, 0.5), xaxs = "i", yaxs = "i")
  y <- c(7.2, 6.2, 5.2, 3.3, 2.3, 1.3)
  colours <- c("#31666D", "#E6C691", "#1A1A1A")
  graphics::plot.new()
  graphics::plot.window(xlim = c(-21, 110), ylim = c(0.7, 9.4))
  graphics::legend(-21, 9.45, legend = c("Same ecotype", "Different ecotype", "Novel Ecosystem"),
                   fill = colours, border = NA, horiz = TRUE, bty = "n", x.intersp = 0.5)
  graphics::text(-20, c(8.08, 4.18), c("SSP2-4.5", "SSP5-8.5"), adj = 0, font = 2)
  graphics::text(-20, y, rep(periods, length(scenarios)), adj = 0)
  ticks <- seq(0, 100, by = 25)
  graphics::segments(ticks, 0.7, ticks, 7.56, col = "#DDDDDD", lwd = 0.6)
  left <- rep(0, length(y))
  for (j in seq_along(classes)) {
    right <- left + pct[j, ]
    graphics::rect(left, y - 0.29, right, y + 0.29, col = colours[j], border = NA)
    # Keep the narrow Zone 99 segments legible by labelling them to the right.
    label_x <- if (j == 3L) rep(101.5, length(y)) else (left + right) / 2
    graphics::text(label_x, y, sprintf("%.1f", pct[j, ]),
                   col = if (j == 1L) "white" else "#202020",
                   adj = if (j == 3L) 0 else 0.5, cex = 0.9)
    left <- right
  }
  graphics::axis(1, at = ticks, labels = ticks, tck = -0.016, mgp = c(0, 0.45, 0),
                 col = "#606060", col.ticks = "#606060")
  graphics::mtext("Share of evaluated area (%)", side = 1, line = 1.95,
                  at = 50, cex = 1)
  invisible(output_pdf)
}

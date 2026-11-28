results <- read.csv("Fig2H_effect_size_data.csv", fileEncoding = "UTF-8")

draw_forest <- function(results) {
  cairo_pdf("Fig2H_EffectSize.pdf", width = 6, height = 3.96, family = "sans")
  on.exit(dev.off())

  purple <- "#8A007A"
  y <- rev(seq_len(nrow(results)))
  ticks <- seq(-0.08, 0.14, by = 0.02)
  labels <- sub("^ARG-sharing ", "", results$metric)

  par(plt = c(0.18, 0.844, 0.192, 0.947), xpd = NA, mgp = c(1.5, 0.45, 0))
  plot(NA, xlim = range(ticks), ylim = c(0.70, 4.63), xaxs = "i", yaxs = "i",
       axes = FALSE, xlab = "", ylab = "")
  segments(0, 0.70, 0, 4.55, col = "#B247A1", lty = 2)
  axis(1, at = ticks, labels = sprintf("%.2f", ticks), tck = -0.018, cex.axis = 0.78, gap.axis = 0)
  mtext("Mean difference", side = 1, line = 1.4, cex = 1.15)

  segments(results$ci95_low, y, results$ci95_high, y, col = purple, lwd = 1.7)
  segments(results$ci95_low, y - 0.11, results$ci95_low, y + 0.11, col = purple, lwd = 1.5)
  segments(results$ci95_high, y - 0.11, results$ci95_high, y + 0.11, col = purple, lwd = 1.5)
  points(results$mean_difference, y, pch = 21, bg = "white", col = purple, cex = 1.05, lwd = 1.65)

  text(-0.017, y, labels, adj = 1, cex = 1.05)
  text(0.103, y, sprintf("P_BH = %.3f", results$bh_p), adj = 0, cex = 1.05)

  rect(-0.077, 4.55, 0.125, 4.87, col = "#E8E8E8", border = NA)
  text(0.024, 4.71, "Keystone\u2013ARG-sharing associations", cex = 1.1)
}

draw_forest(results)

# Figure 1S: participant flow (aggregate counts only; no individual data).
# Cohort counts (1,200 / 665 / 220 / 445 / 400 and reasons) as reported for the original cohort;
# selection 45 -> 34 -> 28 from the analytic dataset.
# Output: output/figuras/figS1_participant_flow.{png,pdf} (300 dpi PNG); an output folder may be given as argument.
library(grid)
txt <- c(
  "PICU admissions\n(n = 1,200)",
  "Invasive mechanical ventilation >24 h\n(n = 665)",
  "Clinical exclusions (n = 220)\nCentral nervous system disorders, 159\nSevere cognitive or psychiatric conditions, 32\nAbnormal neuroimaging, 19\nImmunosuppression, 10",
  "Eligible children\n(n = 445)",
  "Not included (n = 400)\nIncomplete clinical data, 125\nNo biomarker sample on day 1 or day 5, 86\n(death, extubation, or discharge before day 5)\nLogistical constraints, 189",
  "Participants with paired plasma\nsamples (n = 45)\nDay-1 status: negative screen 14;\npositive screen 20; coma 11",
  "Excluded (n = 11)\nComa on days 1 and 5\n(CAPD not assessable)",
  "Analytic sample (n = 34)\nCAPD assessable on days 1 and 5\nPositive screen: day 1, 20; day 5, 24",
  "Sensitivity analysis subset (n = 28)\nSame screening result on days 1 and 5\nChanged result (n = 6): 5 negative to positive,\n1 positive to negative")
nbold <- c(2, 2, 1, 2, 1, 2, 1, 1, 1)
box <- function(x, y, w, h, t, nb = 1, fill = "white", cex = 0.70) {
  grid.roundrect(x, y, w, h, r = unit(2, "mm"), gp = gpar(fill = fill, col = "grey25", lwd = 1.1))
  l <- strsplit(t, "\n")[[1]]; n <- length(l); sp <- 0.0185
  for (i in seq_len(n))
    grid.text(l[i], x, y + (n + 1) / 2 * sp - i * sp,
              gp = gpar(cex = cex, fontface = if (i <= nb) "bold" else "plain"))
}
arr <- function(x0, y0, x1, y1)
  grid.lines(c(x0, x1), c(y0, y1), arrow = arrow(length = unit(2.2, "mm"), type = "closed"),
             gp = gpar(fill = "grey25", col = "grey25", lwd = 1.1))
draw <- function() {
  grid.newpage()
  xm <- 0.29; xs <- 0.755; w <- 0.50; ws <- 0.45
  y <- c(0.950, 0.855, 0.745, 0.640, 0.525, 0.395, 0.295, 0.185, 0.065)
  h <- c(0.060, 0.060, 0.120, 0.060, 0.120, 0.095, 0.075, 0.085, 0.100)
  box(xm, y[1], w, h[1], txt[1], nbold[1])
  arr(xm, y[1] - h[1] / 2, xm, y[2] + h[2] / 2)
  box(xm, y[2], w, h[2], txt[2], nbold[2])
  arr(xm, y[2] - h[2] / 2, xm, y[4] + h[4] / 2)
  box(xs, y[3], ws, h[3], txt[3], nbold[3], fill = "grey95")
  arr(xm, y[3], xs - ws / 2, y[3])
  box(xm, y[4], w, h[4], txt[4], nbold[4])
  arr(xm, y[4] - h[4] / 2, xm, y[6] + h[6] / 2)
  box(xs, y[5], ws, h[5], txt[5], nbold[5], fill = "grey95")
  arr(xm, y[5], xs - ws / 2, y[5])
  box(xm, y[6], w, h[6], txt[6], nbold[6])
  arr(xm, y[6] - h[6] / 2, xm, y[8] + h[8] / 2)
  box(xs, y[7], ws, h[7], txt[7], nbold[7], fill = "grey95")
  arr(xm, y[7], xs - ws / 2, y[7])
  box(xm, y[8], w, h[8], txt[8], nbold[8])
  arr(xm, y[8] - h[8] / 2, xm, y[9] + h[9] / 2)
  box(xm, y[9], w, h[9], txt[9], nbold[9])
}
args <- commandArgs(trailingOnly = TRUE)
out <- file.path(if (length(args)) args[1] else file.path("output", "figuras"), "figS1_participant_flow")
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
pdf(paste0(out, ".pdf"), width = 7.5, height = 9.5, encoding = "ISOLatin1", title = "Figure 1S"); draw(); invisible(dev.off())
png(paste0(out, ".png"), width = 7.5, height = 9.5, units = "in", res = 300); draw(); invisible(dev.off())
cat("ok\n")

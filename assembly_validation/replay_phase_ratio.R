args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript replay_phase_ratio.R <assembly-validation-directory> <output-directory>")
}
input_dir <- normalizePath(args[[1L]], mustWork = TRUE)
output_dir <- args[[2L]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

chromosomes <- as.vector(rbind(paste0("A", 1:7, "_1"), paste0("B", 1:7, "_1")))
read_windows <- function(chromosome) {
  path <- file.path(input_dir, "phase_windows", sprintf("ont.%s.whatshap.phased.vcf.win.tsv", chromosome))
  data <- read.delim(path, stringsAsFactors = FALSE)
  data$chromosome <- chromosome
  data$phase_ratio <- pmax(data$Ratio_1_0, data$Ratio_0_1)
  data$shown <- data$Valid_Phase_Count > 100 & data$phase_ratio > 0
  data
}
windows <- do.call(rbind, lapply(chromosomes, read_windows))
shown <- windows[windows$shown, ]
examples <- shown[shown$chromosome %in% c("A2_1", "B2_1"), ]
stopifnot(nrow(windows) == 6435L, nrow(shown) == 6201L, nrow(examples) == 757L)

fields <- c("chromosome", "Start_Pos", "End_Pos", "Valid_Phase_Count", "Ratio_1_0", "Ratio_0_1", "phase_ratio")
write.table(examples[, fields], file.path(output_dir, "Fig1c_phase_points.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

summary_row <- function(chromosome, z) {
  selected <- z[z$shown, ]
  data.frame(chromosome = chromosome, archived_windows = nrow(z), displayed_windows = nrow(selected),
             median_phase_ratio = median(selected$phase_ratio), minimum_phase_ratio = min(selected$phase_ratio),
             windows_at_least_0_99 = sum(selected$phase_ratio >= 0.99))
}
summary <- do.call(rbind, lapply(chromosomes, function(x) summary_row(x, windows[windows$chromosome == x, ])))
summary <- rbind(summary, summary_row("all", windows))
write.table(summary, file.path(output_dir, "Phase_ratio_summary.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

pdf(file.path(output_dir, "Fig1c_phase_ratio_replay.pdf"), width = 7.0, height = 2.65, useDingbats = FALSE)
par(mfrow = c(2L, 1L), oma = c(3.1, 3.8, 0.2, 0.15), mar = c(0.12, 1.1, 0.2, 2.1), mgp = c(1.2, 0.35, 0), las = 1)
for (chromosome in c("B2_1", "A2_1")) {
  z <- examples[examples$chromosome == chromosome, ]
  colour <- if (chromosome == "A2_1") "#BE5341" else "#2A9485"
  plot(z$Start_Pos / 1e6, 100 * z$phase_ratio, xlim = c(0, 54), ylim = c(90, 100),
       xaxs = "i", axes = FALSE, xlab = "", ylab = "", type = "n")
  abline(h = c(90, 95, 100), v = c(0, 20, 40), col = "#E6E6E6", lwd = 0.7)
  axis(2, at = c(90, 95, 100), col.axis = colour, col.ticks = "#BBBBBB", cex.axis = 0.75, tcl = -0.23)
  if (chromosome == "A2_1") {
    axis(1, at = c(0, 20, 40), cex.axis = 0.8, tcl = -0.23)
  }
  points(z$Start_Pos / 1e6, 100 * z$phase_ratio, pch = 1, cex = 0.46, col = adjustcolor(colour, alpha.f = 0.65))
  mtext(sub("_1$", "", chromosome), side = 4, at = 99, line = 0.15, col = colour, cex = 0.77)
}
mtext("Position (Mb)", side = 1, outer = TRUE, line = 1.7, cex = 0.86)
mtext("Phase ratio (%)", side = 2, outer = TRUE, line = 1.0, las = 0, cex = 0.86)
invisible(dev.off())


out <- "reproduction_results/pipeline2/EXP05_second_run"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

png(
  file.path(out, "Venn_Fig2B_EXP05_second_run_paper_style.png"),
  width = 2200, height = 1600, res = 220, bg = "white"
)

par(mar = c(1, 1, 3, 1))
plot(
  0, 0, type = "n",
  xlim = c(-4.2, 4.2),
  ylim = c(-3.2, 3.2),
  axes = FALSE, xlab = "", ylab = "", asp = 1
)

ellipse <- function(cx, cy, a, b, angle = 0, border = "black", fill = NA, lwd = 2) {
  t <- seq(0, 2*pi, length.out = 500)
  x <- a * cos(t)
  y <- b * sin(t)
  xr <- cx + x*cos(angle) - y*sin(angle)
  yr <- cy + x*sin(angle) + y*cos(angle)
  polygon(xr, yr, border = border, col = fill, lwd = lwd)
}

# Colors close to paper
col_up1   <- adjustcolor("#9ecae1", alpha.f = 0.60)  # blue
col_down1 <- adjustcolor("#f0e68c", alpha.f = 0.65)  # khaki
col_up2   <- adjustcolor("#f4a6a6", alpha.f = 0.60)  # pink
col_down2 <- adjustcolor("#98eea0", alpha.f = 0.60)  # green

# Ellipses
ellipse(-1.55, -0.30, 2.35, 1.18,  pi/8,  border = "#5b9bd5", fill = col_up1,   lwd = 2.5)  # Acute_upregulated
ellipse(-0.55,  1.15, 2.30, 1.12,  pi/8,  border = "#c9b94f", fill = col_down1, lwd = 2.5)  # Acute_downregulated
ellipse( 0.95,  1.15, 2.30, 1.12, -pi/8,  border = "#d98080", fill = col_up2,   lwd = 2.5)  # Chronic_upregulated
ellipse( 1.90, -0.30, 2.35, 1.18, -pi/8,  border = "#78c679", fill = col_down2, lwd = 2.5)  # Chronic_downregulated

# Title
title("Pipeline 2 - EXP05 second run", cex.main = 1.45, font.main = 2)

# Labels
text(-3.10,  1.95, "Acute_upregulated",   cex = 1.00)
text(-1.00,  2.65, "Acute_downregulated", cex = 1.00)
text( 1.05,  2.65, "Chronic_upregulated", cex = 1.00)
text( 3.10,  1.95, "Chronic_downregulated", cex = 1.00)

# Numbers (second run)
text(-2.75,  0.70, "173",  cex = 1.35)   # J11 UP only
text(-1.55,  1.85, "141",  cex = 1.35)   # J11 DOWN only
text( 2.05,  1.85, "1287", cex = 1.35)   # J33 UP only
text( 3.25,  0.65, "166",  cex = 1.35)   # J33 DOWN only

text(-0.12,  1.02, "620", cex = 1.35)    # shared up
text( 1.55, -0.12, "6",   cex = 1.35)    # shared down
text( 0.52,  1.35, "2",   cex = 1.35)    # up -> down
text( 0.30, -0.55, "2",   cex = 1.35)    # down -> up

# Central zeros, like paper
zero_pos <- matrix(c(
  -0.75, 0.45,
   0.25, 0.55,
   1.15, 0.55,
  -0.05,-0.05,
   0.85,-0.05,
   0.55, 0.25
), ncol = 2, byrow = TRUE)

apply(zero_pos, 1, function(z) text(z[1], z[2], "0", cex = 1.20))

dev.off()

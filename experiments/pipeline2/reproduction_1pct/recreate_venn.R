out <- "results/pipeline2_reproduction_1pct/bioc310"

png(
  file.path(out, "Venn_Fig2B_EXP05_second_run.png"),
  width = 1800, height = 1400, res = 220,
  bg = "white"
)

par(mar = c(1, 1, 3, 1))

plot(
  0, 0, type = "n",
  xlim = c(-3.5, 3.5),
  ylim = c(-2.8, 2.8),
  asp = 1, axes = FALSE,
  xlab = "", ylab = ""
)

ellipse <- function(cx, cy, a, b, angle, color) {
  t <- seq(0, 2*pi, length.out = 500)
  x <- a*cos(t)
  y <- b*sin(t)

  polygon(
    cx + x*cos(angle) - y*sin(angle),
    cy + x*sin(angle) + y*cos(angle),
    col = adjustcolor(color, alpha.f = 0.30),
    border = color,
    lwd = 2
  )
}

# Four sets
ellipse(-0.9, 0.6, 2.3, 0.85, -pi/5, "#D95F5F")
ellipse(-0.9,-0.6, 2.3, 0.85,  pi/5, "#568BC4")
ellipse( 0.9, 0.6, 2.3, 0.85,  pi/5, "#D95F5F")
ellipse( 0.9,-0.6, 2.3, 0.85, -pi/5, "#568BC4")

# Exclusive regions
text(-2.35,  1.65, "173", cex = 1.5)
text(-2.35, -1.65, "141", cex = 1.5)
text( 2.35,  1.65, "1287", cex = 1.5)
text( 2.35, -1.65, "166", cex = 1.5)

# Intersections
text( 0,  0.85, "620", cex = 1.5)
text( 0, -0.85, "6", cex = 1.5)
text(-0.85, 0, "2", cex = 1.5)
text( 0.85, 0, "2", cex = 1.5)

# Labels
text(-2.4,  2.25, "D11 UP", font = 2, col = "#A52A2A")
text(-2.4, -2.25, "D11 DOWN", font = 2, col = "#24578A")
text( 2.4,  2.25, "D33 UP", font = 2, col = "#A52A2A")
text( 2.4, -2.25, "D33 DOWN", font = 2, col = "#24578A")

title("EXP05 - Second independent run", cex.main = 1.3)

dev.off()

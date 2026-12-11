library(VennDiagram)
library(grid)

base <- "results/pipeline2_reproduction_1pct/bioc310"
out  <- "reproduction_results/pipeline2/EXP05_second_run"

dir.create(out, recursive = TRUE, showWarnings = FALSE)

# Load EXP05 final results
d11 <- read.delim(file.path(base, "d11_no_offset_all.tsv.gz"))
d33 <- read.delim(file.path(base, "d33_no_offset_all.tsv.gz"))

# Build transcript sets
acute_up <- d11$transcript[
  !is.na(d11$padj) &
  d11$padj < 0.05 &
  d11$log2FoldChange > 1.5
]

acute_down <- d11$transcript[
  !is.na(d11$padj) &
  d11$padj < 0.05 &
  d11$log2FoldChange < -1.5
]

chronic_up <- d33$transcript[
  !is.na(d33$padj) &
  d33$padj < 0.05 &
  d33$log2FoldChange > 1.5
]

chronic_down <- d33$transcript[
  !is.na(d33$padj) &
  d33$padj < 0.05 &
  d33$log2FoldChange < -1.5
]

sets <- list(
  Acute_upregulated     = acute_up,
  Acute_downregulated   = acute_down,
  Chronic_upregulated   = chronic_up,
  Chronic_downregulated = chronic_down
)

# Silence repetitive logging
futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagramLogger")

# PNG output
png(
  filename = file.path(out, "Venn_Fig2B_EXP05_second_run_paper_style.png"),
  width = 3500,
  height = 2500,
  res = 300
)

grid.draw(venn.diagram(
  x = sets,
  filename = NULL,
  imagetype = "png",
  col = rep("black", 4),
fill = c("#9fd3f2", "#ece68a", "#f4c2c2", "#98e6a8"),
alpha = 0.6,
cex = 1.8,
fontfamily = "sans",
cat.cex = 1.2,
cat.fontfamily = "sans",
cat.col = rep("black", 4),
cat.pos = c(-20, -20, 20, 20),
cat.dist = rep(0.06, 4),
margin = 0.12
))

grid.text("A", x = unit(0.03, "npc"), y = unit(0.95, "npc"),
          gp = gpar(fontsize = 18, fontface = "bold"))

dev.off()

# PDF output
pdf(
  file = file.path(out, "Venn_Fig2B_EXP05_second_run_paper_style.pdf"),
  width = 10,
  height = 7
)

grid.draw(venn.diagram(
  x = sets,
  filename = NULL,
  imagetype = "png",
  col = rep("black", 4),
fill = c("#9fd3f2", "#ece68a", "#f4c2c2", "#98e6a8"),
alpha = 0.6,
cex = 1.8,
fontfamily = "sans",
cat.cex = 1.2,
cat.fontfamily = "sans",
cat.col = rep("black", 4),
cat.pos = c(-20, -20, 20, 20),
cat.dist = rep(0.06, 4),
margin = 0.12
))

grid.text("A", x = unit(0.03, "npc"), y = unit(0.95, "npc"),
          gp = gpar(fontsize = 14, fontface = "bold"))

dev.off()

cat("Paper-style Venn generated in:", out, "\n")

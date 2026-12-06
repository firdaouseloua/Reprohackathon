base <- "results/pipeline2_reproduction_1pct"
exp <- "experiments/pipeline2/reproduction_1pct"
out <- "plots/pipeline2_final"

dir.create(out, recursive=TRUE, showWarnings=FALSE)

# Colours used throughout the figures
up_col <- "#C44E52"
down_col <- "#4C72B0"
neutral_col <- "#BDBDBD"

# Load final EXP05 results
summary <- read.delim(
  file.path(base, "bioc310", "summary.tsv")
)

intersections <- read.delim(
  file.path(base, "bioc310", "intersections.tsv")
)

s <- subset(summary, method == "no_offset")
i <- subset(intersections, method == "no_offset")

d11 <- read.delim(
  file.path(base, "bioc310", "d11_no_offset_all.tsv.gz")
)

d33 <- read.delim(
  file.path(base, "bioc310", "d33_no_offset_all.tsv.gz")
)

p11 <- read.delim(
  file.path(exp, "paper", "published_d11.tsv")
)

p33 <- read.delim(
  file.path(exp, "paper", "published_d33.tsv")
)

# Save figures without requiring extra R packages.
save_plot <- function(name, draw, width=12, height=6) {

  pdf(
    file.path(out, paste0(name, ".pdf")),
    width=width, height=height
  )
  draw()
  dev.off()

  if (capabilities("cairo")) {

    png(
      file.path(out, paste0(name, ".png")),
      width=width, height=height,
      units="in", res=200, type="cairo"
    )
    draw()
    dev.off()
  }

  cat("Saved:", name, "\n")
}

# --------------------------------------------------
# 1. Set sizes and exclusive Venn regions
# --------------------------------------------------

paper <- c(
  789, 147, 1908, 173,
  618, 6, 2, 2
)

ours <- c(
  s$ours[s$day=="d11" & s$direction=="Upregulated"],
  s$ours[s$day=="d11" & s$direction=="Downregulated"],
  s$ours[s$day=="d33" & s$direction=="Upregulated"],
  s$ours[s$day=="d33" & s$direction=="Downregulated"],
  i$shared_up,
  i$shared_down,
  i$up_to_down,
  i$down_to_up
)

stopifnot(all(ours == c(795,150,1908,169,620,5,2,2)))

labels <- c(
  "D11 UP", "D11 DOWN",
  "D33 UP", "D33 DOWN",
  "Shared UP", "Shared DOWN",
  "UP to DOWN", "DOWN to UP"
)

comparison <- data.frame(
  category=labels,
  paper=paper,
  reproduction=ours,
  error_pct=100*abs(ours-paper)/paper
)

write.table(
  comparison,
  file.path(out, "final_comparison.tsv"),
  sep="\t", quote=FALSE, row.names=FALSE
)

exclusive <- function(x) {
  c(
    x[1]-x[5]-x[7],
    x[2]-x[6]-x[8],
    x[3]-x[5]-x[8],
    x[4]-x[6]-x[7],
    x[5:8]
  )
}

regions <- data.frame(
  region=c(
    "D11 UP only", "D11 DOWN only",
    "D33 UP only", "D33 DOWN only",
    labels[5:8]
  ),
  paper=exclusive(paper),
  reproduction=exclusive(ours)
)

regions$error_pct <- with(
  regions, 100*abs(reproduction-paper)/paper
)

write.table(
  regions,
  file.path(out, "venn_regions.tsv"),
  sep="\t", quote=FALSE, row.names=FALSE
)

# --------------------------------------------------
# Figure 1: four-set Venn / Euler comparison
# --------------------------------------------------

draw_venn <- function(x, title) {

  v <- exclusive(x)

  plot(
    0, 0,
    type="n",
    xlim=c(-2.6,2.6),
    ylim=c(-2.7,2.7),
    asp=1,
    axes=FALSE,
    xlab="", ylab="",
    main=title
  )

  colors <- c(
    "#E69F00", "#D55E00",
    "#56B4E9", "#0072B2"
  )

  symbols(
    x=c(-1,1,-1,1),
    y=c(1,1,-1,-1),
    circles=rep(1.25,4),
    inches=FALSE,
    add=TRUE,
    bg=adjustcolor(colors, alpha.f=0.25),
    fg=colors
  )

  text(
    c(-1,1,-1,1),
    c(2.45,2.45,-2.45,-2.45),
    c("D11 UP","D33 UP","D33 DOWN","D11 DOWN"),
    font=2, cex=0.9
  )

  text(
    c(-1,1,-1,1),
    c(1,1,-1,-1),
    c(v[1],v[3],v[4],v[2]),
    cex=1.6, font=2
  )

  text(
    c(0,0,-1,1),
    c(1,-1,0,0),
    c(v[5],v[6],v[7],v[8]),
    cex=1.3, font=2
  )
}

save_plot("01_venn_comparison", function() {

  par(mfrow=c(1,2), mar=c(1,1,3,1))

  draw_venn(paper, "Published Figure 2B")
  draw_venn(ours, "Reproduction - EXP05")

})

# --------------------------------------------------
# Figure 2: MA plots
# --------------------------------------------------

draw_ma <- function(r, day) {

  valid <- is.finite(r$baseMean) &
           is.finite(r$log2FoldChange)

  up <- which(
    valid & r$padj < 0.05 &
    r$log2FoldChange > 1.5
  )

  down <- which(
    valid & r$padj < 0.05 &
    r$log2FoldChange < -1.5
  )

  x <- log10(r$baseMean+1)
  y <- r$log2FoldChange

  plot(
    x[valid], y[valid],
    pch=16, cex=0.35,
    col=adjustcolor(neutral_col, 0.5),
    xlab="log10(mean normalized count + 1)",
    ylab="log2 fold change",
    main=paste("Day", day)
  )

  abline(h=c(-1.5,1.5), lty=2, col="grey40")

  points(x[up], y[up],
         col=up_col, pch=16, cex=0.5)

  points(x[down], y[down],
         col=down_col, pch=16, cex=0.5)

  legend(
    "topright",
    legend=c(
      paste("UP:",length(up)),
      paste("DOWN:",length(down)),
      "Not selected"
    ),
    col=c(up_col,down_col,neutral_col),
    pch=16, bty="n", cex=0.85
  )
}

save_plot("02_MA_plots", function() {

  par(mfrow=c(1,2), mar=c(5,5,3,1))

  draw_ma(d11,"11")
  draw_ma(d33,"33")

})

# --------------------------------------------------
# Figure 3: published vs reproduced log2FC
# --------------------------------------------------

draw_scatter <- function(p, r, day) {

  matched <- match(p$transcript, r$transcript)

  x <- p$log2FC
  y <- r$log2FoldChange[matched]

  valid <- is.finite(x) & is.finite(y)

  x <- x[valid]
  y <- y[valid]

  limits <- range(c(x,y))

  plot(
    x, y,
    xlim=limits, ylim=limits,
    asp=1,
    pch=16, cex=0.65,
    col=adjustcolor("#4C72B0",0.55),
    xlab="Published log2FC",
    ylab="Reproduced log2FC",
    main=paste("Day",day)
  )

  abline(0,1,lty=2,col="grey30",lwd=2)

  legend(
    "topleft",
    legend=c(
      paste("n =",length(x)),
      paste("Pearson =",round(cor(x,y),6)),
      paste("MAE =",round(mean(abs(x-y)),5))
    ),
    bty="n", cex=0.9
  )
}

save_plot("03_log2FC_comparison", function() {

  par(mfrow=c(1,2), mar=c(5,5,3,1))

  draw_scatter(p11,d11,"11")
  draw_scatter(p33,d33,"33")

})

# --------------------------------------------------
# Figure 4: sensitivity experiment comparison
# --------------------------------------------------

configs <- data.frame(
  experiment=c(
    "EXP04 - Original environment",
    "EXP05 - Historical environment",
    "EXP05 - Length offset",
    "EXP09 - Keep duplicates",
    "EXP11 - Beta prior",
    "EXP11 - Normal shrinkage",
    "EXP12 - Total count filter",
    "EXP12 - Replicate filter"
  ),
  directory=c(
    "historical","bioc310","bioc310",
    "keepduplicates","shrinkage","shrinkage",
    "prefiltering","prefiltering"
  ),
  method=c(
    "no_offset","no_offset","offset",
    "no_offset","betaPrior","normal_shrinkage",
    "total10","replicate10"
  ),
  stringsAsFactors=FALSE
)

configs$Jaccard_pct <- NA_real_
configs$count_error_pct <- NA_real_

for (j in seq_len(nrow(configs))) {

  t <- read.delim(
    file.path(base, configs$directory[j], "summary.tsv")
  )

  t <- t[t$method == configs$method[j], ]

  stopifnot(nrow(t) == 4)

  configs$Jaccard_pct[j] <- 100*mean(t$Jaccard)

  configs$count_error_pct[j] <-
    100*sum(abs(t$ours-t$paper))/sum(t$paper)
}

write.table(
  configs,
  file.path(out,"experiment_comparison.tsv"),
  sep="\t", quote=FALSE, row.names=FALSE
)

save_plot("04_experiment_comparison", function() {

  par(mar=c(5,15,4,3))

  values <- rev(configs$Jaccard_pct)

  cols <- rep("#A6A6A6",nrow(configs))
  cols[2] <- "#299D65"

  b <- barplot(
    values,
    names.arg=rev(configs$experiment),
    horiz=TRUE, las=1,
    col=rev(cols), border=NA,
    xlim=c(0,110),
    xlab="Mean Jaccard similarity (%)",
    main="Impact of reproducibility choices"
  )

  text(
    values+1,b,
    labels=sprintf("%.2f%%",values),
    adj=0,cex=0.85
  )

}, width=12,height=7)

# --------------------------------------------------
# Figure 5: individual relative count errors
# --------------------------------------------------

save_plot("05_relative_errors", function() {

  par(mar=c(5,11,4,3))

  errors <- comparison$error_pct

  b <- barplot(
    rev(errors),
    names.arg=rev(labels),
    horiz=TRUE, las=1,
    col=rev(ifelse(errors<=1,"#299D65","#C44E52")),
    border=NA,
    xlim=c(0,20),
    xlab="Relative count error (%)",
    main="EXP05 - Agreement with the article"
  )

  abline(v=1,lty=2,lwd=2)

  text(
    rev(errors)+0.3,b,
    labels=sprintf("%.2f%%",rev(errors)),
    adj=0,cex=0.9
  )

  legend(
    "bottomright",
    legend=c("Within 1%","Above 1%","1% tolerance"),
    fill=c("#299D65","#C44E52",NA),
    lty=c(NA,NA,2),
    bty="n"
  )

},width=10,height=6)

cat("\n===== FINAL COMPARISON =====\n")
print(comparison)

cat("\n===== VENN REGIONS =====\n")
print(regions)

cat("\n===== EXPERIMENT COMPARISON =====\n")
print(configs)

cat("\nAll final plots generated.\n")

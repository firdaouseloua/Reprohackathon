library(DESeq2)
library(tximport)

base <- "results/pipeline2_article_baseline"
out <- "experiments/pipeline2/quantitative_analysis"

fig <- file.path(out, "figures")
tab <- file.path(out, "tables")

dir.create(fig, recursive = TRUE, showWarnings = FALSE)
dir.create(tab, recursive = TRUE, showWarnings = FALSE)

# 1. Load Salmon quantification ----------------------------

files <- sort(list.files(
  file.path(base, "quantification"),
  pattern = "_quant\\.sf$",
  full.names = TRUE
))

stopifnot(length(files) == 12)

names(files) <- sub("_post.*$", "", basename(files))

stopifnot(!anyDuplicated(names(files)))

txi <- tximport(
  files,
  type = "salmon",
  txOut = TRUE,
  importer = read.delim
)

# 2. Experimental design -----------------------------------

samples <- data.frame(
  sample = names(files),
  infection = ifelse(
    grepl("^control", names(files)), "WT", "In"
  ),
  day = ifelse(
    grepl("11_day$", names(files)), "d11", "d33"
  ),
  stringsAsFactors = FALSE
)

stopifnot(all(grepl(
  "^(control|test)_group_[123]_on_(11|33)_day$",
  samples$sample
)))

group <- factor(
  paste(samples$infection, samples$day, sep = "_"),
  levels = c("WT_d11", "In_d11", "WT_d33", "In_d33")
)

stopifnot(all(table(group) == 3))

coldata <- data.frame(
  group,
  row.names = samples$sample
)

stopifnot(
  identical(rownames(coldata), colnames(txi$counts))
)

print(table(group))

write.table(
  samples,
  file.path(tab, "samples.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# 3. Run DESeq2 --------------------------------------------

dds <- DESeqDataSetFromTximport(
  txi, coldata, design = ~ group
)

dds <- DESeq(dds)

res <- list(
  d11 = as.data.frame(results(
    dds, contrast = c("group", "In_d11", "WT_d11")
  )),
  d33 = as.data.frame(results(
    dds, contrast = c("group", "In_d33", "WT_d33")
  ))
)

# 4. Selection criteria ------------------------------------

select_det <- function(r, metric = "padj",
                       alpha = 0.05, fc = 1.5,
                       inclusive = FALSE) {

  fold <- if (inclusive) {
    abs(r$log2FoldChange) >= fc
  } else {
    abs(r$log2FoldChange) > fc
  }

  is.finite(r[[metric]]) &
    is.finite(r$log2FoldChange) &
    r[[metric]] < alpha & fold
}

# Check that we reproduce the original baseline

baseline_check <- data.frame()

for (day in names(res)) {

  r <- res[[day]]

  original <- read.delim(
    file.path(base, paste0("DET_", day, ".tsv")),
    stringsAsFactors = FALSE
  )

  reproduced <- rownames(r)[select_det(r)]

  baseline_check <- rbind(
    baseline_check,
    data.frame(
      day = day,
      original = nrow(original),
      reproduced = length(reproduced),
      identical_sets = setequal(
        original$transcript, reproduced
      )
    )
  )
}

print(baseline_check)

write.table(
  baseline_check,
  file.path(tab, "baseline_validation.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

stopifnot(all(baseline_check$identical_sets))

# 5. Raw and normalized expression boxplots ----------------

sample_order <- order(
  group,
  sub(".*group_([123])_.*", "\\1", samples$sample)
)

labels <- paste0(
  group, "_",
  sub(".*group_([123])_.*", "\\1", samples$sample)
)

palette <- c(
  WT_d11 = "#4575B4",
  In_d11 = "#D98C45",
  WT_d33 = "#74ADD1",
  In_d33 = "#C94C4C"
)

cols <- palette[as.character(group)]

png(
  file.path(fig, "01_expression_boxplots.png"),
  width = 3000, height = 1500, res = 200
)

par(mfrow = c(1, 2), mar = c(8, 5, 4, 2))

boxplot(
  log2(counts(dds)[, sample_order] + 1),
  names = labels[sample_order],
  col = cols[sample_order],
  las = 2, outline = FALSE,
  main = "Before normalization",
  ylab = "log2(counts + 1)"
)

boxplot(
  log2(counts(dds, normalized = TRUE)[, sample_order] + 1),
  names = labels[sample_order],
  col = cols[sample_order],
  las = 2, outline = FALSE,
  main = "After DESeq2 normalization",
  ylab = "log2(normalized counts + 1)"
)

dev.off()

# 6. Compare statistical methods ---------------------------

comparison <- data.frame()

for (day in names(res)) {

  r <- res[[day]]

  methods <- list(
    adjusted_strict = select_det(r, "padj"),
    adjusted_inclusive = select_det(
      r, "padj", inclusive = TRUE
    ),
    raw_strict = select_det(r, "pvalue"),
    raw_inclusive = select_det(
      r, "pvalue", inclusive = TRUE
    )
  )

  for (method in names(methods)) {

    keep <- methods[[method]]

    up <- sum(
      keep & r$log2FoldChange > 0,
      na.rm = TRUE
    )

    down <- sum(
      keep & r$log2FoldChange < 0,
      na.rm = TRUE
    )

    comparison <- rbind(
      comparison,
      data.frame(
        Day = day,
        Method = method,
        UP = up,
        DOWN = down,
        Total = up + down
      )
    )
  }
}

print(comparison)

write.table(
  comparison,
  file.path(tab, "method_comparison.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

main_comparison <- comparison[
  comparison$Method %in%
    c("adjusted_strict", "raw_inclusive"), 
]

m <- matrix(
  main_comparison$Total,
  nrow = 2,
  dimnames = list(
    c("Adjusted p-value", "Raw p-value"),
    c("Day 11", "Day 33")
  )
)

png(
  file.path(fig, "02_threshold_comparison.png"),
  width = 1800, height = 1300, res = 200
)

bp <- barplot(
  m, beside = TRUE,
  col = c("#4575B4", "#D98C45"),
  ylim = c(0, max(m) * 1.25),
  main = "Impact of statistical selection",
  ylab = "Significant transcripts",
  legend.text = TRUE,
  args.legend = list(x = "topleft", bty = "n")
)

text(bp, m, labels = m, pos = 3)

dev.off()

# 7. Full threshold sensitivity analysis -------------------

sensitivity <- data.frame()

for (day in names(res)) {

  r <- res[[day]]

  for (metric in c("pvalue", "padj")) {
    for (alpha in c(0.01, 0.05, 0.1)) {
      for (fc in c(1, 1.5, 2)) {

        keep <- select_det(r, metric, alpha, fc)

        up <- sum(
          keep & r$log2FoldChange > 0,
          na.rm = TRUE
        )

        down <- sum(
          keep & r$log2FoldChange < 0,
          na.rm = TRUE
        )

        sensitivity <- rbind(
          sensitivity,
          data.frame(
            Day = day,
            Metric = metric,
            Alpha = alpha,
            Log2FC = fc,
            UP = up,
            DOWN = down,
            Total = up + down
          )
        )
      }
    }
  }
}

stopifnot(nrow(sensitivity) == 36)

write.table(
  sensitivity,
  file.path(tab, "threshold_sensitivity.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

png(
  file.path(fig, "03_threshold_sensitivity.png"),
  width = 2400, height = 2000, res = 200
)

par(mfrow = c(2, 2), mar = c(5, 5, 4, 2))

alpha_values <- c(0.01, 0.05, 0.1)
alpha_cols <- c("#4575B4", "#D98C45", "#C94C4C")

for (day in names(res)) {
  for (metric in c("padj", "pvalue")) {

    s <- sensitivity[
      sensitivity$Day == day &
        sensitivity$Metric == metric, 
    ]

    plot(
      c(1, 2), c(0, max(sensitivity$Total)),
      type = "n",
      main = paste(day, "-", metric),
      xlab = "Absolute log2 fold-change threshold",
      ylab = "Significant transcripts"
    )

    for (i in seq_along(alpha_values)) {

      a <- s[s$Alpha == alpha_values[i], ]
      a <- a[order(a$Log2FC), ]

      lines(
        a$Log2FC, a$Total,
        type = "b", pch = 19,
        lwd = 2, col = alpha_cols[i]
      )
    }

    legend(
      "topright",
      paste("Alpha =", alpha_values),
      col = alpha_cols,
      lty = 1, pch = 19, bty = "n"
    )
  }
}

dev.off()

# 8. Confusion matrices ------------------------------------
# Comparator: adjusted p < 0.05 and |log2FC| > 1.5
# Alternative: raw p < 0.05 and |log2FC| >= 1.5
#
# Missing adjusted p-values are treated as not selected
# according to the original baseline selection rule.
# A second comparison excludes these transcripts.

confusion <- data.frame()

png(
  file.path(fig, "04_confusion_matrices.png"),
  width = 2400, height = 1300, res = 200
)

par(mfrow = c(1, 2), mar = c(5, 6, 4, 2))

for (day in names(res)) {

  r <- res[[day]]

  adjusted <- select_det(r, "padj")

  raw <- select_det(
    r, "pvalue", inclusive = TRUE
  )

  valid <- is.finite(r$pvalue) &
    is.finite(r$log2FoldChange)

  universes <- list(
    all_raw_testable = valid,
    both_pvalues_available =
      valid & is.finite(r$padj)
  )

  for (universe in names(universes)) {

    keep <- universes[[universe]]

    cm <- table(
      Adjusted = factor(
        adjusted[keep], levels = c(TRUE, FALSE)
      ),
      Raw = factor(
        raw[keep], levels = c(TRUE, FALSE)
      )
    )

    TP <- cm[1, 1]
    FN <- cm[1, 2]
    FP <- cm[2, 1]
    TN <- cm[2, 2]

    confusion <- rbind(
      confusion,
      data.frame(
        Day = day,
        Universe = universe,
        TP = TP,
        TN = TN,
        FP = FP,
        FN = FN,
        Compared = sum(keep),
        Excluded = sum(!keep),
        Precision = TP / (TP + FP),
        Recall = TP / (TP + FN),
        F1 = 2 * TP / (2 * TP + FP + FN),
        Jaccard = TP / (TP + FP + FN)
      )
    )

    if (universe != "all_raw_testable") next

    plot.new()
    plot.window(xlim = c(0, 2), ylim = c(0, 2))

    for (i in 1:2) {
      for (j in 1:2) {

        rect(
          j - 1, 2 - i, j, 3 - i,
          col = if (i == j) {
            "#B3D4EF"
          } else {
            "#F5C6B0"
          },
          border = "white", lwd = 3
        )

        text(
          j - 0.5, 2.5 - i,
          format(cm[i, j], big.mark = ","),
          cex = 2
        )
      }
    }

    axis(
      1, at = c(0.5, 1.5),
      labels = c("DET", "Not DET"),
      tick = FALSE
    )

    axis(
      2, at = c(1.5, 0.5),
      labels = c("DET", "Not DET"),
      las = 1, tick = FALSE
    )

    title(
      main = paste("Threshold agreement -", day),
      xlab = "Raw p-value selection",
      ylab = "Adjusted p-value baseline"
    )
  }
}

dev.off()

print(confusion)

write.table(
  confusion,
  file.path(tab, "confusion_metrics.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# 9. Upregulated and downregulated transcripts -------------

png(
  file.path(fig, "05_up_down_transcripts.png"),
  width = 2000, height = 1300, res = 200
)

up_down <- rbind(
  main_comparison$UP,
  -main_comparison$DOWN
)

barplot(
  up_down, beside = FALSE,
  col = c("#C94C4C", "#4575B4"),
  names.arg = c(
    "d11 adjusted", "d11 raw",
    "d33 adjusted", "d33 raw"
  ),
  main = "Direction of differential expression",
  ylab = "Number of transcripts",
  ylim = c(
    min(up_down) * 1.2,
    max(up_down) * 1.2
  )
)

abline(h = 0)

legend(
  "topright",
  c("Upregulated", "Downregulated"),
  fill = c("#C94C4C", "#4575B4"),
  bty = "n"
)

dev.off()

# 10. Volcano plots ----------------------------------------

for (day in names(res)) {

  r <- res[[day]]

  adjusted <- select_det(r, "padj")

  raw <- select_det(
    r, "pvalue", inclusive = TRUE
  )

  valid <- is.finite(r$pvalue) &
    is.finite(r$log2FoldChange)

  point_col <- rep("#BDBDBD", nrow(r))

  point_col[raw] <- "#D98C45"
  point_col[adjusted] <- "#4575B4"

  png(
    file.path(fig, paste0("volcano_", day, ".png")),
    width = 1800, height = 1400, res = 200
  )

  y <- -log10(pmax(r$pvalue, 1e-300))

  plot(
    r$log2FoldChange[valid], y[valid],
    pch = 16, cex = 0.3,
    col = point_col[valid],
    main = paste("Differential expression -", day),
    xlab = "log2 fold change",
    ylab = "-log10(raw p-value)"
  )

  abline(v = c(-1.5, 1.5), lty = 2)
  abline(h = -log10(0.05), lty = 2)

  legend(
    "topright",
    c(
      "Adjusted selection",
      "Raw selection only",
      "Not selected"
    ),
    col = c("#4575B4", "#D98C45", "#BDBDBD"),
    pch = 16, bty = "n"
  )

  dev.off()
}

file.rename(
  file.path(fig, "volcano_d11.png"),
  file.path(fig, "06_volcano_d11.png")
)

file.rename(
  file.path(fig, "volcano_d33.png"),
  file.path(fig, "07_volcano_d33.png")
)

# 11. Save complete transcript-level results locally -------
# Keep large result tables outside the tracked directory.

full_out <- "results/pipeline2_quantitative_full"

dir.create(
  full_out, recursive = TRUE, showWarnings = FALSE
)

for (day in names(res)) {

  r <- res[[day]]
  r$transcript <- rownames(r)

  con <- gzfile(
    file.path(full_out, paste0(day, "_all.tsv.gz")),
    "wt"
  )

  write.table(
    r, con, sep = "\t",
    quote = FALSE, row.names = FALSE
  )

  close(con)
}

# 12. Software environment ---------------------------------

writeLines(
  capture.output(sessionInfo()),
  file.path(tab, "session_info.txt")
)

cat("\nAll Pipeline 2 quantitative figures generated.\n")

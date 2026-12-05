library(DESeq2)

base <- "results/pipeline1_team_baseline"
out <- "experiments/pipeline1/quantitative_analysis"

fig <- file.path(out, "figures")
tab <- file.path(out, "tables")

dir.create(fig, recursive = TRUE, showWarnings = FALSE)
dir.create(tab, recursive = TRUE, showWarnings = FALSE)

# 1. Load featureCounts data --------------------------------

files <- sort(list.files(
  file.path(base, "featurecount"),
  pattern = "_count.txt$",
  full.names = TRUE
))

stopifnot(length(files) == 6)

tables <- lapply(files, function(f) {
  read.delim(f, comment.char = "#", check.names = FALSE)
})

stopifnot(all(vapply(tables, function(x) {
  identical(x[[1]], tables[[1]][[1]])
}, logical(1))))

counts <- do.call(cbind, lapply(tables, function(x) {
  x[[ncol(x)]]
}))

rownames(counts) <- tables[[1]][[1]]
colnames(counts) <- sub("_count.txt$", "", basename(files))

condition <- factor(
  ifelse(grepl("^Control", colnames(counts)),
         "control", "persister"),
  levels = c("control", "persister")
)

stopifnot(sum(condition == "control") == 3,
          sum(condition == "persister") == 3)

labels <- paste0(
  ifelse(condition == "control", "C", "P"),
  sub(".*_", "", colnames(counts))
)

cols <- ifelse(condition == "control",
               "#4575B4", "#D98C45")

# 2. Mapping rates ------------------------------------------

mapping <- vapply(colnames(counts), function(sample) {
  f <- file.path(base, "bw_mapping",
                 paste0(sample, ".flagstat.txt"))

  lines <- readLines(f)

  line <- grep("^[0-9]+ \\+ [0-9]+ mapped \\(",
               lines, value = TRUE)

  stopifnot(length(line) == 1)

  as.numeric(sub(".*\\(([0-9.]+)%.*", "\\1", line))
}, numeric(1))

stopifnot(all(is.finite(mapping)))

write.table(
  data.frame(sample = colnames(counts),
             mapping_rate = mapping),
  file.path(tab, "mapping_rates.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

png(file.path(fig, "01_mapping_rates.png"),
    width = 1800, height = 1200, res = 200)

par(mar = c(5, 5, 4, 2))

bp <- barplot(
  mapping, names.arg = labels,
  col = cols, ylim = c(0, 100),
  ylab = "Mapped reads (%)",
  main = "Mapping efficiency across samples"
)

text(bp, mapping + 4,
     labels = paste0(round(mapping, 2), "%"))

legend("topright", c("Control", "Persister"),
       fill = c("#4575B4", "#D98C45"), bty = "n")

dev.off()

# 3. Run baseline DESeq2 ------------------------------------

run_deseq <- function(keep) {
  mat <- counts[, keep, drop = FALSE]

  meta <- data.frame(
    condition = condition[keep],
    row.names = colnames(mat)
  )

  dds <- DESeqDataSetFromMatrix(
    mat, meta, design = ~ condition
  )

  DESeq(dds, quiet = TRUE)
}

baseline_dds <- run_deseq(seq_len(ncol(counts)))
baseline <- as.data.frame(results(baseline_dds))

# 4. Expression boxplots ------------------------------------

png(file.path(fig, "02_expression_boxplots.png"),
    width = 2400, height = 1200, res = 200)

par(mfrow = c(1, 2), mar = c(5, 5, 4, 2))

boxplot(
  log2(counts + 1),
  names = labels, col = cols,
  outline = FALSE,
  main = "Before normalization",
  ylab = "log2(raw counts + 1)"
)

boxplot(
  log2(counts(baseline_dds, normalized = TRUE) + 1),
  names = labels, col = cols,
  outline = FALSE,
  main = "After DESeq2 normalization",
  ylab = "log2(normalized counts + 1)"
)

dev.off()

# 5. Leave-one-out experiments -----------------------------

get_deg <- function(r) {
  rownames(r)[!is.na(r$padj) & r$padj < 0.05]
}

base_deg <- get_deg(baseline)

summary <- data.frame(
  experiment = "Baseline",
  DEG = length(base_deg),
  Jaccard = 1,
  Spearman = 1,
  stringsAsFactors = FALSE
)

loo <- list()

for (i in which(condition == "control")) {

  r <- as.data.frame(results(
    run_deseq(setdiff(seq_len(ncol(counts)), i))
  ))

  r <- r[rownames(baseline), , drop = FALSE]

  loo[[labels[i]]] <- r
  deg <- get_deg(r)

  summary <- rbind(summary, data.frame(
    experiment = paste("Without", labels[i]),
    DEG = length(deg),
    Jaccard = length(intersect(base_deg, deg)) /
              length(union(base_deg, deg)),
    Spearman = cor(
      baseline$log2FoldChange,
      r$log2FoldChange,
      method = "spearman",
      use = "complete.obs"
    )
  ))
}

write.table(
  summary, file.path(tab, "leave_one_out.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

print(summary)

# 6. DEG sensitivity plot ----------------------------------

png(file.path(fig, "03_DEG_sensitivity.png"),
    width = 1800, height = 1200, res = 200)

bp <- barplot(
  summary$DEG,
  names.arg = summary$experiment,
  col = c("#777777", "#4575B4", "#4575B4", "#C94C4C"),
  ylim = c(0, max(summary$DEG) * 1.18),
  main = "Effect of removing control replicates",
  ylab = "Significant genes (adjusted p < 0.05)"
)

text(bp, summary$DEG,
     labels = summary$DEG, pos = 3)

abline(h = summary$DEG[1], lty = 2)

dev.off()

# 7. Similarity and correlation ----------------------------

png(file.path(fig, "04_similarity_metrics.png"),
    width = 1800, height = 1200, res = 200)

plot(
  seq_len(nrow(summary)), summary$Jaccard,
  type = "b", pch = 19, lwd = 2,
  col = "#4575B4",
  xaxt = "n", xlab = "",
  ylim = c(0, 1.05), ylab = "Similarity",
  main = "Robustness of differential expression"
)

axis(1, at = seq_len(nrow(summary)),
     labels = summary$experiment)

lines(seq_len(nrow(summary)), summary$Spearman,
      type = "b", pch = 17, lwd = 2,
      col = "#D98C45")

legend("bottomleft",
       c("Jaccard", "Spearman"),
       col = c("#4575B4", "#D98C45"),
       lty = 1, pch = c(19, 17), bty = "n")

dev.off()

# 8. Confusion matrices ------------------------------------
# Baseline is the comparator, not biological ground truth.
# Only genes with valid adjusted p-values in both analyses
# are included.

cm_results <- data.frame()

png(file.path(fig, "05_confusion_matrices.png"),
    width = 3000, height = 1200, res = 200)

par(mfrow = c(1, 3), mar = c(5, 5, 4, 2))

for (name in names(loo)) {

  r <- loo[[name]]

  valid <- !is.na(baseline$padj) & !is.na(r$padj)

  ref <- factor(
    ifelse(baseline$padj[valid] < 0.05,
           "DEG", "Not DEG"),
    levels = c("DEG", "Not DEG")
  )

  pred <- factor(
    ifelse(r$padj[valid] < 0.05,
           "DEG", "Not DEG"),
    levels = c("DEG", "Not DEG")
  )

  cm <- table(Baseline = ref, LeaveOneOut = pred)

  TP <- cm[1, 1]
  FN <- cm[1, 2]
  FP <- cm[2, 1]
  TN <- cm[2, 2]

  cm_results <- rbind(cm_results, data.frame(
    experiment = paste("Without", name),
    TP = TP, TN = TN, FP = FP, FN = FN,
    compared = sum(valid),
    excluded = sum(!valid),
    precision = TP / (TP + FP),
    recall = TP / (TP + FN),
    F1 = 2 * TP / (2 * TP + FP + FN)
  ))

  plot.new()
  plot.window(xlim = c(0, 2), ylim = c(0, 2))

  for (i in 1:2) {
    for (j in 1:2) {

      fill <- if (i == j) "#B3D4EF" else "#F5C6B0"

      rect(j - 1, 2 - i, j, 3 - i,
           col = fill, border = "white", lwd = 3)

      text(j - 0.5, 2.5 - i,
           cm[i, j], cex = 2)
    }
  }

  axis(1, at = c(0.5, 1.5),
       labels = c("DEG", "Not DEG"), tick = FALSE)

  axis(2, at = c(1.5, 0.5),
       labels = c("DEG", "Not DEG"),
       tick = FALSE, las = 1)

  title(main = paste("Without", name),
        xlab = "Leave-one-out",
        ylab = "Baseline")
}

dev.off()

write.table(
  cm_results, file.path(tab, "confusion_metrics.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

print(cm_results)

# 9. Fold-change correlations ------------------------------

png(file.path(fig, "06_fold_change_correlations.png"),
    width = 3000, height = 1200, res = 200)

par(mfrow = c(1, 3), mar = c(5, 5, 4, 2))

for (name in names(loo)) {

  r <- loo[[name]]

  x <- baseline$log2FoldChange
  y <- r$log2FoldChange

  valid <- is.finite(x) & is.finite(y)
  lim <- range(c(x[valid], y[valid]))

  rho <- cor(x[valid], y[valid], method = "spearman")

  plot(
    x[valid], y[valid],
    pch = 16, cex = 0.5,
    col = adjustcolor("#4575B4", alpha.f = 0.4),
    xlim = lim, ylim = lim,
    xlab = "Baseline log2 fold change",
    ylab = "Leave-one-out log2 fold change",
    main = paste("Without", name)
  )

  abline(0, 1, col = "red", lty = 2)

  legend("topleft",
         paste("Spearman =", round(rho, 3)),
         bty = "n")
}

dev.off()

# 10. Software environment ---------------------------------

writeLines(
  capture.output(sessionInfo()),
  file.path(tab, "session_info.txt")
)

cat("\nAll quantitative analysis figures generated.\n")

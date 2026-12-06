library(DESeq2)
library(tximport)

base <- "results/pipeline2_article_baseline"
exp <- "experiments/pipeline2/reproduction_1pct"
out <- "results/pipeline2_reproduction_1pct/shrinkage"

dir.create(out, recursive=TRUE, showWarnings=FALSE)

files <- sort(list.files(
  file.path(base, "quantification"),
  pattern="_quant\\.sf$",
  full.names=TRUE
))

names(files) <- sub("_post.*$", "", basename(files))

stopifnot(length(files) == 12)

strip_version <- function(x) {
  sub("\\.[0-9]+$", "", x)
}

methods <- c("MLE", "betaPrior", "normal_shrinkage")

sets <- list()
summary_rows <- list()
diagnostics <- list()
fit_metrics <- list()

for (day in c("11", "33")) {

  cat("\n========== DAY", day, "==========\n")

  f <- files[grepl(paste0(day, "_day$"), names(files))]

  stopifnot(length(f) == 6)

  infection <- factor(
    ifelse(grepl("^control", names(f)), "WT", "In"),
    levels=c("WT", "In")
  )

  stopifnot(all(table(infection) == 3))

  coldata <- data.frame(
    infection,
    row.names=names(f)
  )

  txi <- tximport(
    f,
    type="salmon",
    txOut=TRUE,
    importer=read.delim
  )

  dds <- DESeqDataSetFromMatrix(
    countData=round(txi$counts),
    colData=coldata,
    design=~infection
  )

  contrast <- c("infection", "In", "WT")

  # EXP11A: reproduce the EXP05 baseline.
  cat("\n===== MLE =====\n")

  fit_mle <- DESeq(dds, betaPrior=FALSE)

  res_mle <- results(
    fit_mle,
    contrast=contrast,
    alpha=0.05
  )

  expected <- if (day == "11") {
    c(795, 150)
  } else {
    c(1908, 169)
  }

  actual <- c(
    sum(res_mle$padj < 0.05 &
        res_mle$log2FoldChange > 1.5, na.rm=TRUE),
    sum(res_mle$padj < 0.05 &
        res_mle$log2FoldChange < -1.5, na.rm=TRUE)
  )

  cat("Baseline counts:", actual, "\n")

  stopifnot(all(actual == expected))

  # EXP11B: regularization during model fitting.
  cat("\n===== BETA PRIOR =====\n")

  fit_prior <- DESeq(dds, betaPrior=TRUE)

  res_prior <- results(
    fit_prior,
    contrast=contrast,
    alpha=0.05
  )

  # EXP11C: shrink fold changes after fitting.
  cat("\n===== NORMAL SHRINKAGE =====\n")

  res_shrink <- lfcShrink(
    fit_mle,
    coef="infection_In_vs_WT",
    res=res_mle,
    type="normal"
  )

  cat("\nAre adjusted p-values unchanged after shrinkage?\n")

  print(all.equal(
    res_mle$padj,
    res_shrink$padj
  ))

  all_results <- list(
    MLE=res_mle,
    betaPrior=res_prior,
    normal_shrinkage=res_shrink
  )

  paper <- read.delim(
    file.path(exp, "paper",
              paste0("published_d", day, ".tsv")),
    stringsAsFactors=FALSE
  )

  paper_up <- paper$transcript[paper$log2FC > 0]
  paper_down <- paper$transcript[paper$log2FC < 0]

  for (method in methods) {

    r <- as.data.frame(all_results[[method]])

    r$original_id <- rownames(r)
    r$transcript <- strip_version(rownames(r))

    stopifnot(!anyDuplicated(r$transcript))

    up <- r$transcript[
      which(r$padj < 0.05 &
            r$log2FoldChange > 1.5)
    ]

    down <- r$transcript[
      which(r$padj < 0.05 &
            r$log2FoldChange < -1.5)
    ]

    key <- paste(day, method, sep="_")

    sets[[key]] <- list(up=up, down=down)

    r$selected <- r$transcript %in% c(up, down)

    r$direction <- ifelse(
      r$transcript %in% up, "UP",
      ifelse(r$transcript %in% down, "DOWN",
             "Not selected")
    )

    for (direction in c("UP", "DOWN")) {

      published <- if (direction == "UP") {
        paper_up
      } else {
        paper_down
      }

      reproduced <- if (direction == "UP") {
        up
      } else {
        down
      }

      tp <- length(intersect(published, reproduced))
      fn <- length(setdiff(published, reproduced))
      fp <- length(setdiff(reproduced, published))

      summary_rows[[length(summary_rows)+1]] <-
        data.frame(
          day=day,
          method=method,
          direction=direction,
          paper=length(published),
          ours=length(reproduced),
          TP=tp,
          FN=fn,
          FP=fp,
          Jaccard=tp/(tp+fn+fp),
          error_pct=100*abs(
            length(reproduced)-length(published)
          )/length(published)
        )
    }

    matched <- match(paper$transcript, r$transcript)
    observed <- r$log2FoldChange[matched]

    valid <- is.finite(observed) &
             is.finite(paper$log2FC)

    fit_metrics[[length(fit_metrics)+1]] <-
      data.frame(
        day=day,
        method=method,
        matched=sum(valid),
        Pearson=cor(
          paper$log2FC[valid],
          observed[valid]
        ),
        MAE_LFC=mean(abs(
          paper$log2FC[valid]-observed[valid]
        )),
        missing_pvalues=sum(is.na(r$pvalue))
      )

    target <- "ENSMUST00000112233"

    g <- r[r$transcript == target, ]
    p <- paper[paper$transcript == target, ]

    stopifnot(nrow(g) == 1, nrow(p) == 1)

    diagnostics[[length(diagnostics)+1]] <-
      data.frame(
        day=day,
        method=method,
        transcript=target,
        paper_LFC=p$log2FC,
        our_LFC=g$log2FoldChange,
        paper_padj=p$padj,
        our_pvalue=g$pvalue,
        our_padj=g$padj,
        selected=g$selected
      )

    con <- gzfile(
      file.path(out, paste0(
        "d", day, "_", method, "_all.tsv.gz"
      )),
      "wt"
    )

    write.table(
      r, con,
      sep="\t", quote=FALSE, row.names=FALSE
    )

    close(con)
  }
}

summary_table <- do.call(rbind, summary_rows)

intersections <- do.call(rbind, lapply(methods, function(m) {

  a <- sets[[paste("11", m, sep="_")]]
  b <- sets[[paste("33", m, sep="_")]]

  data.frame(
    method=m,
    shared_up=length(intersect(a$up, b$up)),
    shared_down=length(intersect(a$down, b$down)),
    up_to_down=length(intersect(a$up, b$down)),
    down_to_up=length(intersect(a$down, b$up))
  )
}))

gpm6b <- do.call(rbind, diagnostics)
metrics <- do.call(rbind, fit_metrics)

save_tsv <- function(x, filename) {
  write.table(
    x, file.path(out, filename),
    sep="\t", quote=FALSE, row.names=FALSE
  )
}

save_tsv(summary_table, "summary.tsv")
save_tsv(intersections, "intersections.tsv")
save_tsv(gpm6b, "gpm6b.tsv")
save_tsv(metrics, "fit_metrics.tsv")

capture.output(
  sessionInfo(),
  file=file.path(out, "session_info.txt")
)

cat("\n===== DET COUNTS =====\n")
print(summary_table)

cat("\n===== INTERSECTIONS =====\n")
print(intersections)

cat("\n===== Gpm6b =====\n")
print(gpm6b)

cat("\n===== FOLD CHANGE ACCURACY =====\n")
print(metrics)

cat("\nEXP11 completed successfully.\n")

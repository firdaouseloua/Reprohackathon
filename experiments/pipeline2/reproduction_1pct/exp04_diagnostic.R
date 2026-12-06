library(DESeq2)
library(tximport)

args <- commandArgs(trailingOnly = TRUE)

stopifnot(length(args) == 1)

exp <- "experiments/pipeline2/reproduction_1pct"

out <- file.path(
  "results/pipeline2_reproduction_1pct",
  args[1]
)

dir.create(out, recursive = TRUE, showWarnings = FALSE)

base <- "results/pipeline2_article_baseline"

files <- sort(list.files(
  file.path(base, "quantification"),
  pattern = "_quant\\.sf$",
  full.names = TRUE
))

names(files) <- sub("_post.*$", "", basename(files))

stopifnot(length(files) == 12)

stable_id <- function(x) {
  sub("\\.[0-9]+$", "", x)
}

summary_table <- data.frame()
diagnostic <- data.frame()
all_sets <- list()

for (day in c("d11", "d33")) {

  day_files <- files[grepl(
    paste0(sub("d", "", day), "_day$"),
    names(files)
  )]

  infection <- factor(
    ifelse(grepl("^control", names(day_files)),
           "WT", "In"),
    levels = c("WT", "In")
  )

  coldata <- data.frame(
    infection,
    row.names = names(day_files)
  )

  stopifnot(length(day_files) == 6)
  stopifnot(all(table(infection) == 3))

  txi <- tximport(
    day_files,
    type = "salmon",
    txOut = TRUE,
    importer = read.delim
  )

  paper <- read.delim(
    file.path(exp, "paper",
              paste0("published_", day, ".tsv")),
    stringsAsFactors = FALSE
  )

  for (method in c("offset", "no_offset")) {

    cat("\n===== ", day, method, " =====\n")

    if (method == "offset") {

      dds <- DESeqDataSetFromTximport(
        txi, coldata, design = ~ infection
      )

    } else {

      dds <- DESeqDataSetFromMatrix(
        round(txi$counts),
        coldata,
        design = ~ infection
      )
    }

    dds <- DESeq(dds)

    result <- results(
      dds,
      contrast = c("infection", "In", "WT"),
      alpha = 0.05
    )

    r <- as.data.frame(result)

    r$original_id <- rownames(r)
    r$transcript <- stable_id(rownames(r))
    r$dispersion <- dispersions(dds)

    stopifnot(!anyDuplicated(r$transcript))

    r$selected <- is.finite(r$padj) &
      is.finite(r$log2FoldChange) &
      r$padj < 0.05 &
      abs(r$log2FoldChange) > 1.5

    r$direction <- ifelse(
      r$selected,
      ifelse(r$log2FoldChange > 0, "Upregulated",
             "Downregulated"),
      "Not selected"
    )

    config <- paste(day, method, sep = "_")

    all_sets[[config]] <- list(
      up = r$transcript[r$direction == "Upregulated"],
      down = r$transcript[r$direction == "Downregulated"]
    )

    con <- gzfile(
      file.path(out, paste0(config, "_all.tsv.gz")),
      "wt"
    )

    write.table(
      r, con, sep = "\t", quote = FALSE,
      row.names = FALSE
    )

    close(con)

    # Compare every published DET, including
    # those we did not select.
    m <- merge(
      paper, r,
      by = "transcript",
      all.x = TRUE,
      suffixes = c("_paper", "_ours")
    )

    m$reason <- ifelse(
      is.na(m$original_id), "Absent from quantification",
      ifelse(
        is.na(m$pvalue), "Raw p-value unavailable",
        ifelse(
          is.na(m$padj_ours), "Adjusted p-value unavailable",
          ifelse(
            m$padj_ours >= 0.05, "Not significant",
            ifelse(
              abs(m$log2FoldChange) <= 1.5,
              "Fold-change below threshold",
              ifelse(
                m$direction_paper != m$direction_ours,
                "Opposite direction",
                "Reproduced"
              )
            )
          )
        )
      )
    )

    m$day <- day
    m$method <- method

    diagnostic <- rbind(diagnostic, m)

    for (direction in c("Upregulated", "Downregulated")) {

      expected <- paper$transcript[
        paper$direction == direction
      ]

      observed <- r$transcript[
        r$direction == direction
      ]

      tp <- length(intersect(expected, observed))

      summary_table <- rbind(
        summary_table,
        data.frame(
          day = day,
          method = method,
          direction = direction,
          paper = length(expected),
          ours = length(observed),
          TP = tp,
          FN = length(setdiff(expected, observed)),
          FP = length(setdiff(observed, expected)),
          Jaccard = tp / length(union(expected, observed)),
          count_error_pct = 100 *
            abs(length(expected) - length(observed)) /
            length(expected)
        )
      )
    }

    cat("\nFold-change comparison:\n")

    valid <- is.finite(m$log2FC) &
      is.finite(m$log2FoldChange)

    cat("Pearson:", cor(
      m$log2FC[valid],
      m$log2FoldChange[valid]
    ), "\n")

    cat("Mean absolute LFC error:", mean(abs(
      m$log2FC[valid] - m$log2FoldChange[valid]
    )), "\n")

    cat("Independent filtering threshold:",
        metadata(result)$filterThreshold, "\n")

    cat("\nMissing transcript reasons:\n")
    print(table(m$reason))

    cat("\nGpm6b diagnostic:\n")

    print(m[
      m$transcript == "ENSMUST00000112233",
      c("transcript", "log2FC", "log2FoldChange",
        "baseMean", "dispersion", "pvalue",
        "padj_paper", "padj_ours", "reason")
    ])
  }
}

write.table(
  summary_table,
  file.path(out, "summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

write.table(
  diagnostic,
  file.path(out, "published_diagnostics.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

missing <- diagnostic[
  diagnostic$reason != "Reproduced", ]

write.table(
  missing,
  file.path(out, "missing_diagnostics.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

shared <- data.frame()

for (method in c("offset", "no_offset")) {

  acute <- all_sets[[paste0("d11_", method)]]
  chronic <- all_sets[[paste0("d33_", method)]]

  shared <- rbind(
    shared,
    data.frame(
      method = method,
      shared_up = length(intersect(acute$up, chronic$up)),
      shared_down = length(intersect(acute$down, chronic$down)),
      up_to_down = length(intersect(acute$up, chronic$down)),
      down_to_up = length(intersect(acute$down, chronic$up))
    )
  )
}

write.table(
  shared,
  file.path(out, "intersections.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(out, "session_info.txt")
)

print(summary_table)
print(shared)


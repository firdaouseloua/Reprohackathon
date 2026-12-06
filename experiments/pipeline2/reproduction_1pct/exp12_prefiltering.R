library(DESeq2)
library(tximport)

base <- "results/pipeline2_article_baseline"
exp <- "experiments/pipeline2/reproduction_1pct"
out <- "results/pipeline2_reproduction_1pct/prefiltering"

dir.create(out, recursive=TRUE, showWarnings=FALSE)

files <- sort(list.files(
  file.path(base, "quantification"),
  pattern="_quant\\.sf$",
  full.names=TRUE
))

names(files) <- sub("_post.*$", "", basename(files))

stopifnot(length(files) == 12)

methods <- c("baseline", "total10", "replicate10")

sets <- list()
summaries <- list()
filter_stats <- list()
diagnostics <- list()

for (day in c("11", "33")) {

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

  counts_matrix <- round(txi$counts)

  filters <- list(
    baseline=rep(TRUE, nrow(counts_matrix)),
    total10=rowSums(counts_matrix) >= 10,
    replicate10=rowSums(counts_matrix >= 10) >= 3
  )

  paper <- read.delim(
    file.path(exp, "paper",
              paste0("published_d", day, ".tsv")),
    stringsAsFactors=FALSE
  )

  paper_up <- paper$transcript[paper$log2FC > 0]
  paper_down <- paper$transcript[paper$log2FC < 0]

  for (method in methods) {

    cat("\n===== DAY", day, method, "=====\n")

    keep <- filters[[method]]

    dds <- DESeqDataSetFromMatrix(
      countData=counts_matrix[keep, , drop=FALSE],
      colData=coldata,
      design=~infection
    )

    dds <- DESeq(dds, betaPrior=FALSE)

    res <- results(
      dds,
      contrast=c("infection", "In", "WT"),
      alpha=0.05
    )

    r <- as.data.frame(res)

    r$original_id <- rownames(r)
    r$transcript <- sub("\\.[0-9]+$", "", rownames(r))

    stopifnot(!anyDuplicated(r$transcript))

    up <- r$transcript[
      which(r$padj < 0.05 &
            r$log2FoldChange > 1.5)
    ]

    down <- r$transcript[
      which(r$padj < 0.05 &
            r$log2FoldChange < -1.5)
    ]

    if (method == "baseline") {

      expected <- if (day == "11") {
        c(795, 150)
      } else {
        c(1908, 169)
      }

      stopifnot(all(c(length(up), length(down)) == expected))
    }

    sets[[paste(day, method, sep="_")]] <-
      list(up=up, down=down)

    r$selected <- r$transcript %in% c(up, down)

    filter_stats[[length(filter_stats)+1]] <-
      data.frame(
        day=day,
        method=method,
        initial=nrow(counts_matrix),
        retained=sum(keep),
        removed=sum(!keep),
        published_absent=length(
          setdiff(paper$transcript, r$transcript)
        ),
        published_removed_by_filter=length(
          intersect(
            paper$transcript,
            sub("\\.[0-9]+$", "",
                rownames(counts_matrix)[!keep])
          )
        )
      )

    for (direction in c("UP", "DOWN")) {

      published <- if (direction == "UP") {
        paper_up
      } else {
        paper_down
      }

      observed <- if (direction == "UP") {
        up
      } else {
        down
      }

      tp <- length(intersect(published, observed))
      fn <- length(setdiff(published, observed))
      fp <- length(setdiff(observed, published))

      summaries[[length(summaries)+1]] <-
        data.frame(
          day=day,
          method=method,
          direction=direction,
          paper=length(published),
          ours=length(observed),
          TP=tp, FN=fn, FP=fp,
          Jaccard=tp/(tp+fn+fp),
          error_pct=100*abs(
            length(observed)-length(published)
          )/length(published)
        )
    }

    matched <- match(paper$transcript, r$transcript)

    diagnostic <- data.frame(
      day=day,
      method=method,
      transcript=paper$transcript,
      paper_LFC=paper$log2FC,
      our_LFC=r$log2FoldChange[matched],
      paper_padj=paper$padj,
      our_padj=r$padj[matched],
      retained=!is.na(matched),
      reproduced=ifelse(
        paper$log2FC > 0,
        paper$transcript %in% up,
        paper$transcript %in% down
      )
    )

    diagnostics[[length(diagnostics)+1]] <- diagnostic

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

summary_table <- do.call(rbind, summaries)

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

filter_table <- do.call(rbind, filter_stats)
diagnostic_table <- do.call(rbind, diagnostics)

save_tsv <- function(x, filename) {
  write.table(
    x, file.path(out, filename),
    sep="\t", quote=FALSE, row.names=FALSE
  )
}

save_tsv(summary_table, "summary.tsv")
save_tsv(intersections, "intersections.tsv")
save_tsv(filter_table, "filter_stats.tsv")
save_tsv(diagnostic_table, "published_diagnostics.tsv")

capture.output(
  sessionInfo(),
  file=file.path(out, "session_info.txt")
)

print(summary_table)
print(intersections)
print(filter_table)

cat("\nEXP12 completed successfully.\n")

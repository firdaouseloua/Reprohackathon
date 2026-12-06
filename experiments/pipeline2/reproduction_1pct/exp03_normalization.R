library(DESeq2)
library(tximport)

base <- "results/pipeline2_article_baseline"
out <- "experiments/pipeline2/reproduction_1pct"

detail <- file.path(out, "exp03_details")
dir.create(detail, showWarnings = FALSE)

files <- sort(list.files(
  file.path(base, "quantification"),
  pattern = "_quant\\.sf$",
  full.names = TRUE
))

names(files) <- sub("_post.*$", "", basename(files))

stopifnot(length(files) == 12)
stopifnot(!anyDuplicated(names(files)))

targets <- c(
  d11_up = 789,
  d11_down = 147,
  d33_up = 1908,
  d33_down = 173,
  shared_up = 618,
  shared_down = 6
)

methods <- c(
  "original_offset",
  "original_no_offset",
  "scaledTPM",
  "lengthScaledTPM"
)

filters <- c(
  "alpha_01",
  "alpha_005",
  "no_independent_filtering"
)

all_sets <- list()

for (day in c("d11", "d33")) {

  selected <- grepl(
    paste0(sub("d", "", day), "_day$"),
    names(files)
  )

  day_files <- files[selected]
  stopifnot(length(day_files) == 6)

  infection <- factor(
    ifelse(grepl("^control", names(day_files)),
           "WT", "In"),
    levels = c("WT", "In")
  )

  coldata <- data.frame(
    infection,
    row.names = names(day_files)
  )

  stopifnot(all(table(infection) == 3))

  txi <- tximport(
    day_files,
    type = "salmon",
    txOut = TRUE,
    importer = read.delim
  )

  stopifnot(
    identical(colnames(txi$counts),
              rownames(coldata))
  )

  for (method in methods) {

    cat("\n===== ", day, method, " =====\n")

    if (method == "original_offset") {

      dds <- DESeqDataSetFromTximport(
        txi, coldata, design = ~ infection
      )

    } else {

      # Explicit conversion for compatibility
      # with historical versions of tximport.

      if (method == "original_no_offset") {

        mat <- txi$counts

      } else {

        mat <- txi$abundance

        if (method == "lengthScaledTPM") {
          mat <- sweep(
            mat, 1, rowMeans(txi$length), "*"
          )
        }

        # Rescale abundance-derived counts
        # to original library sizes.
        mat <- sweep(
          mat, 2,
          colSums(txi$counts) / colSums(mat),
          "*"
        )
      }

      stopifnot(all(is.finite(mat)))
      stopifnot(all(mat >= 0))

      dds <- DESeqDataSetFromMatrix(
        countData = round(mat),
        colData = coldata,
        design = ~ infection
      )
    }

    dds <- DESeq(dds)

    for (filter in filters) {

      r <- results(
        dds,
        contrast = c("infection", "In", "WT"),
        alpha = if (filter == "alpha_01") 0.1 else 0.05,
        independentFiltering =
          filter != "no_independent_filtering"
      )

      r <- as.data.frame(r)
      r$transcript <- rownames(r)

      keep <- is.finite(r$padj) &
              is.finite(r$log2FoldChange) &
              r$padj < 0.05 &
              abs(r$log2FoldChange) > 1.5

      det <- r[keep, ]

      config <- paste(method, filter, sep = "__")

      all_sets[[config]][[day]] <- list(
        up = det$transcript[
          det$log2FoldChange > 0],
        down = det$transcript[
          det$log2FoldChange < 0]
      )

      write.table(
        det,
        file.path(detail,
                  paste0(config, "_", day, ".tsv")),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
      )

      cat(
        filter,
        "UP:", sum(det$log2FoldChange > 0),
        "DOWN:", sum(det$log2FoldChange < 0),
        "\n"
      )
    }
  }
}

comparison <- data.frame()
ranking <- data.frame()

for (config in names(all_sets)) {

  s <- all_sets[[config]]

  observed <- c(
    d11_up = length(s$d11$up),
    d11_down = length(s$d11$down),
    d33_up = length(s$d33$up),
    d33_down = length(s$d33$down),
    shared_up = length(intersect(
      s$d11$up, s$d33$up)),
    shared_down = length(intersect(
      s$d11$down, s$d33$down))
  )

  error <- 100 * abs(observed - targets) / targets

  comparison <- rbind(
    comparison,
    data.frame(
      config = config,
      category = names(targets),
      paper = as.integer(targets),
      observed = as.integer(observed),
      relative_error = round(error, 4),
      within_1pct = error <= 1
    )
  )

  ranking <- rbind(
    ranking,
    data.frame(
      config = config,
      d11_up = observed[1],
      d11_down = observed[2],
      d33_up = observed[3],
      d33_down = observed[4],
      shared_up = observed[5],
      shared_down = observed[6],
      targets_achieved = sum(error <= 1),
      mean_error = round(mean(error), 4),
      max_error = round(max(error), 4)
    )
  )
}

# Positive control: reproduce EXP02 exactly.
control <- ranking[
  ranking$config == "original_offset__alpha_01", ]

stopifnot(nrow(control) == 1)

stopifnot(
  all(as.integer(unlist(control[1, 2:7])) ==
      c(783, 141, 1918, 172, 614, 5))
)

ranking <- ranking[order(
  -ranking$targets_achieved,
  ranking$max_error,
  ranking$mean_error
), ]

write.table(
  comparison,
  file.path(out, "exp03_comparison.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

write.table(
  ranking,
  file.path(out, "exp03_ranking.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(out, "exp03_session_info.txt")
)

cat("\n===== FINAL RANKING =====\n")
print(ranking, row.names = FALSE)


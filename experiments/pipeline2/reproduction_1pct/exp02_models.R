library(DESeq2)
library(tximport)

base <- "results/pipeline2_article_baseline"
out <- "experiments/pipeline2/reproduction_1pct"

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

# Import the original baseline
baseline <- list()

for (day in c("d11", "d33")) {
  baseline[[day]] <- read.delim(
    file.path(base, paste0("DET_", day, ".tsv")),
    stringsAsFactors = FALSE
  )
}

# Extract up/down transcript sets
get_sets <- function(res) {
  list(
    d11_up = res$d11$transcript[
      res$d11$log2FoldChange > 0],
    d11_down = res$d11$transcript[
      res$d11$log2FoldChange < 0],
    d33_up = res$d33$transcript[
      res$d33$log2FoldChange > 0],
    d33_down = res$d33$transcript[
      res$d33$log2FoldChange < 0]
  )
}

# Compare with the published numbers
evaluate <- function(res, method) {
  s <- get_sets(res)

  observed <- c(
    sapply(s, length),
    shared_up = length(intersect(
      s$d11_up, s$d33_up)),
    shared_down = length(intersect(
      s$d11_down, s$d33_down))
  )

  error <- 100 * abs(observed - targets) / targets

  data.frame(
    method = method,
    category = names(targets),
    paper = as.integer(targets),
    observed = as.integer(observed),
    relative_error = round(error, 4),
    within_1pct = error <= 1
  )
}

comparison <- evaluate(baseline, "global_baseline")

# Independent model for each infection stage
separate <- list()

for (day in c("d11", "d33")) {

  cat("\n===== Processing", day, "=====\n")

  day_number <- sub("d", "", day)

  selected <- grepl(
    paste0(day_number, "_day$"),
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

  dds <- DESeqDataSetFromTximport(
    txi, coldata, design = ~ infection
  )

  dds <- DESeq(dds)

  r <- as.data.frame(results(
    dds,
    contrast = c("infection", "In", "WT")
  ))

  r$transcript <- rownames(r)

  keep <- is.finite(r$padj) &
          is.finite(r$log2FoldChange) &
          r$padj < 0.05 &
          abs(r$log2FoldChange) > 1.5

  separate[[day]] <- r[keep, ]

  write.table(
    separate[[day]],
    file.path(out, paste0("exp02_DET_", day, ".tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  cat("Significant transcripts:", sum(keep), "\n")
}

comparison <- rbind(
  comparison,
  evaluate(separate, "separate_models")
)

print(comparison, row.names = FALSE)

write.table(
  comparison,
  file.path(out, "exp02_comparison.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat("\n===== Maximum relative error =====\n")

print(aggregate(
  relative_error ~ method,
  data = comparison,
  FUN = max
))

cat("\n===== Mean relative error =====\n")

print(aggregate(
  relative_error ~ method,
  data = comparison,
  FUN = mean
))


args <- commandArgs(trailingOnly = TRUE)
repo <- normalizePath(args[[1L]], winslash = "/", mustWork = TRUE)
out <- args[[2L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
meta <- as.list(read.dcf(file.path(repo, "DESCRIPTION"))[1, ])
ns <- loadNamespace(meta$Package)
stopifnot(as.character(getNamespaceVersion(ns)) == meta$Version)
topics <- c("survic-introduction", "survic-nonparametric",
            "survic-regression", "survic-imputation")
print(vapply(c("MLEcens", "xgboost"), requireNamespace, logical(1), quietly = TRUE))
for (topic in topics) {
  cat("Rendering", topic, "\n")
  rmarkdown::render(file.path(repo, "vignettes", paste0(topic, ".Rmd")),
                    output_dir = out, intermediates_dir = out,
                    quiet = TRUE, envir = new.env())
}
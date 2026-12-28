args <- commandArgs(trailingOnly = TRUE)
meta <- as.list(read.dcf(file.path(args[[1L]], "DESCRIPTION"))[1, ])
author <- eval(parse(text = meta[["Authors@R"]]))
author <- author[vapply(author, function(p) "aut" %in% p$role, logical(1))]
quote_yaml <- function(x) encodeString(enc2utf8(x), quote = '"')
page_settings <- readLines(args[[2L]], encoding = "UTF-8")
result <- c(
  paste0("title: ", quote_yaml(paste(meta$Package, "User Guide"))),
  paste0("subtitle: ", quote_yaml(meta$Title)),
  paste0("package-name: ", quote_yaml(meta$Package)),
  "author:",
  paste0("  - ", quote_yaml(format(author, include = c("given", "family")))),
  paste0("release-label: ", quote_yaml(paste("Version", meta$Version))),
  page_settings
)
writeLines(enc2utf8(result), args[[3L]], useBytes = TRUE)
cat(paste(meta$Package, "User-Guide", meta$Version, sep = "-"))

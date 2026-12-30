# Extract clean, runnable R scripts from the decks.
#   Rscript code/purl.R               all decks
#   Rscript code/purl.R 16-bootstrap     one deck
# Slide titles become section headers. The knitr setup and the chunk options are
# dropped, chunks with eval: false are written as comments, chunks that show an
# error on purpose are wrapped in try(), chunks that write a file use writeLines(),
# and C++ chunks go through sourceCpp().

wrap_try <- function(code) {
  parsed <- parse(text = code, keep.source = TRUE)
  unlist(lapply(attr(parsed, "srcref"), function(s) {
    s <- as.character(s); s[1] <- paste0("try(", s[1]); s[length(s)] <- paste0(s[length(s)], ")"); s
  }))
}

purl_deck <- function(deck) {
  x <- readLines(file.path("slides", paste0(deck, ".qmd")), encoding = "UTF-8", warn = FALSE)
  title <- sub('^title: *"?([^"]*)"?$', "\\1", grep("^title:", x, value = TRUE)[1])
  title <- trimws(gsub("[^ -~]", "", title))
  out <- c(paste0("# MATH 4750 / MSSC 5750 Computational Statistics: ", title),
           paste0("# R code from the slides: https://mmadoliat.github.io/compstat-s27/slides/", deck, ".html"),
           "# Run it from top to bottom in a fresh session.", "")
  packages <- character(0); body <- character(0)
  header <- NULL; language <- ""; fence <- ""; chunk <- character(0)
  for (line in x) {
    if (language == "" && grepl("^\\s*```+\\{(r|Rcpp|cat)\\b", line)) {
      language <- sub("^\\s*`+\\{(r|Rcpp|cat)\\b.*", "\\1", line)
      fence <- sub("^\\s*(`+).*", "\\1", line); chunk <- character(0)
    } else if (language != "" && trimws(line) == fence) {
      is_option <- grepl("^\\s*(#|//)\\|", chunk)
      options <- chunk[is_option]; code <- chunk[!is_option]
      cpp <- language == "Rcpp"; to_file <- language == "cat"; language <- ""
      if (to_file) {                                       # chunks that write a file
        target <- sub("^.*file = (.*\\)), *lang.*$", "\\1", grep("engine.opts", options, value = TRUE)[1])
        append <- any(grepl("append = TRUE", options))
        code <- c('writeLines(r"---(', code, paste0(')---", con <- file(', target, ', "', if (append) "a" else "w", '")); close(con)'))
      }
      if (any(grepl("knit_hooks", code))) {
        packages <- setdiff(grep("^library\\(", code, value = TRUE), "library(knitr)")
        next
      }
      if (any(grepl("knit_code", code))) {                 # compiles the C++ chunks of the deck
        packages <- c(packages, setdiff(grep("^library\\(", code, value = TRUE), packages)); next
      }
      code <- code[!grepl("opts_chunk\\$set", code)]
      not_run <- any(grepl("eval: *(false|FALSE)", options))
      if (cpp && any(grepl("[[Rcpp::export]]", code, fixed = TRUE))) {
        code <- c('Rcpp::sourceCpp(code = r"---(', "#include <Rcpp.h>", "using namespace Rcpp;", code, ')---")')
      } else if (cpp || not_run) {
        code <- c("# (not run on the slide)", paste("#", code))
      } else if (any(grepl("error: *(true|TRUE)", options))) {
        code <- wrap_try(code)
      }
      if (!any(nzchar(trimws(code)))) next
      if (!is.null(header)) {
        body <- c(body, "", paste0("# ", header, " ", strrep("-", max(4, 76 - nchar(header)))), "")
        header <- NULL
      }
      body <- c(body, code, "")
    } else if (language != "") {
      chunk <- c(chunk, line)
    } else if (grepl("^#{1,2} [^{]", line)) {
      header <- trimws(gsub("[`*$]|\\{[^}]*\\}", "", sub("^#+ ", "", line)))
    } else if (grepl("`r [^`]*<-[^`]*`", line)) {          # assignments in inline code
      inline <- regmatches(line, gregexpr("`r [^`]*<-[^`]*`", line))[[1]]
      body <- c(body, gsub("^`r |`$", "", inline), "")
    }
  }
  if (any(grepl("(^|[^:])kable\\(", body))) packages <- c("library(knitr)", packages)
  if (any(grepl("^\\s*(plot|barplot|hist|par|matplot|curve|image|boxplot)\\(", body))) {
    body <- c("dev.new(width = 13, height = 6)      # the plots are drawn for a wide window", body)
  }
  writeLines(c(out, packages, "options(digits = 4)", body), file.path("code", paste0(deck, ".R")),
             useBytes = TRUE)
}

if (sys.nframe() == 0) {
  decks <- commandArgs(trailingOnly = TRUE)
  if (length(decks) == 0) {
    decks <- sub("\\.qmd$", "", list.files("slides", pattern = "^[0-9]{2}-.*\\.qmd$"))
  }
  for (d in decks) { purl_deck(d); message("wrote code/", d, ".R") }
}

# One clean document to hand back to the collaborators: our Results, the
# Figure 4 caption, our Methods subsections, the supplementary captions and
# the supplementary tables, with the author-only notes removed.
#
# The notes are kept in the source files because they record decisions; they
# are stripped here rather than deleted there, so the two cannot drift.

out <- "manuscript/handover.html"

# Everything from the first author-only heading to the end of the body, plus
# any note paragraph above it.
strip_notes <- function(txt) {
  txt <- sub('(?s)<h1 class="note">.*?(?=</body>|$)', "", txt, perl = TRUE)
  gsub('(?s)<p class="note">.*?</p>\\s*', "", txt, perl = TRUE)
}

# The source files open with a title saying what the file is. That is for us,
# not for the collaborators, so it goes along with anything before it.
strip_title <- function(txt)
  sub('(?s)^.*?<h1>.*?</h1>\\s*', "", txt, perl = TRUE)

body_of <- function(path) {
  txt <- paste(readLines(path, warn = FALSE, encoding = "UTF-8"),
               collapse = "\n")
  txt <- strip_notes(txt)
  txt <- sub('(?s)^.*?<body[^>]*>', "", txt, perl = TRUE)
  txt <- sub('(?s)</body>.*$', "", txt, perl = TRUE)
  trimws(txt)
}

md_block <- function(path) {
  if (!file.exists(path)) return("")
  ln <- readLines(path, warn = FALSE, encoding = "UTF-8")
  esc <- function(x) gsub("&", "&amp;", gsub("<", "&lt;", x))
  out <- character(0)
  for (l in ln) {
    if (grepl("^## ", l))      out <- c(out, paste0("<h2>", esc(sub("^## ", "", l)), "</h2>"))
    else if (grepl("^# ", l))  out <- c(out, paste0("<h1>", esc(sub("^# ", "", l)), "</h1>"))
    else if (grepl("^\\|", l)) out <- c(out, paste0("ROW\t", l))
    else if (grepl("^\\s*$", l)) out <- c(out, "")
    else                        out <- c(out, paste0("<p>", esc(l), "</p>"))
  }
  # Consecutive pipe rows become one table; the dashed rule under the header
  # is markdown's and carries no content.
  res <- character(0); block <- character(0)
  flush <- function() {
    if (length(block) == 0) return(invisible())
    cells <- lapply(block, function(r)
      trimws(strsplit(sub("^ROW\t\\|", "", sub("\\|\\s*$", "", r)), "\\|")[[1]]))
    cells <- cells[!vapply(cells, function(c) all(grepl("^-+$", c)), logical(1))]
    if (length(cells) == 0) return(invisible())
    row <- function(cs, tag)
      paste0("<tr>", paste0("<", tag, ">", cs, "</", tag, ">", collapse = ""), "</tr>")
    res <<- c(res, paste0("<table>", row(cells[[1]], "th"),
                          paste(vapply(cells[-1], row, "", tag = "td"),
                                collapse = ""), "</table>"))
    block <<- character(0)
  }
  for (l in out) {
    if (startsWith(l, "ROW\t")) block <- c(block, l)
    else { flush(); res <- c(res, l) }
  }
  flush()
  paste(res, collapse = "\n")
}

parts <- c(
  md_block("manuscript/changes.md"),
  strip_title(body_of("manuscript/manuscript_text.html")),
  strip_title(body_of("manuscript/supplementary_captions.html")),
  body_of("manuscript/supplementary_tables.html")
)

head <- paste0(
  '<html><head><meta charset="utf-8"><style>\n',
  'body { font-family: "Times New Roman", serif; font-size: 11pt; ',
  'max-width: 46em; }\n',
  'table { border-collapse: collapse; }\n',
  'th, td { font-size: 9pt; border: 1px solid #999; padding: 2px 6px; }\n',
  '</style></head><body>\n\n')

con <- file(out, open = "wt", encoding = "UTF-8")
writeLines(paste0(head, paste(parts, collapse = "\n\n<hr>\n\n"),
                  "\n\n</body></html>\n"), con, useBytes = FALSE)
close(con)

if (grepl('class="note"', paste(parts, collapse = ""), fixed = TRUE))
  stop("note blocks survived the strip; check the markup")

cat("wrote", out, "\n")

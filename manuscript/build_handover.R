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

# The source files carry a preamble saying what they are; the handover does not.
strip_preamble <- function(txt)
  sub('(?s)^.*?(?=<h1>)', "", txt, perl = TRUE)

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
    else if (grepl("^\\s*$", l)) out <- c(out, "")
    else                        out <- c(out, paste0("<p>", esc(l), "</p>"))
  }
  paste(out, collapse = "\n")
}

parts <- c(
  md_block("manuscript/changes.md"),
  strip_preamble(body_of("manuscript/manuscript_text.html")),
  strip_preamble(body_of("manuscript/supplementary_captions.html")),
  strip_preamble(body_of("manuscript/supplementary_tables.html"))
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

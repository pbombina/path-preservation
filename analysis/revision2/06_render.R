# Render v07: one PDF (manuscript + supplement) and two Word files (manuscript, supplement).
# Run from analysis/.
# Point rmarkdown to pandoc if it is not on the PATH (e.g. the copy shipped with RStudio on Windows).
.pd <- "C:/Program Files/RStudio/resources/app/bin/quarto/bin/tools"
if (!rmarkdown::pandoc_available() && dir.exists(.pd)) Sys.setenv(RSTUDIO_PANDOC = .pd)
# The manuscript chunks run in the global environment and overwrite short names such as f.
STEM_V07 <- "cava_sensitivity_v07_revision"
SPLIT_ONLY <- identical(commandArgs(TRUE)[1], "split")   # "split": reuse the existing markdown
if (!SPLIT_ONLY) rmarkdown::render(paste0(STEM_V07, ".Rmd"), output_format = "pdf_document", quiet = TRUE)

# Word: knit once, keep the markdown, then split it at the supplement heading
if (!SPLIT_ONLY) rmarkdown::render(paste0(STEM_V07, ".Rmd"), quiet = TRUE, output_file = paste0(STEM_V07, "_combined.docx"),
                  output_format = rmarkdown::word_document(fig_caption = TRUE, keep_md = TRUE))
md <- c(paste0(STEM_V07, "_combined.md"), paste0(STEM_V07, ".md"), paste0(STEM_V07, ".knit.md"))
md <- md[file.exists(md)][1]
stopifnot(!is.na(md))
l <- readLines(md, encoding = "UTF-8")
i <- grep("^# Supplementary Material", l)
stopifnot(length(i) == 1)
to_docx <- function(lines, out) {
  tmp <- paste0("_tmp_", out, ".md")
  con <- file(tmp, open = "w", encoding = "native.enc"); writeLines(enc2utf8(lines), con, useBytes = TRUE); close(con)
  rmarkdown::pandoc_convert(tmp, to = "docx", from = "markdown", output = paste0(out, ".docx"), wd = getwd())
  unlink(tmp)
}
to_docx(l[seq_len(i - 1)], STEM_V07)
to_docx(c("---", "title: \"Supplementary Material\"", "---", "", l[(i + 1):length(l)]), "Supplementary_Material_v07")
cat("markdown used:", md, "\n")
print(file.info(list.files(pattern = "v07.*\\.(pdf|docx)$"))[, c("size", "mtime")])

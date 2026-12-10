# =============================================================================
# make_reference_docx.R — Word style template for the IW2 technical report
# -----------------------------------------------------------------------------
# Builds report/report-style.docx from Pandoc's default reference document and
# applies the report format: A4, 2.5 cm margins, Aptos 11 pt, 1.5 line spacing,
# page numbers in the footer, booktabs-style tables, plain captions.
# Called automatically by report/Tomovicen_IW2_draft.qmd when the file is
# missing; can also be run on its own from the repository root.
# =============================================================================

make_reference_docx <- function(out = "report/report-style.docx") {
  tmp <- tempfile("refdoc")
  dir.create(tmp)
  default <- file.path(tmp, "default.docx")
  quarto_bin <- quarto::quarto_path()
  status <- system2(quarto_bin, c("pandoc", "-o", shQuote(default),
                                  "--print-default-data-file", "reference.docx"))
  stopifnot(status == 0, file.exists(default))
  unz <- file.path(tmp, "x")
  utils::unzip(default, exdir = unz)

  edit <- function(path, f) {
    p <- file.path(unz, path)
    txt <- paste(readLines(p, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
    writeLines(f(txt), p, useBytes = TRUE)
  }
  sub1 <- function(pattern, replacement, x) {
    stopifnot(grepl(pattern, x, perl = TRUE))
    sub(pattern, replacement, x, perl = TRUE)
  }

  # Theme fonts: Aptos for headings and body
  edit("word/theme/theme1.xml", function(x) {
    x <- sub1('(<a:majorFont>\\s*<a:latin typeface=")[^"]*', "\\1Aptos", x)
    sub1('(<a:minorFont>\\s*<a:latin typeface=")[^"]*', "\\1Aptos", x)
  })

  edit("word/styles.xml", function(x) {
    # 11 pt body text, 1.5 line spacing (line = 360 twentieths of a point)
    x <- sub1('<w:sz w:val="24" />\\s*<w:szCs w:val="24" />',
              '<w:sz w:val="22" /><w:szCs w:val="22" />', x)
    x <- sub1('<w:spacing w:after="200" />',
              '<w:spacing w:after="120" w:line="360" w:lineRule="auto" />', x)
    # Body text: no extra space before paragraphs
    x <- sub1('<w:spacing w:before="180" w:after="180" />',
              '<w:spacing w:before="0" w:after="120" />', x)
    # Compact (table cells, tight lists): single spacing
    x <- sub1('<w:spacing w:before="36" w:after="36" />',
              '<w:spacing w:before="20" w:after="20" w:line="240" w:lineRule="auto" />', x)
    # Captions: upright, 10 pt, single spacing
    x <- sub1('(?s)(w:styleId="Caption">.*?)<w:spacing w:before="0" w:after="120" />(\\s*</w:pPr>\\s*<w:rPr>)\\s*<w:i />',
              '\\1<w:spacing w:before="60" w:after="120" w:line="240" w:lineRule="auto" />\\2<w:sz w:val="20" /><w:szCs w:val="20" />', x)
    # Tables: rule above and below the table (rule under the header is in the default style)
    sub1('(?s)(w:styleId="Table">.*?<w:tblPr>)',
         '\\1<w:tblBorders><w:top w:val="single" w:sz="8" w:space="0" w:color="000000" /><w:bottom w:val="single" w:sz="8" w:space="0" w:color="000000" /></w:tblBorders>', x)
  })

  # Footer with a centred page number
  writeLines(paste0(
    '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
    '<w:ftr xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main" ',
    'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">',
    '<w:p><w:pPr><w:jc w:val="center"/></w:pPr>',
    '<w:r><w:fldChar w:fldCharType="begin"/></w:r>',
    '<w:r><w:instrText xml:space="preserve"> PAGE </w:instrText></w:r>',
    '<w:r><w:fldChar w:fldCharType="separate"/></w:r><w:r><w:t>1</w:t></w:r>',
    '<w:r><w:fldChar w:fldCharType="end"/></w:r></w:p></w:ftr>'),
    file.path(unz, "word/footer1.xml"))
  edit("word/_rels/document.xml.rels", function(x) sub1("</Relationships>", paste0(
    '<Relationship Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/footer" ',
    'Id="rIdFooter1" Target="footer1.xml" /></Relationships>'), x))
  edit("[Content_Types].xml", function(x) sub1("</Types>", paste0(
    '<Override PartName="/word/footer1.xml" ',
    'ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.footer+xml" /></Types>'), x))

  # Page: A4 (11906 x 16838 twips), 2.5 cm margins (1418 twips), footer reference
  edit("word/document.xml", function(x) sub1("<w:sectPr\\s*/>", paste0(
    '<w:sectPr><w:footerReference w:type="default" r:id="rIdFooter1" />',
    '<w:pgSz w:w="11906" w:h="16838" />',
    '<w:pgMar w:top="1418" w:right="1418" w:bottom="1418" w:left="1418" ',
    'w:header="709" w:footer="709" w:gutter="0" /></w:sectPr>'), x))

  # Re-zip ([Content_Types].xml first)
  files <- list.files(unz, recursive = TRUE, all.files = TRUE)
  files <- c("[Content_Types].xml", setdiff(files, "[Content_Types].xml"))
  out <- normalizePath(out, mustWork = FALSE)
  if (file.exists(out)) file.remove(out)
  old <- setwd(unz)
  on.exit(setwd(old), add = TRUE)
  utils::zip(out, files, flags = "-q -X")
  invisible(out)
}

if (sys.nframe() == 0L) make_reference_docx()

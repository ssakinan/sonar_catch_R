################################################################################
# 16_export_review_comments.R
#
# Word document with B. Berges' review comments on chapter 4 (sonar) of the
# pelAcoustics 2026 report, one block per comment with an empty answer box.
# Input: output_compare/report_chapter4/benoit_comments_chapter4.csv (read from
# the open report: page, status, commented text, comment, existing replies).
#   source("16_export_review_comments.R")
# Output: output_compare/report_chapter4/Benoit_comments_chapter4.docx
################################################################################

library(data.table); library(officer); library(flextable)

dir <- "output_compare/report_chapter4"
cm <- fread(file.path(dir, "benoit_comments_chapter4.csv"), encoding = "UTF-8")
# Word line breaks and other control characters are not allowed in the XML
for (v in c("anchor", "comment", "replies")) set(cm, j = v, value = gsub("[\001-\010\013\014\016-\037]", " ", cm[[v]]))

fp_n <- fp_text(font.family = "Verdana", font.size = 9)
fp_b <- update(fp_n, bold = TRUE)
fp_g <- update(fp_n, color = "grey35", italic = TRUE)
fp_h <- update(fp_n, bold = TRUE, font.size = 11)
par_sp <- fp_par(padding.bottom = 3)

answer_box <- function() {
  ft <- flextable(data.frame(x = c("Answer:", "", "", "")))
  ft <- delete_part(ft, "header")
  ft <- border_outer(ft, border = fp_border(color = "grey50", width = 0.75))
  ft <- border_inner_h(ft, border = fp_border(color = "white", width = 0))
  ft <- font(ft, fontname = "Verdana", part = "all"); ft <- fontsize(ft, size = 9, part = "all")
  ft <- bold(ft, i = 1); ft <- width(ft, width = 6.2)
  ft
}

doc <- read_docx()
doc <- body_add_fpar(doc, fpar(ftext("Review comments by Benoit Bergès on Chapter 4 (Use of omnidirectional SONAR data)",
                                     update(fp_n, bold = TRUE, font.size = 13))))
doc <- body_add_fpar(doc, fpar(ftext(sprintf(
  "pelAcoustics 2026 report (pelacoustics2026_v1.docx). Exported %s. %d comments, %d still open. Page numbers refer to the report at the time of export.",
  format(Sys.Date(), "%d %B %Y"), nrow(cm), sum(cm$status == "Open")), fp_g), fp_p = fp_par(padding.bottom = 10)))

for (i in seq_len(nrow(cm))) {
  r <- cm[i]
  doc <- body_add_fpar(doc, fpar(ftext(sprintf("Comment %d  (page %d, %s)", r$no, r$page, tolower(r$status)), fp_h),
                                 fp_p = fp_par(padding.top = 10, padding.bottom = 3, keep_with_next = TRUE)))
  doc <- body_add_fpar(doc, fpar(ftext("On the text: ", fp_b), ftext(paste0("“", r$anchor, "”"), fp_g),
                                 fp_p = fp_par(padding.bottom = 3, keep_with_next = TRUE)))
  doc <- body_add_fpar(doc, fpar(ftext("Comment: ", fp_b), ftext(r$comment, fp_n),
                                 fp_p = fp_par(padding.bottom = 3, keep_with_next = TRUE)))
  if (nzchar(r$replies)) for (rp in strsplit(r$replies, " || ", fixed = TRUE)[[1]])
    doc <- body_add_fpar(doc, fpar(ftext("Earlier reply: ", fp_b), ftext(rp, fp_n), fp_p = fp_par(padding.bottom = 3, keep_with_next = TRUE)))
  doc <- body_add_flextable(doc, answer_box(), align = "left")
}
print(doc, target = file.path(dir, "Benoit_comments_chapter4.docx"))
message("16: written ", normalizePath(file.path(dir, "Benoit_comments_chapter4.docx")))

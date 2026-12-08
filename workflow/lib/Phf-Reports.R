## _________________________________________________
##
## Helper Functions: Reports
##
## Aim: Include into a single file the functions shared by the ENDome reports
##
## Author: Mr. Guillermo Rocamora Pérez
##
## Date Created: 20/11/2026
##
## Copyright (c) Guillermo Rocamora Pérez, 2026
##
## Email: guillermorocamora@gmail.com
##
## Latest version: v1.0 (20/11/2026)
## _________________________________________________
##
## Notes:
##     - Sourced by the reports in workflow/reports/
##
## Changelog:
##     - v1.0 (20/11/2026): Moved from R05a-Information_Content_Report.Rmd.
##
## Please contact guillermorocamora@gmail.com for further assistance.
## _________________________________________________

################################################################################
# ---- 1. Required libraries ----
suppressWarnings(suppressMessages(library(dplyr)))
suppressWarnings(suppressMessages(library(ggplot2)))

################################################################################
# ---- 2. ggplot theme ----

#' ggplot theme of the ENDome reports
#'
#' @param base_size Base font size.
#' @param legend_pos Legend position: any ggplot2 position, "top.right" (top,
#'   right-justified, over the title) or "inside.right" (top-right corner of the
#'   panel).
#'
#' @returns A ggplot2 theme.
#' @export
theme_endome <- function(base_size = 11, legend_pos = "top"){
  bs <- base_size

  custom_theme <- theme_gray(base_size = bs) +
    theme(
      plot.title = element_text(size = bs * 1.27, face = "bold", hjust = 0, vjust = 1, margin = margin(b = bs/2)),
      plot.subtitle = element_text(size = bs*0.82),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      panel.background = element_rect(fill = "#FBFBFB", color = NA),
      axis.text.x = ggplot2::element_text(color = "black", size = bs*0.82, angle = 0, hjust = 0.5),
      axis.text.y = ggplot2::element_text(color = "black", size = bs*0.82),
      axis.title.x = ggplot2::element_text(face = "bold", size = bs, margin = margin(t = 5)),
      axis.title.y = ggplot2::element_text(face = "bold", size = bs, margin = margin(r = 10)),
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_line(color = "#444444", linewidth = 0.05, linetype = 2, inherit.blank = TRUE),
      panel.grid.major.x = element_line(color = "#888888", linewidth = 0.05, linetype = 1, inherit.blank = TRUE),
      legend.title = element_text(size = bs * 1.09),
      legend.text = element_text(size = bs * 0.82),
      legend.position = legend_pos,
      legend.key = element_rect(colour = "black", linewidth = 0.01),
      legend.key.size = unit(bs*1.5, "pt"),
      legend.key.spacing.y = unit(bs*0.15, "pt"),
      legend.spacing.y = unit(bs*0.2, "pt"),
      strip.text.x = element_text(color = "black", face = "bold", size = bs*0.82),
      strip.background = element_rect(color = "black", linewidth = 0.5, linetype = "solid"),
      strip.text.y = element_text(color = "black", face = "bold", size = bs*0.82),
      plot.margin = margin(0.5, 0.5, 0.2, 0.5, "cm"),
    )

  if(legend_pos == "top.right"){
    legend_top.right <- theme(
      legend.position = "top",
      legend.justification = "right",
      legend.margin = margin(0, 0, 0, 0), # inside the legend box
      legend.box.margin = margin(-bs*2.2, 0, 0, 0), # around the legend box
      legend.box.spacing = unit(bs*0.5, "pt")
    )
    custom_theme <- custom_theme + legend_top.right
  }else if(legend_pos == "inside.right"){
    legend_inside.right <- theme(
      legend.position = "inside",
      legend.position.inside = c(1, 1),
      legend.justification.inside = c(1, 1),
      legend.background = element_rect(fill = NA, colour = NA),
    )
    custom_theme <- custom_theme + legend_inside.right
  }

  custom_theme
}

################################################################################
# ---- 3. Formatting ----

fmtInt <- function(x) format(round(x), big.mark = ",", trim = TRUE, scientific = FALSE)
fmtNum <- function(x, digits = 3) formatC(x, format = "f", digits = digits)
fmtPct <- function(x, accuracy = 0.1) scales::percent(x, accuracy = accuracy)

#' A config setting as text: values joined by ", ", and "none" when it has no value (NULL, empty or "")
#'
#' Not "-", which the markdown tables read as an empty list item. Keep this file
#' ASCII: source() reads it in the native encoding, which mangles other characters.
fmtSetting <- function(x){
  x <- unlist(x)
  if(length(x) == 0 || all(is.na(x) | x == "")) "none" else paste(x, collapse = ", ")
}

#' Path relative to a base folder (the root of the repository in the reports)
relPath <- function(p, base) fs::path_rel(fs::path_abs(fs::path_expand(p)), base)

#' Labels of the ORF filter presets. A preset not listed keeps its name.
#' ref_pc and pc_novel are the old names of pc_ref and pc_any (debug_results).
default_filter_labels <- c(
  "pc_ref" = "PC reference",
  "pc_any" = "All coding",
  "pc_ism" = "All coding + ISM",
  "tx_all" = "All transcripts",
  "ref_pc" = "PC in ref.",
  "pc_novel" = "All Coding"
)

#' Label of an ORF filter preset, or its name if it has none
#'
#' @param orf_filter ORF filter presets.
#' @param labels Named vector of labels, by preset.
filterLabel <- function(orf_filter, labels = default_filter_labels){
  orf_filter <- as.character(orf_filter) # a factor would index by its level codes
  dplyr::coalesce(unname(labels[orf_filter]), orf_filter)
}

#' Label of the width wildcard ("500 bp", "Full length" or as is)
widthLabel <- function(width){
  dplyr::case_when(
    grepl("^[0-9]+$", width) ~ paste0(width, " bp"),
    width == "full" ~ "Full length",
    TRUE ~ width
  )
}

#' Label of the txEnd wildcard
txEndLabel <- function(txEnd) dplyr::if_else(txEnd == "3p", "3' End", "5' End")

################################################################################
# ---- 4. ENDomes ----

#' ENDome of each input file, read from <prefix>.<orf_filter>.w<width>.<txEnd>.<suffix>
#'
#' @param path Input paths.
#' @param suffix File suffix after the ENDome, e.g. "duckdb" or "txendcutr.merge.tsv".
#'
#' @returns The paths, named by their ENDome (<orf_filter>.w<width>.<txEnd>).
#' @export
endomeFromPath <- function(path, suffix = "duckdb"){
  path <- unlist(path)
  if(length(path) == 0) return(stats::setNames(character(0), character(0)))
  suffix_re <- gsub(".", "\\.", suffix, fixed = TRUE)
  endome <- sub(sprintf("^.*\\.([^.]+\\.w[^.]+\\.[35]p)\\.%s$", suffix_re), "\\1", basename(path))
  unparsed <- endome == basename(path)

  if(any(unparsed)) stop("Cannot read the ENDome from: ", paste(path[unparsed], collapse = ", "), call. = FALSE)
  stats::setNames(path.expand(path), endome)
}

#' Table of the ENDomes of a report, one row per ENDome
#'
#' Checks that every ENDome is given once and that its file exists, and orders
#' the ENDomes by ORF filter (in input order), truncation site and width.
#'
#' @param paths Input paths named by ENDome, from \code{endomeFromPath()}.
#' @param filter_labels Labels of the ORF filter presets.
#'
#' @returns A tibble with the ENDome, its wildcards, its path and its labels:
#'   \code{label} (tables, captions and subtitles), \code{short_label} (within
#'   an ORF filter) and \code{tab_label} (tab headers, HTML).
#' @export
endomeTable <- function(paths, filter_labels = default_filter_labels){
  if(length(paths) == 0) stop("No ENDome in the inputs", call. = FALSE)
  if(anyDuplicated(names(paths))){
    stop("ENDomes given more than once: ",
         paste(unique(names(paths)[duplicated(names(paths))]), collapse = ", "), call. = FALSE)
  }
  missing_paths <- paths[!file.exists(paths)]
  if(length(missing_paths) > 0) stop("Input file not found: ", paste(missing_paths, collapse = ", "), call. = FALSE)

  parts <- stringr::str_match(names(paths), "^([^.]+)\\.w([^.]+)\\.([35]p)$")
  tibble::tibble(
    endome = names(paths),
    orf_filter = parts[, 2],
    txEnd = parts[, 4],
    width = parts[, 3],
    path = unname(paths)
  ) %>%
    dplyr::mutate(
      orf_filter = forcats::fct_inorder(orf_filter),
      orf_filter_label = filterLabel(orf_filter, filter_labels),
      width_num = suppressWarnings(as.numeric(width)),
      width_label = widthLabel(width),
      txEnd_label = txEndLabel(txEnd)
    ) %>%
    dplyr::arrange(orf_filter, txEnd, is.na(width_num), width_num, width) %>%
    dplyr::mutate(
      label = paste(orf_filter_label, txEnd_label, width_label, sep = " | "),
      short_label = paste(txEnd_label, width_label, sep = " | "),
      tab_label = paste0(orf_filter_label, "<br>", short_label)
    )
}

################################################################################
# ---- 5. Tabsets ----

#' Class of a tabset header, with at most max_per_row tabs per row
#'
#' A single tab takes the whole row ("break1" and "breakB1" are not in the theme,
#' the reports define them in their custom styles).
#'
#' @param per_row Tabs of the tabset.
#' @param max_per_row Tabs wrap to a new row above this.
#' @param style "break" (14px, bold) or "breakB" (12px, normal).
tabClass <- function(per_row, max_per_row = 6, style = "breakB"){
  n_cols <- ceiling(per_row / ceiling(per_row / max_per_row))
  paste0(".tabset .", style, min(max(n_cols, 1), 7))
}

#' Write one tab per key
#'
#' tabsetFun(key) returns a ggplot, a table (kable or DT) or NULL, and can also cat() text.
#' Errors are printed in the tab instead of stopping the report.
#'
#' @param keys ENDomes or ORF filters
#' @param labels Tab headers (HTML), named by key
#' @param tabsetFun Function of one key
#' @param level Header level of the tabs, one more than the header of the tabset
renderTabset <- function(keys, labels, tabsetFun, level = 3){
  invisible(
    lapply(keys, function(k){
      cat("\n\n", strrep("#", level), " ", labels[[k]], " {.unlisted .unnumbered}\n\n", sep = "")

      tryCatch({
        output <- tabsetFun(k)
        if(inherits(output, c("ggplot", "knitr_kable", "kableExtra"))){
          print(output)
        }else if(inherits(output, c("htmlwidget", "shiny.tag", "shiny.tag.list"))){
          printWidget(output)
        }else if(!is.null(output)){
          print(output)
        }
      }, error = function(err) cat("*Not available for ", k, ": ", conditionMessage(err), "*\n\n", sep = ""))
      cat("\n\n")
    })
  )
}

#' Print an HTML widget (e.g. a DT table) from a results = "asis" chunk
#'
#' knit_print registers the JS/CSS dependencies of the widget, which a plain
#' print() inside a loop or a function would lose.
printWidget <- function(widget){
  kp <- knitr::knit_print(widget)
  knitr::knit_meta_add(attr(kp, "knit_meta"))
  cat(kp)
}

#' Block that starts collapsed and opens with a button (collapse-toggle of the theme)
#'
#' Use inside a tab of a results = "asis" chunk.
#'
#' @param label Text of the button
#' @param expr Code that prints the content of the block
renderExpandable <- function(label, expr){
  cat("\n\n<button class=\"collapse-toggle\" data-target=\"next\">&#9654; ", label, "</button>\n\n::: {.tabset-wrapper}\n\n", sep = "")
  force(expr)
  cat("\n\n:::\n\n")
}

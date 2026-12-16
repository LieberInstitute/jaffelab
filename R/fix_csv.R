#' Replace commas before writing a CSV file
#'
#' This function replaces the commas (`,`) in the text columns of a
#' `data.frame()` with semicolons (`;`), so the table can be written as a CSV
#' file with `utils::write.csv(quote = FALSE)` without the extra commas
#' breaking its columns. It was first written for the supplementary tables of
#' BrainSEQ Phase II (see
#' <https://github.com/LieberInstitute/brainseq_phase2/blob/ddc659bcdda712ae653b8f744299438b7483315c/supp_tabs/create_supp_tables.R#L110-L118>)
#' and was then copied to other projects.
#'
#' Character and factor columns are the only ones changed: for a factor, its
#' levels are updated. A list column whose elements are atomic vectors, such
#' as the one that `as.data.frame()` makes from an
#' [IRanges::CharacterList()] column of an [S4Vectors::DataFrame()], becomes
#' a character column: the elements of each row are joined with
#' `replacement`. Other columns are returned as they are.
#'
#' @param df A `data.frame()` to fix. Use `as.data.frame()` first for other
#' tables, such as an [S4Vectors::DataFrame()].
#' @param pattern A `character(1)` vector with the text to replace. It's
#' matched literally (`fixed = TRUE` in [base::gsub()]), not as a regular
#' expression.
#' @param replacement A `character(1)` vector with the text to use instead of
#' `pattern`.
#' @param verbose A `logical(1)` vector. If `TRUE`, a message names each
#' column that gets changed.
#'
#' @return The `df` `data.frame()` with `pattern` replaced by `replacement` in
#' its text columns.
#' @export
#' @author Leonardo Collado-Torres
#' @seealso [utils::write.csv()]
#'
#' @examples
#'
#' df <- data.frame(
#'     gene = c("SNAP25", "GAD1"),
#'     description = c("synaptosome associated protein, 25kDa", "GAD, 67kDa"),
#'     t = c(5.2, -3.1)
#' )
#' fix_csv(df)
#'
#' ## List columns are collapsed into a single string per row
#' df$go_genes <- list(c("SNAP25", "SYT1"), "GAD1")
#' fix_csv(df, verbose = FALSE)
#'
#' ## Write the result to a CSV file without quotes
#' tmp_csv <- tempfile(fileext = ".csv")
#' utils::write.csv(fix_csv(df), file = tmp_csv, quote = FALSE,
#'     row.names = FALSE)
#' readLines(tmp_csv)
fix_csv <- function(df, pattern = ",", replacement = ";", verbose = TRUE) {
    if (!is.data.frame(df)) {
        cli::cli_abort(c(
            "{.arg df} should be a {.cls data.frame}.",
            "x" = "You supplied {.obj_type_friendly {df}}.",
            "i" = "Use {.fn as.data.frame} first."
        ))
    }
    for (arg in c("pattern", "replacement")) {
        value <- get(arg)
        if (!is.character(value) || length(value) != 1 || is.na(value)) {
            cli::cli_abort(c(
                "{.arg {arg}} should be a single string.",
                "x" = "You supplied {.obj_type_friendly {value}}."
            ))
        }
    }
    if (!is.logical(verbose) || length(verbose) != 1 || is.na(verbose)) {
        cli::cli_abort(c(
            "{.arg verbose} should be {.code TRUE} or {.code FALSE}.",
            "x" = "You supplied {.obj_type_friendly {verbose}}."
        ))
    }

    for (i in seq_len(ncol(df))) {
        x <- df[[i]]
        if (is.factor(x)) {
            changed <- any(grepl(pattern, levels(x), fixed = TRUE))
            if (changed) {
                levels(x) <- gsub(pattern, replacement, levels(x),
                    fixed = TRUE
                )
            }
        } else if (is.character(x)) {
            changed <- any(grepl(pattern, x, fixed = TRUE))
            if (changed) x <- gsub(pattern, replacement, x, fixed = TRUE)
        } else if (is.list(x) && all(vapply(x, function(y) {
            is.null(y) || is.atomic(y)
        }, logical(1)))) {
            changed <- TRUE
            x <- vapply(x, function(y) {
                paste(gsub(pattern, replacement, as.character(y),
                    fixed = TRUE
                ), collapse = replacement)
            }, character(1), USE.NAMES = FALSE)
        } else {
            changed <- FALSE
        }

        if (changed) {
            if (verbose) {
                cli::cli_inform(c(
                    "i" = "{format(Sys.time())} fixing column
                    {.field {colnames(df)[i]}}"
                ))
            }
            df[[i]] <- x
        }
    }
    return(df)
}

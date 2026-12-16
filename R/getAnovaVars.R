#' Calculates the percent of variance explained by each term of a linear model
#'
#' Given a linear model fitted with [lm][stats::lm] (or [aov][stats::aov]),
#' this function computes its analysis of variance (ANOVA) table with
#' [anova][stats::anova] and adds the percent of the total sum of squares
#' explained by each term, including the residuals.
#'
#' Note that [anova][stats::anova] computes sequential (type I) sums of
#' squares: the order of the terms in the model formula changes the percent
#' of variance explained by each term, unless they are uncorrelated.
#'
#' @param fit An object created with [lm][stats::lm] for a single response
#' variable.
#' @param digits The number of significant digits to round all the columns
#' to. Use `NULL` to skip the rounding.
#'
#' @return A `data.frame()` with the columns of the ANOVA table and the
#' `PctExp` column with the percent of variance explained by each term. The
#' values of `PctExp` add up to 100.
#'
#' @export
#' @importFrom stats anova
#' @author Andrew E Jaffe, Leonardo Collado-Torres
#' @seealso [getPcaVars], [getR2]
#'
#' @examples
#'
#' fit <- lm(mpg ~ cyl + wt + am, data = mtcars)
#' getAnovaVars(fit)
#'
#' ## The order of the terms matters
#' getAnovaVars(lm(mpg ~ am + wt + cyl, data = mtcars))
#'
#' ## Without rounding
#' getAnovaVars(fit, digits = NULL)
getAnovaVars <- function(fit, digits = 3) {
    if (!inherits(fit, "lm") || inherits(fit, "mlm")) {
        cli::cli_abort(c(
            "{.arg fit} should be a {.cls lm} object for a single response
            variable.",
            "x" = "You supplied an object of class {.cls {class(fit)}}."
        ))
    }
    if (!is.null(digits) &&
        (!is.numeric(digits) || length(digits) != 1 || is.na(digits))) {
        cli::cli_abort(c(
            "{.arg digits} should be a single number or {.code NULL}.",
            "x" = "You supplied {.obj_type_friendly {digits}}."
        ))
    }

    full <- anova(fit)
    if (!"Sum Sq" %in% colnames(full)) {
        cli::cli_abort(c(
            "The ANOVA table of {.arg fit} has no {.field Sum Sq} column.",
            "i" = "Objects of class {.cls {class(fit)}} are not supported."
        ))
    }
    fullSS <- full[["Sum Sq"]]
    out <- cbind(full, PctExp = fullSS / sum(fullSS) * 100)

    if (!is.null(digits)) {
        out <- signif(out, digits = digits)
    }
    return(out)
}

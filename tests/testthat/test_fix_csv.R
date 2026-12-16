df <- data.frame(
    gene = c("SNAP25", "GAD1", NA),
    description = c("synaptosome associated protein, 25kDa", "GAD, 67kDa", NA),
    t = c(5.2, -3.1, 0),
    region = factor(c("DLPFC,HIPPO", "DLPFC", "DLPFC,HIPPO")),
    stringsAsFactors = FALSE
)

test_that("fix_csv replaces commas in character and factor columns", {
    expect_message(
        expect_message(res <- fix_csv(df), "description"),
        "region"
    )
    expect_equal(
        res$description,
        c("synaptosome associated protein; 25kDa", "GAD; 67kDa", NA)
    )
    expect_true(is.factor(res$region))
    expect_equal(
        as.character(res$region),
        c("DLPFC;HIPPO", "DLPFC", "DLPFC;HIPPO")
    )

    ## Columns without commas are left alone
    expect_identical(res$gene, df$gene)
    expect_identical(res$t, df$t)
    expect_identical(colnames(res), colnames(df))
})

test_that("fix_csv only reports the columns it changes", {
    msgs <- character()
    withCallingHandlers(
        fix_csv(df),
        message = function(m) {
            msgs <<- c(msgs, conditionMessage(m))
            invokeRestart("muffleMessage")
        }
    )
    expect_length(msgs, 2)
    expect_true(any(grepl("description", msgs)))
    expect_true(any(grepl("region", msgs)))
    expect_false(any(grepl("gene", msgs)))
})

test_that("fix_csv returns the input when there is nothing to fix", {
    expect_silent(res <- fix_csv(mtcars))
    expect_identical(res, mtcars)
})

test_that("fix_csv supports other patterns and verbose = FALSE", {
    expect_silent(res <- fix_csv(df,
        pattern = ", ", replacement = " | ",
        verbose = FALSE
    ))
    expect_equal(res$description[2], "GAD | 67kDa")
    ## 'pattern' is matched literally, not as a regular expression
    x <- data.frame(a = c("a.b", "ab"))
    expect_equal(
        fix_csv(x, pattern = ".", replacement = "_", verbose = FALSE)$a,
        c("a_b", "ab")
    )
})

test_that("fix_csv joins list columns", {
    x <- data.frame(id = c("x", "y", "z"))
    x$genes <- list(c("SNAP25", "SYT1"), "GAD,1", character(0))
    res <- fix_csv(x, verbose = FALSE)
    expect_type(res$genes, "character")
    expect_equal(res$genes, c("SNAP25;SYT1", "GAD;1", ""))

    ## It can then be written as a CSV file
    tmp_csv <- tempfile(fileext = ".csv")
    utils::write.csv(res, file = tmp_csv, quote = FALSE, row.names = FALSE)
    expect_equal(
        utils::read.csv(tmp_csv, colClasses = "character")$genes,
        res$genes
    )
})

test_that("fix_csv works with an as.data.frame() DataFrame", {
    x <- S4Vectors::DataFrame(id = c("x", "y"))
    x$genes <- IRanges::CharacterList(list(c("SNAP25", "SYT1"), "GAD1"))
    res <- fix_csv(as.data.frame(x), verbose = FALSE)
    expect_equal(res$genes, c("SNAP25;SYT1", "GAD1"))
})

test_that("fix_csv checks its arguments", {
    expect_error(fix_csv(as.matrix(df)), "data.frame")
    expect_error(fix_csv(df, pattern = c(",", ";")), "pattern")
    expect_error(fix_csv(df, pattern = NA_character_), "pattern")
    expect_error(fix_csv(df, replacement = 1), "replacement")
    expect_error(fix_csv(df, verbose = "yes"), "verbose")
})

## Write junction files in the "Count" format used by regtools
write_jx <- function(lines, dir) {
    f <- tempfile(fileext = ".count", tmpdir = dir)
    writeLines(lines, f)
    f
}
tmp_dir <- tempfile("junctions")
dir.create(tmp_dir)
files <- c(
    s1 = write_jx(c(
        "chr1\t100\t200\t+\t5",
        "chr1\t100\t200\t-\t3",
        "chr1\t300\t400\t?\t7"
    ), tmp_dir),
    s2 = write_jx(c(
        "chr1\t100\t200\t+\t2",
        "chr1\t500\t600\t-\t4"
    ), tmp_dir)
)

## Return the count matrix as a base R matrix
jx_counts <- function(...) {
    res <- suppressMessages(junctionCount(files, ...))
    as.matrix(as.data.frame(res$countDF))
}

test_that("junctionCount works with the default output", {
    res <- suppressMessages(junctionCount(files))
    expect_named(res, c("countDF", "anno"))
    expect_s4_class(res$anno, "GRanges")
    expect_identical(rownames(res$countDF), names(res$anno))
    expect_error(junctionCount(files, output = "other"), "should be one of")
})

test_that("junctionCount adds up counts when strandSpecific = FALSE", {
    expect_equal(
        jx_counts(),
        matrix(c(8, 0, 2, 4),
            ncol = 2,
            dimnames = list(c("chr1:100-200(*)", "chr1:500-600(*)"), c("s1", "s2"))
        )
    )
})

test_that("junctionCount keeps strands apart when strandSpecific = TRUE", {
    expect_equal(
        jx_counts(strandSpecific = TRUE),
        matrix(c(5, 3, 0, 2, 0, 4),
            ncol = 2,
            dimnames = list(
                c("chr1:100-200(+)", "chr1:100-200(-)", "chr1:500-600(-)"),
                c("s1", "s2")
            )
        )
    )
})

test_that("junctionCount drops or keeps junctions with an unknown strand", {
    expect_false("chr1:300-400(*)" %in% rownames(jx_counts()))

    res <- jx_counts(keepUnknownStrand = TRUE)
    expect_equal(res["chr1:300-400(*)", ], c(s1 = 7, s2 = 0))
    expect_equal(res["chr1:100-200(*)", ], c(s1 = 8, s2 = 2))

    ## The unknown strand junction is kept as its own * junction
    res <- jx_counts(keepUnknownStrand = TRUE, strandSpecific = TRUE)
    expect_equal(res["chr1:300-400(*)", ], c(s1 = 7, s2 = 0))
    expect_equal(nrow(res), 4)

    ## and the strand flip of illuminaStranded keeps it as *
    res <- jx_counts(
        keepUnknownStrand = TRUE, strandSpecific = TRUE,
        illuminaStranded = TRUE
    )
    expect_equal(res["chr1:300-400(*)", ], c(s1 = 7, s2 = 0))
    expect_equal(res["chr1:100-200(-)", ], c(s1 = 5, s2 = 2))
    expect_equal(res["chr1:100-200(+)", ], c(s1 = 3, s2 = 0))

    expect_error(
        junctionCount(files, keepUnknownStrand = NA),
        "keepUnknownStrand"
    )
})

test_that("junctionCount filters with minCount", {
    res <- jx_counts(minCount = 4, strandSpecific = TRUE)
    expect_identical(
        rownames(res),
        c("chr1:100-200(+)", "chr1:500-600(-)")
    )
    expect_equal(res[, "s1"], c(5, 0), ignore_attr = TRUE)
})

test_that("junctionCount reads Rail-RNA output", {
    rail <- c(
        r1 = write_jx(c(
            "chr\tstart\tend\tleft\tright\tcount",
            "chr1\t100\t200\t10\t10\t5",
            "chr1\t300\t400\t1\t10\t3"
        ), tmp_dir),
        r2 = write_jx(c(
            "chr\tstart\tend\tleft\tright\tcount",
            "chr1\t100\t200\t10\t10\t2"
        ), tmp_dir)
    )
    res <- suppressMessages(junctionCount(rail, output = "Rail", minOverhang = 5))
    expect_equal(
        as.matrix(as.data.frame(res$countDF)),
        matrix(c(5, 2), ncol = 2, dimnames = list("chr1:100-200(*)", c("r1", "r2")))
    )
})

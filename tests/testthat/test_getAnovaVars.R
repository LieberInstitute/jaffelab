fit <- lm(mpg ~ cyl + wt + am, data = mtcars)

test_that("getAnovaVars matches the code from issue 5", {
    ## From https://github.com/LieberInstitute/jaffelab/issues/5
    full <- anova(fit)
    fullSS <- full$"Sum Sq"
    expected <- signif(cbind(full, PctExp = fullSS / sum(fullSS) * 100), 3)

    expect_identical(getAnovaVars(fit), expected)
})

test_that("getAnovaVars output", {
    res <- getAnovaVars(fit, digits = NULL)
    expect_s3_class(res, "data.frame")
    expect_identical(
        colnames(res),
        c("Df", "Sum Sq", "Mean Sq", "F value", "Pr(>F)", "PctExp")
    )
    expect_identical(rownames(res), c("cyl", "wt", "am", "Residuals"))
    expect_equal(sum(res$PctExp), 100)

    ## The residuals part matches 1 - R2
    expect_equal(
        res["Residuals", "PctExp"],
        (1 - summary(fit)$r.squared) * 100
    )

    ## The other columns are the anova() ones
    expect_equal(res[, seq_len(5)], as.data.frame(anova(fit)),
        ignore_attr = TRUE
    )
})

test_that("getAnovaVars rounds with digits", {
    expect_equal(
        getAnovaVars(fit, digits = 2)$PctExp,
        signif(getAnovaVars(fit, digits = NULL)$PctExp, 2)
    )
})

test_that("getAnovaVars works with aov() and factors", {
    a <- aov(mpg ~ factor(cyl) + am, data = mtcars)
    res <- getAnovaVars(a, digits = NULL)
    expect_identical(res$Df, c(2L, 1L, 28L))
    expect_equal(sum(res$PctExp), 100)
})

test_that("getAnovaVars checks its arguments", {
    expect_error(getAnovaVars(anova(fit)), "lm")
    expect_error(getAnovaVars(lm(cbind(mpg, hp) ~ wt, data = mtcars)), "lm")
    expect_error(
        getAnovaVars(glm(am ~ wt, family = binomial, data = mtcars)),
        "Sum Sq"
    )
    expect_error(getAnovaVars(fit, digits = "3"), "digits")
    expect_error(getAnovaVars(fit, digits = c(2, 3)), "digits")
})

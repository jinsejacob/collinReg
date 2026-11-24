
# Liu Regression analysis for jamovi.
# The statistics come from raiseR::liuReg(). As in raiseR, only estimates and
# approximate standard errors are given: the Liu estimator is biased and has
# no exact sampling distribution, so no t-tests or p-values are shown.

liuClass <- if (requireNamespace('jmvcore', quietly = TRUE)) R6::R6Class(
    "liuClass",
    inherit = liuBase,
    private = list(

        .init = function() {
        },

        .run = function() {
            dep     <- self$options$dep
            covs    <- self$options$covs
            factors <- self$options$factors
            if (is.null(dep) || length(covs) + length(factors) < 1)
                return()

            prep <- .crPrepare(self$data, dep, covs, factors)
            if (is.null(prep))
                return()
            df <- prep$df

            dArg <- if (self$options$dMethod == "manual") self$options$dValue
                    else self$options$dMethod

            run <- .crCollect(raiseR::liuReg(prep$formula, data = df,
                                             d = dArg, clip = self$options$clip))
            fit <- run$value

            # ---- biasing parameter --------------------------------------
            methodTitle <- switch(self$options$dMethod,
                dopt   = "Optimal (MSE-minimizing)",
                dmm    = "Liu (1993) formula",
                manual = "Fixed value")
            self$results$param$setRow(rowNo = 1, values = list(
                method = methodTitle, value = fit$d))
            for (i in seq_along(run$warnings))
                self$results$param$setNote(paste0("w", i), run$warnings[i])

            # ---- model fit ----------------------------------------------
            resid <- as.numeric(fit$residuals)
            self$results$modelFit$setRow(rowNo = 1, values = list(
                r2   = fit$r.squared,
                rmse = sqrt(mean(resid^2)),
                rse  = fit$sigma))
            self$results$modelFit$setNote("r2",
                "R² is the squared correlation between the observed and fitted values.")

            # ---- coefficients -------------------------------------------
            ct   <- fit$coef_table
            coef <- self$results$coef
            .crAddCoefRows(coef, prep)
            ols  <- stats::coef(stats::lm(prep$formula, data = df))
            sdY  <- stats::sd(df$y)

            coef$setRow(rowKey = ".intercept", values = list(
                est = ct[1, 1], se = ct[1, 2], stdEst = "", ols = unname(ols[1])))
            for (x in prep$cols) {
                coef$setRow(rowKey = x, values = list(
                    est    = ct[x, 1],
                    se     = ct[x, 2],
                    stdEst = ct[x, 1] * stats::sd(prep$mm[, x]) / sdY,
                    ols    = unname(ols[x])))
            }
            if (length(factors) > 0)
                coef$setNote("factors", paste(
                    "Factors are dummy coded: each row compares a level with the",
                    "first (reference) level, as in jamovi's Linear Regression."))
            coef$setNote("se", paste(
                "Approximate standard errors. No t-tests or p-values are given,",
                "because the Liu estimator is biased and has no exact sampling distribution."))

            # ---- collinearity diagnostics -------------------------------
            .crCollin(self$results, self$options, prep)

            # ---- plots --------------------------------------------------
            if (self$options$tracePlot)
                self$results$tracePlot$setState(private$.trace(prep, fit$d))
            if (self$options$qqPlot)
                self$results$qqPlot$setState(list(stdRes = resid / fit$sigma))
            if (self$options$resPlots)
                self$results$resPlot$setState(list(
                    fitted = as.numeric(fit$fitted.values), resid = resid))
        },

        # standardized coefficients over d from 0 to 1 (d = 1 gives OLS)
        .trace = function(prep, dChosen) {
            lo <- min(0, dChosen)
            hi <- max(1, dChosen)
            grid  <- seq(lo, hi, length.out = 51)
            scale <- sapply(prep$cols, function(x) stats::sd(prep$mm[, x])) /
                     stats::sd(prep$df$y)
            coefs <- t(sapply(grid, function(d) {
                b <- suppressWarnings(
                    raiseR::liuReg(prep$formula, data = prep$df, d = d))$coefficients
                b[prep$cols] * scale
            }))
            list(grid = grid, coefs = coefs, vars = prep$labels,
                 chosen = dChosen, xlab = "d")
        },

        .tracePlot = function(image, ggtheme, theme, ...) {
            if (is.null(image$state)) return(FALSE)
            .crTracePlot(image$state, ggtheme, theme)
        },

        .qqPlot = function(image, ggtheme, theme, ...) {
            if (is.null(image$state)) return(FALSE)
            .crQQPlot(image$state$stdRes, ggtheme, theme)
        },

        .resPlot = function(image, ggtheme, theme, ...) {
            if (is.null(image$state)) return(FALSE)
            .crResPlot(image$state$fitted, image$state$resid, ggtheme, theme)
        })
)

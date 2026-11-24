
# Ridge Regression analysis for jamovi.
# The statistics come from raiseR::ridgeReg(). As in raiseR, only estimates
# and approximate standard errors are given: the ridge estimator is biased and
# has no exact sampling distribution, so no t-tests or p-values are shown.

ridgeClass <- if (requireNamespace('jmvcore', quietly = TRUE)) R6::R6Class(
    "ridgeClass",
    inherit = ridgeBase,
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

            k <- if (self$options$kMethod == "manual") self$options$kValue else NULL
            if ( ! is.null(k) && k < 0)
                jmvcore::reject("k must be zero or positive.")

            run <- .crCollect(raiseR::ridgeReg(prep$formula, data = df, k = k))
            fit <- run$value

            # ---- biasing parameter --------------------------------------
            self$results$param$setRow(rowNo = 1, values = list(
                method = if (is.null(k)) "Automatic (Hoerl–Kennard)" else "Fixed value",
                value  = fit$k))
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
                "because the ridge estimator is biased and has no exact sampling distribution."))

            # ---- collinearity diagnostics -------------------------------
            .crCollin(self$results, self$options, prep)

            # ---- plots --------------------------------------------------
            if (self$options$tracePlot)
                self$results$tracePlot$setState(private$.trace(prep, fit$k))
            if (self$options$qqPlot)
                self$results$qqPlot$setState(list(stdRes = resid / fit$sigma))
            if (self$options$resPlots)
                self$results$resPlot$setState(list(
                    fitted = as.numeric(fit$fitted.values), resid = resid))
        },

        # standardized coefficients over a grid of k values
        .trace = function(prep, kChosen) {
            kAuto <- suppressWarnings(
                raiseR::ridgeReg(prep$formula, data = prep$df)$k)
            kMax  <- 4 * max(kChosen, kAuto)
            if (kMax <= 0) kMax <- 1
            grid  <- seq(0, kMax, length.out = 60)
            scale <- sapply(prep$cols, function(x) stats::sd(prep$mm[, x])) /
                     stats::sd(prep$df$y)
            coefs <- t(sapply(grid, function(k) {
                b <- suppressWarnings(
                    raiseR::ridgeReg(prep$formula, data = prep$df, k = k))$coefficients
                b[prep$cols] * scale
            }))
            list(grid = grid, coefs = coefs, vars = prep$labels,
                 chosen = kChosen, xlab = "k")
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

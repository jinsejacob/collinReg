
# Raise Regression analysis for jamovi.
# The statistics come from raiseR::raiseReg(); this file prepares the data,
# fills the result tables and draws the plots.
#
# Assumption checks (Durbin-Watson, Breusch-Pagan, Shapiro-Wilk, Q-Q and
# residual plots, Cook's distance) use the residuals of the raised-design fit
# (fit$residuals_inference). These are the residuals behind the reported
# R-squared, residual SE and F test, and raiseR uses the same basis for its
# own diagnostics (cooks.distance, bptest, ncvTest).

raiseClass <- if (requireNamespace('jmvcore', quietly = TRUE)) R6::R6Class(
    "raiseClass",
    inherit = raiseBase,
    private = list(

        # ---------------------------------------------------------------
        .init = function() {
            coef <- self$results$coef
            ciTitle <- paste0(self$options$ciWidth, "% Confidence Interval")
            coef$getColumn("lower")$setSuperTitle(ciTitle)
            coef$getColumn("upper")$setSuperTitle(ciTitle)
            stdTitle <- paste0(self$options$ciWidthStdEst, "% Confidence Interval")
            coef$getColumn("stdLower")$setSuperTitle(stdTitle)
            coef$getColumn("stdUpper")$setSuperTitle(stdTitle)
        },

        # ---------------------------------------------------------------
        .run = function() {
            dep     <- self$options$dep
            covs    <- self$options$covs
            factors <- self$options$factors

            # wait until the user has chosen the variables
            if (is.null(dep) || length(covs) + length(factors) < 1)
                return()

            prep <- .crPrepare(self$data, dep, covs, factors)
            if (is.null(prep))
                return()
            df <- prep$df

            fit <- tryCatch(
                suppressMessages(raiseR::raiseReg(
                    prep$formula, data = df,
                    method    = self$options$method,
                    threshold = self$options$threshold)),
                error = function(e) jmvcore::reject(conditionMessage(e)))

            n      <- fit$n
            resid  <- as.numeric(fit$residuals_inference)
            fitted <- as.numeric(fit$fitted_inference) + mean(df$y)
            stdRes <- resid / fit$sigma

            private$.fillModelFit(fit, resid, n)
            private$.fillCoef(fit, prep)
            private$.fillRaised(fit, prep$nameOf)
            private$.fillCollin(fit, prep)
            private$.fillAssumptions(fit, resid)

            # data for the plots
            if (self$options$qqPlot)
                self$results$qqPlot$setState(list(stdRes = stdRes))
            if (self$options$resPlots) {
                self$results$resPlot$setState(list(fitted = fitted, resid = resid))
                self$results$slPlot$setState(list(fitted = fitted,
                                                  root = sqrt(abs(stdRes))))
            }
            if (self$options$cooks) {
                cd <- as.numeric(stats::cooks.distance(fit))
                self$results$cooksPlot$setState(list(
                    cd = cd, row = as.integer(rownames(df)),
                    cutoff = 4 / n))
            }
            if (self$options$vifPlot) {
                self$results$vifPlot$setState(list(
                    var    = unname(prep$nameOf[rownames(fit$vif)]),
                    before = unname(fit$vif[, "before"]),
                    after  = unname(fit$vif[, "after"]),
                    threshold = self$options$threshold,
                    log = self$options$vifLog))
            }
        },

        # ---------------------------------------------------------------
        .fillModelFit = function(fit, resid, n) {
            sse <- sum(resid^2)
            k   <- fit$p + 2   # slopes + intercept + error variance
            logLik <- -n / 2 * (log(2 * pi) + log(sse / n) + 1)
            fs  <- fit$fstatistic
            self$results$modelFit$setRow(rowNo = 1, values = list(
                r     = sqrt(fit$r.squared),
                r2    = fit$r.squared,
                r2Adj = fit$adj.r.squared,
                aic   = -2 * logLik + 2 * k,
                bic   = -2 * logLik + log(n) * k,
                rmse  = sqrt(sse / n),
                rse   = fit$sigma,
                f     = unname(fs["value"]),
                df1   = unname(fs["numdf"]),
                df2   = unname(fs["dendf"]),
                p     = fit$f.pvalue))
            if (length(fit$dropped) > 0)
                self$results$modelFit$setNote("dropped", paste0(
                    "The model was fitted without the dropped variable(s); ",
                    "see the note under Model Coefficients."))
        },

        # ---------------------------------------------------------------
        .fillCoef = function(fit, prep) {
            ct   <- fit$coef_table
            coef <- self$results$coef
            .crAddCoefRows(coef, prep)
            dfr  <- fit$df.residual
            tCi  <- stats::qt(0.5 + self$options$ciWidth / 200, dfr)
            tStd <- stats::qt(0.5 + self$options$ciWidthStdEst / 200, dfr)
            sdY  <- stats::sd(prep$df$y)

            row <- function(est, se, t, p, scale) {
                list(est = est, se = se, t = t, p = p,
                     lower = est - tCi * se, upper = est + tCi * se,
                     stdEst   = if (is.na(scale)) "" else est * scale,
                     stdLower = if (is.na(scale)) "" else (est - tStd * se) * scale,
                     stdUpper = if (is.na(scale)) "" else (est + tStd * se) * scale)
            }

            coef$setRow(rowKey = ".intercept",
                        values = row(ct[1, 1], ct[1, 2], ct[1, 3], ct[1, 4], NA))

            for (x in prep$cols) {
                if (x %in% fit$dropped) {
                    coef$setRow(rowKey = x, values = list(
                        est = "dropped", se = "", t = "", p = "",
                        lower = "", upper = "", stdEst = "",
                        stdLower = "", stdUpper = ""))
                } else {
                    r <- ct[x, ]
                    scale <- stats::sd(prep$mm[, x]) / sdY
                    coef$setRow(rowKey = x,
                                values = row(r[[1]], r[[2]], r[[3]], r[[4]], scale))
                }
            }

            coef$setNote("method", paste0(
                if (self$options$method == "sequential") "Sequential" else "Simultaneous",
                " raise regression, VIF threshold = ", self$options$threshold, "."))
            if (length(self$options$factors) > 0)
                coef$setNote("factors", paste(
                    "Factors are dummy coded: each row compares a level with the",
                    "first (reference) level, as in jamovi's Linear Regression."))
            if (length(fit$dropped) > 0)
                coef$setNote("dropped", paste0(
                    "Dropped from the model (its raise parameter would be too large): ",
                    paste(prep$nameOf[fit$dropped], collapse = ", "), "."))
        },

        # ---------------------------------------------------------------
        .fillRaised = function(fit, nameOf) {
            raised <- self$results$raised
            k <- fit$k
            if (length(k) == 0) {
                raised$setNote("none",
                    "No variable reached the threshold, so no raising was needed.")
            } else if (raised$rowCount == 0) {
                for (nm in names(k))
                    raised$addRow(rowKey = nm, values = list(
                        var = nameOf[[nm]], k = unname(k[[nm]])))
            }
        },

        # ---------------------------------------------------------------
        .fillCollin = function(fit, prep) {
            if (self$options$collinTable) {
                collin <- self$results$collin
                .crAddCollinRows(collin, prep)
                for (x in prep$cols) {
                    collin$setRow(rowKey = x, values = list(
                        vifBefore  = fit$vif[x, "before"],
                        vifAfter   = private$.num(fit$vif[x, "after"]),
                        svifBefore = fit$svif[x, "before"],
                        svifAfter  = private$.num(fit$svif[x, "after"])))
                }
            }
            if (self$options$cnTable) {
                self$results$cn$setRow(rowNo = 1, values = list(
                    before = unname(fit$cn["before"]),
                    after  = unname(fit$cn["after"])))
            }
        },

        # ---------------------------------------------------------------
        .fillAssumptions = function(fit, resid) {
            if (self$options$durbin) {
                n <- length(resid)
                auto <- sum(resid[-1] * resid[-n]) / sum(resid^2)
                dw <- try(lmtest::dwtest(fit, alternative = "two.sided"), silent = TRUE)
                if ( ! inherits(dw, "try-error"))
                    self$results$durbin$setRow(rowNo = 1, values = list(
                        autoCor = auto, dw = unname(dw$statistic), p = dw$p.value))
            }
            if (self$options$homo) {
                homo <- self$results$homo
                # Breusch-Pagan, studentized (Koenker) form: lmtest default
                bp <- try(lmtest::bptest(fit), silent = TRUE)
                if ( ! inherits(bp, "try-error"))
                    homo$setRow(rowNo = 1, values = list(
                        test = "Breusch\u2013Pagan",
                        stat = unname(bp$statistic), df = unname(bp$parameter),
                        p = bp$p.value))
                # Non-constant variance score test (Cook-Weisberg), on fitted values
                nv <- try(car::ncvTest(fit), silent = TRUE)
                if ( ! inherits(nv, "try-error"))
                    homo$setRow(rowNo = 2, values = list(
                        test = "NCV (score test)",
                        stat = nv$ChiSquare, df = nv$Df, p = nv$p))
                homo$setNote("tests", paste(
                    "Breusch\u2013Pagan: studentized (Koenker) form, against all predictors.",
                    "NCV: Cook\u2013Weisberg score test, against the fitted values."))
            }
            if (self$options$norm) {
                sw <- try(stats::shapiro.test(resid), silent = TRUE)
                if ( ! inherits(sw, "try-error"))
                    self$results$norm$setRow(rowNo = 1, values = list(
                        stat = unname(sw$statistic), p = sw$p.value))
                else
                    self$results$norm$setNote("n",
                        "Shapiro-Wilk needs between 3 and 5000 observations.")
            }
        },

        .num = function(x) if (is.na(x)) "" else x,

        # ---- plots ------------------------------------------------------
        # Point size and line width are a little larger than the ggplot2
        # defaults so that the plots stay clear on screen and when exported.

        .qqPlot = function(image, ggtheme, theme, ...) {
            if (is.null(image$state)) return(FALSE)
            d <- data.frame(s = image$state$stdRes)
            p <- ggplot2::ggplot(d, ggplot2::aes(sample = s)) +
                ggplot2::geom_abline(slope = 1, intercept = 0,
                                     colour = "firebrick3", linewidth = 0.9) +
                ggplot2::stat_qq(colour = theme$color[1], size = 2.6) +
                ggplot2::labs(x = "Theoretical Quantiles",
                              y = "Standardized Residuals") +
                ggtheme
            print(p)
            TRUE
        },

        .resPlot = function(image, ggtheme, theme, ...) {
            if (is.null(image$state)) return(FALSE)
            d <- data.frame(x = image$state$fitted, y = image$state$resid)
            p <- ggplot2::ggplot(d, ggplot2::aes(x = x, y = y)) +
                ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                                    colour = "grey40", linewidth = 0.8) +
                ggplot2::geom_point(colour = theme$color[1], size = 2.6) +
                ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = FALSE,
                                     colour = "firebrick3", linewidth = 1.1) +
                ggplot2::labs(x = "Fitted values", y = "Residuals") +
                ggtheme
            print(p)
            TRUE
        },

        .slPlot = function(image, ggtheme, theme, ...) {
            if (is.null(image$state)) return(FALSE)
            d <- data.frame(x = image$state$fitted, y = image$state$root)
            p <- ggplot2::ggplot(d, ggplot2::aes(x = x, y = y)) +
                ggplot2::geom_point(colour = theme$color[1], size = 2.6) +
                ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = FALSE,
                                     colour = "firebrick3", linewidth = 1.1) +
                ggplot2::labs(x = "Fitted values",
                              y = expression(sqrt("|Standardized residuals|"))) +
                ggtheme
            print(p)
            TRUE
        },

        .cooksPlot = function(image, ggtheme, theme, ...) {
            if (is.null(image$state)) return(FALSE)
            s <- image$state
            d <- data.frame(row = s$row, cd = s$cd)
            d$high <- d$cd > s$cutoff
            p <- ggplot2::ggplot(d, ggplot2::aes(x = row, y = cd)) +
                ggplot2::geom_segment(ggplot2::aes(xend = row, yend = 0,
                                                   colour = high),
                                      linewidth = 0.9) +
                ggplot2::geom_hline(yintercept = s$cutoff, linetype = "dashed",
                                    colour = "firebrick3", linewidth = 0.9) +
                ggplot2::annotate("text", x = max(d$row), y = s$cutoff,
                                  label = "4/n", vjust = -0.6, hjust = 1,
                                  colour = "firebrick3", size = 4.5) +
                ggplot2::scale_colour_manual(
                    values = c(`FALSE` = theme$color[1], `TRUE` = "firebrick3"),
                    guide = "none") +
                ggplot2::labs(x = "Observation (row number)",
                              y = "Cook's distance") +
                ggtheme
            if (any(d$high))
                p <- p + ggplot2::geom_text(data = d[d$high, ],
                                            ggplot2::aes(label = row),
                                            vjust = -0.5, size = 4.2,
                                            colour = "firebrick3")
            print(p)
            TRUE
        },

        .vifPlot = function(image, ggtheme, theme, ...) {
            if (is.null(image$state)) return(FALSE)
            s <- image$state
            d <- data.frame(
                var   = factor(rep(s$var, 2), levels = s$var[order(s$before)]),
                when  = factor(rep(c("Before", "After"), each = length(s$var)),
                               levels = c("Before", "After")),
                value = c(s$before, s$after))
            d <- d[!is.na(d$value), ]
            p <- ggplot2::ggplot(d, ggplot2::aes(x = var, y = value, fill = when)) +
                ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8),
                                  width = 0.75) +
                ggplot2::geom_hline(yintercept = s$threshold, linetype = "dashed",
                                    colour = "grey20", linewidth = 0.9) +
                ggplot2::scale_fill_manual(values = c(Before = "#C62828",
                                                      After  = "#2E7D32")) +
                ggplot2::coord_flip() +
                ggplot2::labs(x = NULL, fill = NULL,
                              y = if (isTRUE(s$log)) "VIF (log scale)" else "VIF") +
                ggtheme
            if (isTRUE(s$log))
                p <- p + ggplot2::scale_y_log10(labels = function(x)
                    format(x, big.mark = ",", scientific = FALSE, trim = TRUE))
            print(p)
            TRUE
        })
)

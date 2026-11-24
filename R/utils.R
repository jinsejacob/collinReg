
# Shared helpers for the Ridge and Liu analyses of collinReg.

# Prepare a clean data frame with simple internal names (y, x1, x2, ... for
# covariates and f1, f2, ... for factors), so that variable names with spaces
# or symbols are safe. Row names keep the row numbers of the jamovi data set.
# Factors are dummy coded with treatment contrasts (first level = reference),
# exactly as lm() and raiseR do.
# Returns NULL while fewer than two predictor columns are available.
.crPrepare <- function(data, dep, covs, factors = NULL) {
    df <- data.frame(y = jmvcore::toNumeric(data[[dep]]))
    cInt <- character()
    fInt <- character()
    for (i in seq_along(covs)) {
        nm <- paste0("x", i)
        df[[nm]] <- jmvcore::toNumeric(data[[covs[i]]])
        cInt <- c(cInt, nm)
    }
    for (i in seq_along(factors)) {
        nm <- paste0("f", i)
        df[[nm]] <- factor(data[[factors[i]]], ordered = FALSE)
        fInt <- c(fInt, nm)
    }
    rownames(df) <- seq_len(nrow(df))
    df <- df[stats::complete.cases(df), , drop = FALSE]
    for (nm in fInt)
        df[[nm]] <- droplevels(df[[nm]])
    for (i in seq_along(fInt))
        if (nlevels(df[[fInt[i]]]) < 2)
            jmvcore::reject(sprintf(
                'The factor "%s" needs at least two levels with complete data.',
                factors[i]))

    terms <- c(cInt, fInt)
    formula <- stats::as.formula(paste("y ~", paste(terms, collapse = " + ")))
    mm <- stats::model.matrix(formula, df)
    cols <- colnames(mm)[-1]
    if (length(cols) < 2)
        return(NULL)
    if (nrow(df) <= length(cols) + 1)
        jmvcore::reject("Not enough complete observations for this model.")

    # readable label of every design column
    asg <- attr(mm, "assign")[-1]
    labels <- character(length(cols))
    for (j in seq_along(cols)) {
        t <- terms[asg[j]]
        if (t %in% cInt) {
            labels[j] <- covs[match(t, cInt)]
        } else {
            lev <- substring(cols[j], nchar(t) + 1)
            ref <- levels(df[[t]])[1]
            labels[j] <- paste0(factors[match(t, fInt)], " (", lev, " \u2013 ", ref, ")")
        }
    }
    list(df = df, mm = mm, formula = formula, cols = cols, labels = labels,
         nameOf = stats::setNames(labels, cols))
}

# Add the coefficient rows once (intercept + one row per design column)
.crAddCoefRows <- function(table, prep) {
    if (table$rowCount > 0)
        return()
    table$addRow(rowKey = ".intercept", values = list(term = "Intercept"))
    for (j in seq_along(prep$cols))
        table$addRow(rowKey = prep$cols[j], values = list(term = prep$labels[j]))
}

# Add one row per design column to a collinearity table
.crAddCollinRows <- function(table, prep) {
    if (table$rowCount > 0)
        return()
    for (j in seq_along(prep$cols))
        table$addRow(rowKey = prep$cols[j], values = list(var = prep$labels[j]))
}

# Run an expression, keep its warnings as text instead of stopping
.crCollect <- function(expr) {
    warns <- character()
    value <- withCallingHandlers(
        tryCatch(expr, error = function(e) jmvcore::reject(conditionMessage(e))),
        warning = function(w) {
            warns <<- c(warns, conditionMessage(w))
            invokeRestart("muffleWarning")
        },
        message = function(m) invokeRestart("muffleMessage"))
    list(value = value, warnings = warns)
}

# ---- plots -------------------------------------------------------------

.crQQPlot <- function(stdRes, ggtheme, theme) {
    d <- data.frame(s = stdRes)
    p <- ggplot2::ggplot(d, ggplot2::aes(sample = s)) +
        ggplot2::geom_abline(slope = 1, intercept = 0,
                             colour = "firebrick3", linewidth = 0.9) +
        ggplot2::stat_qq(colour = theme$color[1], size = 2.6) +
        ggplot2::labs(x = "Theoretical Quantiles", y = "Standardized Residuals") +
        ggtheme
    print(p)
    TRUE
}

.crResPlot <- function(fitted, resid, ggtheme, theme) {
    d <- data.frame(x = fitted, y = resid)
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
}

# Trace plot: standardized coefficients against the biasing parameter.
# state: list(grid, coefs (matrix, one column per variable), vars, chosen, xlab)
.crTracePlot <- function(state, ggtheme, theme) {
    s <- state
    d <- data.frame(
        param = rep(s$grid, times = length(s$vars)),
        coef  = as.vector(s$coefs),
        var   = factor(rep(s$vars, each = length(s$grid)), levels = s$vars))
    p <- ggplot2::ggplot(d, ggplot2::aes(x = param, y = coef, colour = var)) +
        ggplot2::geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.6) +
        ggplot2::geom_line(linewidth = 1.1) +
        ggplot2::geom_vline(xintercept = s$chosen, linetype = "dashed",
                            colour = "grey20", linewidth = 0.9) +
        ggplot2::labs(x = s$xlab, y = "Standardized coefficient", colour = NULL) +
        ggtheme
    print(p)
    TRUE
}

# Fill the VIF and condition number tables (diagnostics of the predictors)
.crCollin <- function(results, options, prep) {
    if (options$collinTable) {
        .crAddCollinRows(results$collin, prep)
        v <- raiseR::vif(prep$formula, data = prep$df)
        for (j in seq_along(prep$cols))
            results$collin$setRow(rowKey = prep$cols[j],
                                  values = list(vif = unname(v[prep$cols[j]])))
    }
    if (options$cnTable) {
        cnv <- raiseR::cn(prep$formula, data = prep$df)
        results$cn$setRow(rowNo = 1, values = list(cn = unname(cnv$cn)))
    }
}

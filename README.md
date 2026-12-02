# collinReg: regression methods for multicollinearity in jamovi

`collinReg` is a [jamovi](https://www.jamovi.org) module for linear regression
when the predictors are highly correlated (multicollinearity). It gives a
point-and-click screen for the methods of the
[raiseR](https://CRAN.R-project.org/package=raiseR) R package.

## Analyses

| Menu item | Method | Output |
|---|---|---|
| **Raise Regression** | Raise regression (sequential or simultaneous) | Estimates with SE, t and p-values; R², adjusted R², AIC, BIC, RMSE, residual SE, F test; raise parameters; VIF, SVIF and condition number before and after raising; assumption checks and plots |
| **Ridge Regression** | Ridge regression (Hoerl and Kennard, 1970) | Biasing parameter k (automatic or fixed); estimates with approximate SE; fit measures; VIF and condition number; ridge trace plot |
| **Liu Regression** | Liu regression (Liu, 1993) | Biasing parameter d (optimal, Liu formula, or fixed); estimates with approximate SE; fit measures; VIF and condition number; Liu trace plot |

As in jamovi's Linear Regression, put the outcome in **Dependent Variable**,
numeric predictors in **Covariates** and categorical predictors in **Factors**
(dummy coded; the first level is the reference level).

Ridge and Liu estimators are biased, so no t-tests or p-values are given for
them, only estimates and approximate standard errors.

## Installation

From the jamovi library (after the module is published): click the **+**
icon (top right) → **jamovi library** → find *collinReg* → **Install**.

## References

- García, C. G., Pérez, J. G. and Liria, J. S. (2011). The raise method. An
  alternative procedure to estimate the parameters in presence of collinearity.
  *Quality & Quantity*, 45(2), 403-423.
- Jacob, J. and Varadharajan, R. (2023). Simultaneous raise regression: a novel
  approach to combating collinearity in linear regression models.
  *Quality & Quantity*, 57(5), 4365-4386. <https://doi.org/10.1007/s11135-022-01557-9>
- Jacob, J. and Varadharajan, R. (2023). Raise estimation: An alternative
  approach in the presence of problematic multicollinearity.
  *Mathematics and Statistics*, 11(1), 51-64. <https://doi.org/10.13189/ms.2023.110106>
- Hoerl, A. E. and Kennard, R. W. (1970). Ridge regression: Biased estimation
  for nonorthogonal problems. *Technometrics*, 12(1), 55-67.
- Hoerl, A. E. and Kennard, R. W. (1981). Ridge regression-1980: Advances,
  algorithms, and applications. *American Journal of Mathematical and
  Management Sciences*, 1(1), 5-83.
- Liu, K. (1993). A new class of biased estimate in linear regression.
  *Communications in Statistics - Theory and Methods*, 22(2), 393-402.

## Author and licence

Jinse Jacob, Department of Statistics, Government Victoria College, Palakkad.
Licence: GPL (>= 3).

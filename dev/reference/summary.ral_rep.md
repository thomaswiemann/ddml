# Summary for RAL Rep Objects

Aggregates coefficient estimates and covariance matrices across
independent replications.

## Usage

``` r
# S3 method for class 'ral_rep'
summary(
  object,
  aggregation = c("median", "mean", "spectral"),
  type = "HC1",
  ...
)

# S3 method for class 'summary.ral_rep'
print(x, digits = 3, ...)
```

## Arguments

- object:

  An object inheriting from class `ral_rep`.

- aggregation:

  Character string. Aggregation rule.

- type:

  Character. HC type. Default `"HC1"`.

- ...:

  Currently unused.

- x:

  An object of class `summary.ral_rep`.

- digits:

  Number of significant digits. Default 3.

## Value

An object of class `"summary.ral_rep"`.

## Details

Aggregates point estimates and covariance matrices across the \\S\\
replications using
[`coef.ral_rep`](https://thomaswiemann.com/ddml/dev/reference/coef.ral_rep.md)
and
[`vcov.ral_rep`](https://thomaswiemann.com/ddml/dev/reference/vcov.ral_rep.md);
see
[`vcov.ral_rep`](https://thomaswiemann.com/ddml/dev/reference/vcov.ral_rep.md)
for the aggregation formulas under `"median"`, `"mean"`, and
`"spectral"`.

## References

Chernozhukov V, Chetverikov D, Demirer M, Duflo E, Hansen C B, Newey W,
Robins J (2018). "Double/debiased machine learning for treatment and
structural parameters." The Econometrics Journal, 21(1), C1-C68.

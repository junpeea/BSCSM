# Predict relative hazard or survival under posterior draws

Predict relative hazard or survival under posterior draws

## Usage

``` r
predict_bscsm(
  object,
  newdata,
  Z = NULL,
  times = NULL,
  type = c("relative_hazard", "survival"),
  summary = TRUE
)
```

## Arguments

- object:

  A fitted BSCSM object.

- newdata:

  Data frame with columns `location`, `x`, and optionally fixed-effect
  columns represented by `Z`.

- Z:

  Optional numeric matrix aligned with `newdata`.

- times:

  Optional positive times. If omitted, returns relative hazards.

- type:

  `"relative_hazard"` or `"survival"`.

- summary:

  Return posterior mean/median/interval if TRUE.

## Value

Matrix of draws or summarized data frame.

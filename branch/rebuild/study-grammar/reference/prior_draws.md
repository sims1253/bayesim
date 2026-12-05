# Generate data from parameters drawn from a prior

`prior_draws()` makes a
[`study()`](https://sims1253.github.io/bayesim/reference/study.md)
generator. For each dataset it draws the true parameters with `prior`
and then the data with `simulate`. When the methods fit the same prior,
the posterior ranks of the truth are uniform;
[`measure_sbc_rank()`](https://sims1253.github.io/bayesim/reference/study-measures.md)
checks this.

## Usage

``` r
prior_draws(prior, simulate)
```

## Arguments

- prior:

  `function(condition)` that returns a named numeric vector of parameter
  values.

- simulate:

  `function(truth, condition)` that returns the data.

## Value

A generator. Each dataset is `list(truth = , data = )`. Built-in
measurements read `truth` from it.

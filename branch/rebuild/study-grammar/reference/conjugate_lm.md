# A conjugate normal linear model

`conjugate_lm()` is a
[`study_method()`](https://sims1253.github.io/bayesim/reference/study_method.md)
for the model `y ~ normal(X beta, sigma)` with a known `sigma` and
independent `normal(prior_mean, prior_sd)` priors on `beta`. The
posterior is exact, so the method needs no sampler. It is useful to test
a study design and to check calibration.

## Usage

``` r
conjugate_lm(prior_mean = 0, prior_sd = 1, sigma = 1, draws = 1000)
```

## Arguments

- prior_mean, prior_sd:

  Prior mean and standard deviation of each coefficient.

- sigma:

  Known residual standard deviation.

- draws:

  Number of posterior draws for the `draws` artifact.

## Value

A `bayesim_study_method` with the artifact `draws`, a matrix with one
column per coefficient.

## Details

The method expects datasets of the form that
[`prior_draws()`](https://sims1253.github.io/bayesim/reference/prior_draws.md)
makes, where `data` is `list(X = , y = )`. The column names of `X` are
the parameter names.

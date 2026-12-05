# Keep artifacts after a fit

Kept artifacts let later runs add measurements without fitting again.
Keep `fit` to store the native fit object. Keep `data` to store each
dataset once instead of generating it again. Artifacts that are not kept
are deleted when no measurement or comparison needs them any more.

## Usage

``` r
with_retention(study, artifacts = character(), compress = "gzip")
```

## Arguments

- study:

  A [`study()`](https://sims1253.github.io/bayesim/reference/study.md)
  declaration.

- artifacts:

  Names of artifacts to keep.

- compress:

  Compression for stored artifacts: `"gzip"`, `"bzip2"` or `"xz"`.

## Value

The declaration with the retention set.

## Details

Retention changes only what a later run must compute again, not its
results. A later run that needs an artifact that was not kept fits again
on the same stream, which gives the same fit when the fit depends only
on its seed.

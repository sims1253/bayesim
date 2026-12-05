# the renamed generics must not mask common foreign generics.
# bayesim no longer exports fit / compute / log_lik / diagnostics, so loading it
# alongside brms/dplyr must leave those names resolving to the foreign package.
# This file is fast-tier analytic; the brms dispatch companion lives in
# test-brms-fitter.R (backend tier) so it actually executes.

describe("renamed generics do not mask foreign packages", {
  it("bayesim does not export fit / compute / log_lik / diagnostics", {
    ns <- asNamespace("bayesim")
    exports <- getNamespaceExports(ns)
    expect_false("fit" %in% exports)
    expect_false("compute" %in% exports)
    expect_false("log_lik" %in% exports)
    expect_false("diagnostics" %in% exports)
    # ...and the new names are exported.
    expect_true("fit_model" %in% exports)
    expect_true("compute_metric" %in% exports)
    expect_true("log_lik_matrix" %in% exports)
    expect_true("fit_diagnostics" %in% exports)
  })
})

describe("study measures do not mask yardstick or Metrics", {
  it("exports the measures under measure_ and compare_ names", {
    exports <- getNamespaceExports(asNamespace("bayesim"))
    for (old in c(
      "coverage",
      "bias",
      "rmse",
      "sbc_rank",
      "paired_difference"
    )) {
      expect_false(old %in% exports, label = old)
    }
    for (new in c(
      "measure_coverage",
      "measure_bias",
      "measure_rmse",
      "measure_sbc_rank",
      "compare_paired"
    )) {
      expect_true(new %in% exports, label = new)
    }
  })
})

# Tests for ppdpps.R

bosonc <- create_dummydata("flexbosms")
fits <- fit_ends_mods_par(bosonc)
params <- fits |> purrr::map(~find_bestfit(.x, "aic")$fit)

pull_surv <- function(timevar, endpoint, method, psmtype="simple") {
  gr <- graph_psm_survs(timevar, endpoint, ptdata=bosonc, dpam=params, psmtype=psmtype)
  gr$data$Survival[gr$data$Method==method]
}

test_that("Unadjusted survival matches the fitted model at the requested times", {
  timevar <- 6*(0:10)
  expect_equal(pull_surv(timevar, "OS", "Unadjusted"),
               calc_surv(timevar, survobj=params$os), tolerance=1e-5)
  expect_equal(pull_surv(timevar, "PFS", "Unadjusted"),
               calc_surv(timevar, survobj=params$pfs), tolerance=1e-5)
})

test_that("Survival at a given time does not depend on the other times requested", {
  for (endpoint in c("TTP", "PPD", "PFS", "OS", "PPS")) {
    expect_equal(pull_surv(c(0, 10, 20), endpoint, "Adjusted")[3],
                 pull_surv(20, endpoint, "Adjusted"))
  }
})

test_that("Survival is one at time zero for all endpoints", {
  for (endpoint in c("TTP", "PPD", "PFS", "OS", "PPS")) {
    expect_equal(pull_surv(c(0, 10), endpoint, "Adjusted")[1], 1)
    expect_equal(pull_surv(c(0, 10), endpoint, "Unadjusted")[1], 1)
  }
})

test_that("Survival is NA with a warning where the hazard cannot be integrated", {
  # Fitted PFS and OS curves cross, so the unadjusted PPS hazard diverges
  expect_warning(surv <- pull_surv(c(10, 520), "PPS", "Unadjusted"), "Cannot integrate PPS hazard")
  expect_equal(is.na(surv), c(FALSE, TRUE))
})

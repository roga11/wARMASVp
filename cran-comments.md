## Submission

This is a patch release (0.3.0 -> 0.3.1) with a single bug fix. The
log-likelihood returned by the mixture filter,
`filter_svp(method = "mixture")$loglik`, omitted the term -0.5 * log(2 * pi)
for each observation. It is now included, as it already was for the other two
filters.

User-visible changes that can alter existing results:

* The mixture-filter log-likelihood is lower by T * 0.5 * log(2 * pi), and the
  `AIC_Kalman`, `BIC_Kalman` and `AICc_Kalman` criteria computed with that
  filter are higher by T * log(2 * pi), where T is the number of observations.
  The shift does not depend on the model, so selected orders and differences
  between models are unchanged, as are filtered states and forecasts.

There are no changes to function arguments or return structures.

## R CMD check results

0 errors | 0 warnings | 1 note

* The NOTE lists "Chib" and "Shephard" as possibly misspelled words in
  DESCRIPTION. These are author surnames (Kim, Shephard and Chib, 1998) and
  are spelled correctly.

## Test environments

* macOS Sonoma 14.2.1, R 4.4.0 (local)
* Windows Server 2022, R oldrelease 4.5.3 (win-builder)
* Windows Server 2022, R release 4.6.2 (win-builder)
* Windows Server 2022, R devel (win-builder)

## Reverse dependencies

There are no reverse dependencies.

## Notes

* Slow tests (MMC optimization, particle filter) are wrapped with
  `skip_on_cran()` to keep CRAN check times reasonable.

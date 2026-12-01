## Submission

This is a feature and bug-fix release, about three months after 0.2.0.

## Test environments

* local: macOS 27.2.1, R 4.6.1 (2026-06-24), aarch64-apple-darwin23:
  0 errors | 0 warnings | 1 note (`Skipping checking math rendering: package
  'V8' unavailable`, a local tooling note that does not concern the package)
* win-builder: R-devel (2026-11-17 r90926 ucrt), Windows Server 2022 x64:
  Status: OK (0 errors | 0 warnings | 0 notes)
* win-builder: R-release 4.6.2 (2026-10-29 ucrt), Windows Server 2022 x64:
  Status: OK (0 errors | 0 warnings | 0 notes)

## R CMD check results

0 errors | 0 warnings | 0 notes on win-builder (R-devel and R-release). The
single local note concerns the optional `V8` package on the test machine, not
the package itself.

## Changes in this version

* `model_space(mc3 = TRUE)` gains `swap`: a proportion of proposals exchange
  one included regressor for one excluded regressor. Swaps are symmetric and
  let the sampler move between models of the maximum size directly, which it
  previously could not do in a reduced model space. `swap = 0` reproduces the
  0.2.0 sampler exactly.
* `model_space(mc3 = TRUE)` gains `start`, the model the chain starts from,
  so independent chains can be compared.
* Bug fixes: `best_models(best = 1)` failed; `bma()` failed on a model space
  containing a single model; the prior model size reported by `bma()` for a
  reduced model space did not match the renormalized prior actually used.
* The vignette's internal cross-references, lost in an earlier conversion,
  are restored.
* `DESCRIPTION` now carries `URL` and `BugReports`.

Results from an enumerated model space are unchanged from 0.2.0, apart from
the corrected prior model size for a reduced space.

## Downstream dependencies

There are none.

## Submission

guidedPLS 1.3.0 (update of 1.2.1).

* guidedPLS() has a new argument `solver` (added last; existing calls are
  unchanged). The new exact "qr" solver computes the same singular value
  decomposition without forming the feature-by-feature matrix and is used by
  default when the number of metadata columns is smaller than the numbers of
  features.
* New function aggrPCA() (metadata-aggregated PCA).
* Fixed: fullrank = TRUE with k = 1 failed in 1.2.1; the documentation of
  `fullrank` was inverted.
* No new dependencies.

## Test environments

* Linux (Rocky/RHEL 9, x86_64), R 4.4.3 (conda-forge)
* Linux (Rocky/RHEL 9, x86_64), R 4.4.3
* Linux (Rocky/RHEL 9, x86_64), R 3.6.3

## R CMD check results

0 errors | 1 warning | 1 note (R CMD check --as-cran --no-manual, R 4.4.3)

* WARNING: 'qpdf' is needed for checks on size reduction of PDFs.
  qpdf is not installed on the local machine.
* NOTE: unable to verify current time (no network access to the time
  server from the local machine).

## Reverse dependencies

There are no reverse dependencies on CRAN.

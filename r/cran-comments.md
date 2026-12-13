## Resubmission

This is a resubmission. In this version I have:

* Put the software names 'Python' and 'TypeScript' in single quotes in the
  Description field of DESCRIPTION, as requested.

## New submission

This is the first submission of renewal.

## Test environments

* local macOS (aarch64-apple-darwin), R 4.5.2: `R CMD check --as-cran`
* GitHub Actions: Ubuntu, R release

## R CMD check results

0 errors | 0 warnings | 1 note

* New submission.

The implementation is checked against high-precision reference values
(tests/testthat/vectors.json) shared with the Python and TypeScript
implementations in the same repository.

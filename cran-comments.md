# nmaINLA 1.2.0

This is an update of a package that is on CRAN.

* It adds a prior that the developers of INLA recommend, and fixes several bugs
  (see NEWS.md).
* It fixes the NOTE in the CRAN checks of version 1.1.0: CITATION now uses
  `bibentry()` and `c()` instead of `citEntry()` and `personList()`.

## Test environments

* local macOS (arm64), R 4.6.2, with INLA 26.8.22 and without INLA
* GitHub Actions, Windows, R release, with INLA stable and testing

## R CMD check results

0 errors, 0 warnings, 2 notes. Both notes are about tools that are missing on the
local machine (pandoc, and a recent version of HTML Tidy).

INLA, in Suggests, is not in a mainstream repository. It is available from the
repository in the field Additional_repositories, and the package uses it
conditionally.

## Reverse dependencies

There are no reverse dependencies.

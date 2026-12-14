## Test environments

* Local Linux (x86_64, GCC 16.2.1, R 4.6.2), bundled offline HiGHS v1.16.0 via CMake
* GitHub Actions (ubuntu-latest, R release)
* GitHub Actions (macos-latest, R release)
* GitHub Actions (windows-latest, R release)
* CRAN Win-Builder (`devtools::check_win_devel()`, R-devel, x86_64-w64-mingw32, GCC 14.3.0)
* CRAN Mac-Builder (`devtools::check_mac_release()`, R-release, aarch64-apple-darwin23, Apple clang 17.0.0)

## R CMD check results

0 errors | 0 code warnings | 1 note (expected on CRAN)

* `New submission` (first CRAN release of `cbmR`).
* On local Linux without `devscripts`, `R CMD check --as-cran` reports missing
  `checkbashisms` (installed in Ubuntu CI) and host-distro `Makeconf` flags.
* The package bundles a trimmed C++ source archive of the MIT-licensed 'HiGHS'
  v1.16.0 optimization library (`src/highs_src.tar.gz`, 1.44 MB; complete built
  source tarball < 2.0 MB) so it builds offline on Linux, macOS, and Windows
  ('Rtools' / Win-Builder) via CMake whenever a system 'HiGHS' library is not
  detected.

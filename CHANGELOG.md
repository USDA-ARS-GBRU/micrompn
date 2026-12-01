# Version 1.1.0

This release fixes several bugs that affected results, drops support for end-of-life Python versions, and
hardens the build, CI and Docker image. **Results from earlier versions may have incorrect `sample` labels
(see below); the MPN values themselves were not affected.**

## Important changes

- **Sample labels in the output were wrong when plate names contain an underscore.** The `sample` column
  was derived by splitting `<plate>_<sample>` on `_`, so a plate named `plate_3` was reported as sample `3`, and
  `RFP_1_plate_1` as sample `1`. Samples are now labeled from the wellmap layout. MPN, adjusted MPN, bounds and rarity
  were computed per plate and sample correctly and are unchanged, but with several samples per plate the old labels
  were identical within a plate. Re-run past analyses if you relied on the `sample` column
- **Python 3.10 or later is now required.** Python 3.8 and 3.9 are end of life, and the patched `setuptools` and
  `pytest` releases require 3.10. The package is tested on Python 3.10, 3.11, 3.12, 3.13 and 3.14
- **`--zero_padded` is deprecated and ignored.** Well names are now normalized, so `A1`, `A01` and `a1` are all accepted

## Security

- Build requirement is now `setuptools>=84.1.0` (fixes GHSA-h35f-9h28-mq5c / CVE-2026-59890, GHSA-xmj3-9gf7-h52w,
  and earlier setuptools advisories including CVE-2025-47273 and CVE-2024-6345)
- Test requirement is now `pytest>=9.0.3` (fixes CVE-2025-71176)
- GitHub Actions are pinned to commit SHAs, workflows use least-privilege `permissions`, and checkouts do not persist
  credentials
- The Docker image no longer uses the end-of-life `python:buster` base, runs as a non-root user, and is published with
  SBOM and provenance attestations
- Added a dependency review check on pull requests and a Dependabot configuration (pip, GitHub Actions, Docker; weekly,
  grouped, with a 7-day cooldown)

## Bug fixes

Results
- Samples are labeled from the wellmap layout instead of the plate name (see above)
- MPN and confidence limits are accurate for very small dilutions. `1 - exp(-x)` was replaced with `-expm1(-x)`;
  previously the estimate could silently stick at the 1e-4 search bound (for example, 1e-12 dilutions gave 0.0001
  instead of about 5.6e11). Root-finding ranges now scale with the dilutions
- The likelihood-ratio (`LR`) confidence interval no longer fails when the upper limit is more than 5 times the estimate
- Wells without a measurement are no longer counted as tubes
- `trim_counts` returns the untrimmed data (with a warning) instead of empty arrays when counts are not monotone

Crashes
- Samples with all wells positive no longer crash the run (`TypeError: 'float' object cannot be interpreted as an
  integer` from scipy's root finder). This affected any plate that was not diluted enough
- `--row_name` / `--col_name` no longer crash
- `--data` as a directory now works. File names were not joined to the directory, and non-csv files are ignored
- `split_dataframe` returns a numpy array again with pandas 3, which fixes the test failure seen with newer pandas
- csv files with spaces after the commas, as shown in the README, are read correctly
- `micrompn` no longer fails with a confusing error when the plate data does not match the layout

Clear errors replace obscure ones for:
- no layout wells found in the plate data, or only some (partial matches are skipped with a warning)
- layouts without `sample` or `dilution`
- missing columns in the plate data, malformed well names, non-numeric values (such as `OVRFLW`), and duplicate
  wells for a plate
- the same plate and well appearing in more than one data file
- a missing `--data` path, or a directory with no `.csv` files
- an unknown `CI_method` in `mpn()` (previously `UnboundLocalError`)
- a failure while estimating one sample now names the plate and sample

Logging and output
- Importing the package no longer creates `micrompn.log` in the working directory
- Log messages are no longer duplicated, and logging uses a named `micrompn` logger
- Removed the debug printing of dataframes to the terminal
- Regenerated `micrompn/data/example1-output.csv` and the README sample output; the old files had identical upper and
  lower bounds and plate-number sample labels
- The README example now uses `--trim_positives`

## Packaging and API

- Test dependencies moved from `requirements.txt` (removed) to a `test` extra: `pip install -e ".[test]"`
- `pyproject.toml`: SPDX license expression (`CC0-1.0`), `setuptools-scm>=8` with `version_file`, explicit
  `package-data` for the bundled example data, and a corrected `MANIFEST.in`; classifiers list Python 3.10-3.14
- The package exports explicit names instead of star-imports, and adds `count_wells`. `micrompn.mpn` and
  `micrompn.main` remain the functions of those names, not modules. `from micrompn.mpn import ...` still works
- `micrompn.__version__` is available, and falls back to `unknown` when running from an unbuilt source tree
- `import_plate` raises `ValueError` (not `AssertionError`) when no well or row and column columns are given;
  `is_file_or_directory` raises `FileNotFoundError` for a missing path
- Removed dead code: unreachable statements, an invalid `except` clause, unused imports and a commented-out check

## Docker

- The image is built from the checked-out source instead of cloning `main` from GitHub
- Multi-stage build on a digest-pinned `python:3.13-slim-trixie` base, running as a non-root user (uid 1000) with
  `/data` as the working directory. When mounting a host folder, you may need `docker run --user $(id -u)`
- The default command is now `micrompn --help`
- The build context is the repository root: `docker build -f docker/Dockerfile .`
- Added a `.dockerignore`

## CI

- `.github/workflows/gchr-deploy.yml` was renamed to `docker-publish.yml`. It now builds on pull requests without
  pushing, smoke-tests the image, and publishes to GHCR from `main` and `v*` tags
- The Python workflow tests Python 3.10-3.14, runs weekly to catch breakage from new upstream releases, and has
  concurrency limits and timeouts
- Added a job that builds the sdist and wheel, runs `twine check`, and runs the example from the installed wheel
- Tests run with coverage, which must stay at or above 95%, and with deprecation and future warnings treated as errors
- Added `.gitignore`
- Manual runs ("Run workflow" in the Actions tab) now have options. The Python workflow can run a chosen list of Python
  versions and skip the wheel build check. The Docker workflow builds and smoke-tests only by default and publishes to
  GHCR only when `push` is ticked, with an optional extra image tag

## Tests

- 97 tests (up from 15) with about 99% coverage of the package
- New end-to-end tests of the command line, `import_plate`, `process_plate`, logging, directory input and the
  bundled 96- and 384-well examples
- New numerical tests, including invariance to the scale of the dilutions, and a scan of every outcome for 2 to 4 tubes
  at three dilutions checking that `LB <= MPN <= UB` for both interval methods
- Fixed a test that could never run its second assertion, and a test that required bit-for-bit float equality

# Version 1.0.1

- Added scripts to test the package
- Added scripts to build Docker container
- Updates to tests
- Added more example data files for different plate layouts
- Added documentation
- Added requirements files and updated manifest
- Added CHANGELOG.md
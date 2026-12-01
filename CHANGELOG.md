# Unreleased

Bug fixes
- Samples are now labeled with the sample from the wellmap layout. Previously the output "sample" was the number taken from the plate name
- Wells with all-positive results no longer crash the run (`TypeError` from a float `maxiter` in scipy's root finder)
- MPN and confidence limits are now accurate for very small dilutions (uses `expm1`; previously the estimate could silently stick at the 1e-4 search bound)
- The likelihood-ratio confidence interval no longer fails when the upper limit is more than 5 times the estimate
- `--row_name`/`--col_name` and `--zero_padded` no longer crash. Well names are normalized, so `A1`, `A01` and `a1` all work and `--zero_padded` is deprecated and ignored
- `--data` can be a directory of csv files (it previously failed because file names were not joined to the directory)
- Clear errors for unmatched wells, missing columns, non-numeric values, duplicate wells, an unknown `CI_method`, and a missing data path; csv files with spaces after commas (as shown in the README) are read correctly
- `trim_counts` returns the untrimmed data instead of empty arrays when counts are not monotone
- Wells without a measurement are no longer counted as tubes
- Importing micrompn no longer creates `micrompn.log` or adds duplicate log handlers; removed debug printing of dataframes
- Regenerated `micrompn/data/example1-output.csv`, which had identical upper and lower bounds and plate-number sample labels

Other changes
- Removed dead code; the plate layout is loaded once per run; added tests for the command line, importing, processing and numerical edge cases (coverage is above 95%, enforced in CI)
- Security: require setuptools >= 84.1.0 for builds (GHSA-h35f-9h28-mq5c, GHSA-xmj3-9gf7-h52w) and pytest >= 9.0.3 for tests (CVE-2025-71176)
- Dropped Python 3.8 and 3.9 (end of life; the patched setuptools and pytest require Python >= 3.10). Now tested on 3.10-3.14
- Test and build dependencies moved from requirements.txt to the `test` extra in pyproject.toml
- Fixed `split_dataframe` return type with pandas 3
- CI: actions pinned to commit SHAs, least-privilege permissions, weekly scheduled run, wheel build and smoke test, dependency review on PRs
- Docker: image is built from the checked-out source (not a fresh clone of main), uses a pinned python:3.13-slim base, runs as a non-root user, and is smoke-tested before publishing. Added SBOM and provenance attestations
- Added Dependabot configuration for pip, GitHub Actions and Docker

# Version 1.0.1

- Added scripts to test the package
- Added scripts to build Docker container
- Updates to tests
- Added more example data files for different plate layouts
- Added documentation
- Added requirements files and updated manifest
- Added CHANGELOG.md
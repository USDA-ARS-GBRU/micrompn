# Unreleased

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
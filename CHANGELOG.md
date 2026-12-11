# Changelog

All notable changes to beamshaper are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [1.0.0] - 2026-12-07

### Added

- Pip-installable package layout (`pyproject.toml`, git-tag release via `scripts/release.py`).
- `BeamShaping` takes a `gs` engine in `fields` mode and returns the H and V phase masks plus the SLM-arm attenuation.
- Depends on `gs` at `v1.3.0`.

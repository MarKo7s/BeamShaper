# BeamShaper

SLM beam shaping from a GS engine. `BeamShaping` takes a ready `gs` engine, turns distal or proximal mode coefficients into H and V phase masks, and returns the attenuation that restores the H/V power ratio. Built on the ModeLab packaging stack: install a tagged release instead of `sys.path` hacks.

```
fibremodes  (+ CuPy via [gpu], installed with gs)
        ↑
      gs@v1.3.0     install this first
        ↑
   beamshaper@v1.0.0
```

## Package layout

```
BeamShaper/
├── pyBeamShaper.py          BeamShaping class
├── __init__.py              public export and __version__
├── scripts/release.py       git-tag release automation
├── pyproject.toml           package metadata + version
├── requirements.txt         legacy pin mirror
└── CHANGELOG.md
```

## Canonical imports

```python
import beamshaper
from beamshaper import BeamShaping
from beamshaper.pyBeamShaper import BeamShaping
```

## What the engine must be

Pass a `GS` instance built in `fields` mode with two mask slots. `fibremodes` mode ignores the coefficients and is the wrong engine here.

```python
from gs import GS, GS_mask_setup, optical_setup, mode_basis_setup

gs_engine = GS(
    optical, masksetup, mmf,
    engine_mode="fields",
    number_masks=2,
)
```

Each row of the array passed to `GS.run` is one field. Row 0 is H, row 1 is V, shape `(2, n_modes)`. `n_modes` is the basis the engine was built with. `GS` renormalizes each row, so the H/V power ratio is applied afterwards as SLM-arm attenuation.

## Quick start

```python
from gs import GS
from beamshaper import BeamShaping

gs_engine = GS(optical, masksetup, mmf, engine_mode="fields", number_masks=2)
shaper = BeamShaping(gs_engine, slm_efficiency=[eff_H, eff_V], mtm=mtm)
shaper.setPatternCoeffs(coefs_H, coefs_V)
mask_H, mask_V, att_dB, att_pol, launch_eff = shaper.run()
```

`mtm` is the measured transmission matrix. With it set, `setPatternCoeffs` is the desired distal pattern and `run` inverts to the proximal coefficients before calling `gs_engine.run`. Omit `mtm` when the coefficients are already proximal (FREE mode); inversion is skipped.

`run` returns:

| Value | Meaning |
|---|---|
| `mask_H`, `mask_V` | `gs.phase_masks[0]` and `[1]`, radians |
| `att_dB` | Decibels to scatter on one SLM arm |
| `att_pol` | `'H'` or `'V'`, the arm that is attenuated |
| `launch_eff` | Launch efficiency after mask efficiency, SLM-arm efficiency, and that attenuation |

## Inversion

`setMTM(mtm, inversion_method='transpose')` selects the back-propagation. `setInversionMethod` accepts the name or `0`, `1`, `2`.

| Method | What it does |
|---|---|
| `transpose` | `c @ MTM.T` (or `MTM.T.conj()` when conjugate is on) |
| `inverse` | `lstsq` against that same matrix, damped by `damping_dB` |
| `tiknovov` | SVD Tikhonov inverse, same damping |

`mtmConjugate(True)` flips which of `MTM.T` and `MTM.T.conj()` the three methods use. `damping_dB` (default `4`) is the singular-value floor for `inverse` and `tiknovov`.

`slm_efficiency` is `[H, V]` for a 50/50 split into the two SLM arms. `1.0, 1.0` means neither arm is already lossy.

## Installation

### From GitHub (tagged release)

Install `gs` first, at `v1.3.0`. `beamshaper` depends on that git tag. An editable `gs` checkout already at that version satisfies the pin.

```bash
pip install "gs @ git+https://github.com/MarKo7s/GS.git@v1.2.0"
pip install "beamshaper @ git+https://github.com/MarKo7s/BeamShaper.git@v1.0.0"
```

`gs` is what pulls `fibremodes[gpu]` and CuPy. A second pin on `fibremodes` or plain `cupy` fights that install.

Other packages can depend on this package in `pyproject.toml`. They still install `gs` themselves, at 1.2.0 or newer:

```toml
dependencies = [
  "gs @ git+https://github.com/MarKo7s/GS.git@v1.3.0",
  "beamshaper @ git+https://github.com/MarKo7s/BeamShaper.git@v1.0.0",
]
```

When `BeamShaping` needs a newer `GS.run` contract, raise the minimum in `pyproject.toml` and `requirements.txt` and release a new `beamshaper` version.

### Local development (editable install)

```bash
pip install -e C:\path\to\GS
pip install -e .
```

The first command installs the GS checkout. If the second replaces it with the `v1.3.0` git tag, run the GS install again.

### Conda environment

Conda provides Python and pip. NumPy, `gs`, and `beamshaper` are installed with pip.

```bash
conda create -n beamshaper python=3.11 pip -y
conda activate beamshaper
pip install -e C:\path\to\GS
pip install -e .
```

`gs` pulls `cupy-cuda13x` through `fibremodes[gpu]` for CUDA toolkit 13.x. Do not install plain `cupy` beside that wheel.

`requirements.txt` remains for legacy workflows; prefer `pip install -e .`.

## Developer notes

### Versioning

The package version is defined in **one place only**: `pyproject.toml` → `[project].version`.

Do **not** edit `__init__.py` on each release. `beamshaper.__version__` is read from pip metadata after install (`importlib.metadata`).

```bash
pip show beamshaper
python -c "import beamshaper, gs; print(beamshaper.__version__, gs.__version__)"
```

Use [semantic versioning](https://semver.org/): `MAJOR.MINOR.PATCH`.

When the minimum `gs` version changes, update `gs>=…` in `pyproject.toml` and `requirements.txt`, then ship a new `beamshaper` release.

### Releasing a new version

1. Add an entry for the new version at the top of `CHANGELOG.md`.
2. Bump `version` in `pyproject.toml`.
3. Commit all changes (including the changelog).
4. Run the release script from the repo root:

```bash
python scripts/release.py --from-changelog
```

The script reads the version from `pyproject.toml`, pushes `main`, creates annotated git tag `vX.Y.Z`, and pushes the tag. Use `--branch` if releasing from a branch other than `main`. With `--from-changelog`, the tag message is taken from the matching `CHANGELOG.md` section.

After that:

```bash
pip install "beamshaper @ git+https://github.com/MarKo7s/BeamShaper.git@vX.Y.Z"
```

Dry run:

```bash
python scripts/release.py --from-changelog --dry-run
```

Optional GitHub Release (`gh` CLI):

```bash
gh release create vX.Y.Z --title "beamshaper X.Y.Z" --notes-file CHANGELOG.md
```

**Requirements before release:** clean working tree; tag `vX.Y.Z` must not already exist on GitHub.

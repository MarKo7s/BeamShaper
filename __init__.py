"""SLM beam shaping from a GS engine: MTM inversion and H/V attenuation."""

from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("beamshaper")
except PackageNotFoundError:
    __version__ = "1.0.0"

from .pyBeamShaper import BeamShaping

__all__ = [
    "BeamShaping",
    "__version__",
]

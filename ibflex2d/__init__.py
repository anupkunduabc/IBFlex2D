"""IBFlex2D: immersed-boundary solver for flow-induced deformation of thin elastic plates,
attached to a cylinder or as a free flag (2D, incompressible, laminar)."""
from .solver import Config, Simulation, DivergenceError
from .cases import CASES, REFERENCE
from .post import summarize, periodic_stats

__version__ = "1.0.0"
__all__ = ["Config", "Simulation", "DivergenceError", "CASES", "REFERENCE", "summarize", "periodic_stats"]

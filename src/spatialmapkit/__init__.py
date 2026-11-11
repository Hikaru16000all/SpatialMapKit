"""Unique, auditable mapping to observed reference cells."""

__version__ = "0.1.0.dev1"

from .matching import MappingResult, assign_cells, assign_spots

__all__ = ["MappingResult", "assign_cells", "assign_spots", "__version__"]

"""Unique, auditable mapping to observed reference cells."""

__version__ = "0.2.0.dev1"

from .matching import MappingResult, assign_cells, assign_spots
from .api import (cancel_operation, inspect_operation, list_datasets, list_methods,
                  list_platforms, list_tasks, operation_status, run_operation,
                  submit_operation)

__all__ = ["MappingResult", "assign_cells", "assign_spots", "cancel_operation",
           "inspect_operation", "list_datasets", "list_methods", "list_platforms", "list_tasks",
           "operation_status", "run_operation", "submit_operation", "__version__"]

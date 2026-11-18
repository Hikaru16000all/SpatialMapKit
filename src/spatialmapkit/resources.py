"""Conservative preflight estimates, distinct from measured resource peaks."""
from dataclasses import asdict, dataclass
from pathlib import Path
import math
import shutil

import psutil

from .errors import ContractError, ResourceLimit


@dataclass(frozen=True)
class Budget:
    memory_gib: float = 8.0
    disk_gib: float = 1.0
    threads: int = 1
    timeout_seconds: int = 1800
    max_output_gib: float = 10.0

    def __post_init__(self):
        if (not all(isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)
                    for v in (self.memory_gib, self.disk_gib, self.max_output_gib))
                or not all(isinstance(v, int) and not isinstance(v, bool)
                           for v in (self.threads, self.timeout_seconds))
                or self.memory_gib <= 0 or self.disk_gib <= 0 or self.max_output_gib <= 0 or self.threads < 1 or self.timeout_seconds < 1):
            raise ContractError("resource limits must be positive")


def estimate_dense(n_spatial, n_reference, n_features, *, slots=None):
    """Bound expressions, score/support/objective copies and solver workspace."""
    pair = int(slots if slots is not None else n_spatial) * int(n_reference)
    expression = (int(n_spatial) + int(n_reference)) * int(n_features) * 8
    return int(pair * 48 + expression * 4 + 256 * 1024**2)


def preflight(estimated_bytes, budget, output_parent):
    parent = Path(output_parent).resolve()
    if not parent.is_dir():
        raise ContractError("output parent must exist for disk preflight")
    available = int(psutil.virtual_memory().available)
    free = shutil.disk_usage(parent).free
    limit = int(budget.memory_gib * 1024**3)
    if estimated_bytes > limit or estimated_bytes > available * 0.5:
        raise ResourceLimit(
            f"estimated {estimated_bytes / 1024**3:.2f} GiB exceeds memory budget or the half-available-memory reserve; "
            "change method or explicitly revise budget")
    if free < budget.disk_gib * 1024**3:
        raise ResourceLimit("insufficient free disk for declared reserve; choose another output location")
    return {"budget": asdict(budget), "estimated_working_bytes": estimated_bytes,
            "estimate_not_measured": True, "available_memory_bytes": available,
            "free_disk_bytes": free}

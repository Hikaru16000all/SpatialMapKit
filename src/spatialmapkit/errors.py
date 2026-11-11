class ContractError(ValueError):
    """Input/output semantics do not satisfy the declared task."""


class InfeasibleMapping(ContractError):
    """No complete mapping exists on the supplied candidate graph."""


class ResourceLimit(RuntimeError):
    """A declared execution budget was exceeded."""

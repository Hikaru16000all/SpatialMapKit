"""Public Python entry points shared by CLI and MCP registered operations."""
from .operations import OPERATIONS, operation_api
from .registry import dataset_catalog, method_catalog, platform_catalog, task_catalog


def list_methods():
    return method_catalog()


def list_tasks():
    return task_catalog()


def list_datasets():
    return dataset_catalog()


def list_platforms():
    """Return platform/version/layer qualification evidence and limitations."""
    return platform_catalog()


def inspect_operation(config_path, *, operation="mapping"):
    """Validate and inspect a registered operation without executing it."""
    loader, inspector, _ = operation_api(operation)
    return inspector(loader(config_path))


def run_operation(config_path, *, operation="mapping"):
    """Run a registered operation through the shared resource-bounded worker."""
    loader, inspector, worker_module = operation_api(operation)
    config = loader(config_path)
    from .runner import run_bounded
    return run_bounded(config_path, config, worker_module=worker_module,
                       inspection=inspector(config))


def submit_operation(config_path, job_directory, *, operation="mapping"):
    """Submit a registered operation as a detached, supervised job."""
    from .jobs import submit_job
    return submit_job(config_path, job_directory, operation=operation)


def operation_status(job_directory):
    from .jobs import job_status
    return job_status(job_directory)


def cancel_operation(job_directory):
    from .jobs import cancel_job
    return cancel_job(job_directory)


__all__ = ["OPERATIONS", "cancel_operation", "inspect_operation", "list_datasets",
           "list_methods", "list_platforms", "list_tasks", "operation_status", "run_operation",
           "submit_operation"]

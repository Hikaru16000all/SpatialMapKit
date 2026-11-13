"""Audit a native Xenium focus image against its saved SpatialData layer."""
import json
from pathlib import Path
import numpy as np

from .errors import ContractError
from .resources import Budget, preflight
from .workflow import code_identity, write_json


def load_image_audit_config(path):
    path = Path(path).resolve()
    config = json.loads(path.read_text(encoding="utf-8"))
    required = {"schema_version", "source_image", "source_metadata", "spatialdata", "output", "budget"}
    if not isinstance(config, dict) or set(config) != required or config["schema_version"] != 1:
        raise ContractError("image audit requires schema 1 and explicit source, metadata, SpatialData and budget")
    for key in ("source_image", "source_metadata", "spatialdata", "output"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise ContractError(f"{key} must be a nonempty path")
        config[key] = str((path.parent / config[key]).resolve())
    Budget(**config["budget"])
    return config


def inspect_image_audit(config):
    import tifffile
    source, metadata, store, output = map(Path, (config["source_image"], config["source_metadata"], config["spatialdata"], config["output"]))
    if not source.is_file() or not metadata.is_file() or not store.is_dir() or output.exists() or not output.parent.is_dir():
        raise ContractError("source, metadata and SpatialData must exist and output must be new")
    with tifffile.TiffFile(source) as tif:
        series = tif.series[0]
        if len(tif.series) != 1 or series.axes != "YX" or len(series.shape) != 2:
            raise ContractError("expected one 2D native focus-image series")
        shape, dtype, levels = series.shape, series.dtype, len(series.levels)
    estimate = int(np.prod(shape)) * dtype.itemsize * 2 + 512 * 1024**2
    return dict(preflight(estimate, Budget(**config["budget"]), output.parent), operation="xenium_image_audit",
                source_shape_yx=list(shape), source_dtype=str(dtype), source_pyramid_levels=levels,
                audit_scope="all full-resolution pixels; lower pyramid values not compared")


def compare_blocks(source, target, *, block_rows=4096):
    if tuple(source.shape) != tuple(target.shape) or source.dtype != target.dtype:
        raise ContractError("source and saved full-resolution image axes or dtype differ")
    for start in range(0, source.shape[0], block_rows):
        end = min(start + block_rows, source.shape[0])
        block = target[start:end, :]
        if hasattr(block, "compute"):
            block = block.compute()
        if not np.array_equal(source[start:end, :], np.asarray(block)):
            raise ContractError(f"image values differ in source rows {start}:{end}")


def execute_image_audit(config):
    import spatialdata as sd
    import tifffile
    from spatialdata.transformations import get_transformation

    inspection = inspect_image_audit(config)
    metadata = json.loads(Path(config["source_metadata"]).read_text(encoding="utf-8"))
    pixel_size = metadata.get("pixel_size")
    if not isinstance(pixel_size, (int, float)) or not np.isfinite(pixel_size) or pixel_size <= 0:
        raise ContractError("source metadata must declare positive pixel_size")
    data = sd.read_zarr(config["spatialdata"])
    if "morphology_focus" not in data.images:
        raise ContractError("saved SpatialData lacks morphology_focus")
    image = data.images["morphology_focus"]
    levels = list(image.children)
    full = image["scale0"].ds["image"]
    if full.dims != ("c", "y", "x") or full.shape[0] != 1:
        raise ContractError("expected one-channel c/y/x focus image")
    with tifffile.TiffFile(config["source_image"]) as tif:
        source = tif.series[0].asarray(maxworkers=1)
    compare_blocks(source, full.data[0])
    identity = get_transformation(image, get_all=True)["global"].to_affine_matrix(input_axes=("x", "y"), output_axes=("x", "y"))
    if not np.allclose(identity, np.eye(3)):
        raise ContractError("saved image global transformation is not pixel identity")
    geometry = {}
    expected = np.diag([1 / pixel_size, 1 / pixel_size, 1])
    for name in ("cell_boundaries", "nucleus_boundaries"):
        if name not in data.shapes:
            raise ContractError(f"saved SpatialData lacks {name}")
        affine = get_transformation(data.shapes[name], get_all=True)["global"].to_affine_matrix(input_axes=("x", "y"), output_axes=("x", "y"))
        if not np.allclose(affine, expected):
            raise ContractError(f"{name} transform does not match declared pixel scale")
        geometry[name] = affine.tolist()
    output = Path(config["output"])
    output.mkdir()
    result = {"operation": "xenium_image_audit", "code_version": code_identity(),
              "all_full_resolution_pixels_exact": True, "source_pyramid_levels": inspection["source_pyramid_levels"],
              "saved_pyramid_levels": len(levels), "lower_pyramid_values_compared": False,
              "declared_pixel_size_um": pixel_size, "image_global_transform": identity.tolist(),
              "boundary_global_transforms": geometry, "independent_registration_verified": False,
              "claim": "full-resolution source values and declared transform checked; not biological boundary quality"}
    write_json(output / "preflight.json", inspection)
    write_json(output / "run_config.json", dict(config, code_version=result["code_version"]))
    write_json(output / "result.json", result)
    return result

#!/usr/bin/env bash
set -euo pipefail
PROJECT=/data/linzishu/spatialmapkit
export XDG_CACHE_HOME="$PROJECT/cache"
export PIP_CACHE_DIR="$PROJECT/cache/pip"
export TMPDIR="$PROJECT/tmp"
export TEMP="$TMPDIR" TMP="$TMPDIR"
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export MPLCONFIGDIR="$PROJECT/cache/matplotlib"
export NUMBA_CACHE_DIR="$PROJECT/cache/numba"
export HF_HOME="$PROJECT/cache/huggingface" TORCH_HOME="$PROJECT/cache/torch"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mkdir -p "$PIP_CACHE_DIR" "$TMPDIR" "$MPLCONFIGDIR" "$NUMBA_CACHE_DIR" "$HF_HOME" "$TORCH_HOME"
cd "$PROJECT/source"
if [ ! -e "$PROJECT/runtime/platform-py312-v3" ]; then
  python3 -m venv --system-site-packages "$PROJECT/runtime/platform-py312-v3"
fi
PYTHON="$PROJECT/runtime/platform-py312-v3/bin/python"
"$PYTHON" -m pip install --disable-pip-version-check --only-binary=pyarrow,cramjam,imagecodecs,opencv-python-headless,shapely,pyogrio,pyproj,numcodecs \
  -c "$PROJECT/source/environments/platform-linux-py312.constraints.txt" \
  'numpy==2.0.2' 'scipy==1.14.1' 'anndata==0.12.16' 'psutil==7.0.0' \
  'spatialdata==0.8.0' 'spatialdata-io==0.7.1' \
  'opencv-python-headless==4.13.0.92' 'fastparquet==2024.11.0' 'pyarrow==19.0.1' 'cramjam==2.9.0' \
  'geopandas==1.1.2' 'pyproj==3.6.1' 'pyogrio==0.11.1' 'shapely==2.1.2' \
  'dask==2026.6.0' 'distributed==2026.6.0' 'readfcs==2.0.1' \
  'scanpy==1.12.1' 'pandas==2.3.3' 'ome-zarr==0.18.0' 'xarray==2024.11.0' 'zarr==3.2.1'
# Bin2cell's metadata names GUI opencv-python. Its cv2 API is supplied by the
# single pinned headless provider above; do not co-install competing cv2 wheels.
"$PYTHON" -m pip install --disable-pip-version-check --no-deps 'bin2cell==0.3.5'
"$PYTHON" -m pip install --disable-pip-version-check --no-deps --no-build-isolation -e "$PROJECT/source"
"$PYTHON" -c 'import bin2cell, spatialdata_io, spatialdata; print("platform_imports_passed",bin2cell.__version__,spatialdata.__version__)'
"$PYTHON" -m pip list --format=json > "$PROJECT/runtime/platform-py312-v3/installed-packages.json"

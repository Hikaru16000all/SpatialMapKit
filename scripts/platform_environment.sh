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
if [ ! -e "$PROJECT/runtime/platform-py312" ]; then
  python3 -m venv --system-site-packages "$PROJECT/runtime/platform-py312"
fi
PYTHON="$PROJECT/runtime/platform-py312/bin/python"
"$PYTHON" -m pip install --disable-pip-version-check --only-binary=pyarrow \
  'numpy==2.0.2' 'scipy==1.14.1' 'anndata==0.11.1' 'psutil==7.0.0' \
  'spatialdata==0.8.0' 'spatialdata-io==0.7.1' 'bin2cell==0.3.5' \
  'opencv-python-headless==4.13.0.92' 'fastparquet==2024.11.0' 'pyarrow==19.0.1'
"$PYTHON" -m pip install --disable-pip-version-check --no-deps --no-build-isolation -e "$PROJECT/source"
"$PYTHON" -c 'import bin2cell, spatialdata_io, spatialdata; print("platform_imports_passed",bin2cell.__version__,spatialdata.__version__)'
"$PYTHON" -m pip list --format=json > "$PROJECT/runtime/platform-py312/installed-packages.json"

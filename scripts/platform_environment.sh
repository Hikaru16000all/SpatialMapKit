#!/usr/bin/env bash
set -euo pipefail
PROJECT=/data/linzishu/spatialmapkit
RUNTIME_NAME="${SPATIALMAPKIT_PLATFORM_RUNTIME_NAME:-platform-py312-v4}"
case "$RUNTIME_NAME" in
  *[!A-Za-z0-9_-]*|'')
    echo "invalid platform runtime name: $RUNTIME_NAME" >&2
    exit 2
    ;;
esac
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
if [ ! -e "$PROJECT/runtime/$RUNTIME_NAME" ]; then
  python3 -m venv "$PROJECT/runtime/$RUNTIME_NAME"
fi
PYTHON="$PROJECT/runtime/$RUNTIME_NAME/bin/python"
"$PYTHON" -m pip install --disable-pip-version-check --require-hashes \
  --only-binary=pyarrow,cramjam,imagecodecs,opencv-python-headless,shapely,pyogrio,pyproj,numcodecs \
  -r "$PROJECT/source/environments/platform-linux-py312.lock"
# Bin2cell's metadata names GUI opencv-python. Its cv2 API is supplied by the
# single pinned headless provider above; do not co-install competing cv2 wheels.
"$PYTHON" -m pip install --disable-pip-version-check --no-deps 'bin2cell==0.3.5'
"$PYTHON" -m pip install --disable-pip-version-check --no-deps --no-build-isolation -e "$PROJECT/source"
"$PYTHON" -c 'import bin2cell, spatialdata_io, spatialdata; print("platform_imports_passed",bin2cell.__version__,spatialdata.__version__)'
"$PYTHON" -m pip list --format=json > "$PROJECT/runtime/$RUNTIME_NAME/installed-packages.json"

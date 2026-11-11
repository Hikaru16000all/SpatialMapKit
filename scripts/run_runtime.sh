#!/usr/bin/env bash
# Invoke a project runtime with every writable cache rooted inside the project.
set -euo pipefail
PROJECT=/data/linzishu/spatialmapkit
RUNTIME_NAME=${1:?runtime directory name required}
shift
case "$RUNTIME_NAME" in
  *[!A-Za-z0-9._-]*|.|..) echo 'Invalid runtime name' >&2; exit 2 ;;
esac
export XDG_CACHE_HOME="$PROJECT/cache" XDG_CONFIG_HOME="$PROJECT/cache/config"
export PIP_CACHE_DIR="$PROJECT/cache/pip" UV_CACHE_DIR="$PROJECT/cache/uv"
export TMPDIR="$PROJECT/tmp" TEMP="$PROJECT/tmp" TMP="$PROJECT/tmp"
export KERAS_HOME="$PROJECT/cache/keras" MPLCONFIGDIR="$PROJECT/cache/matplotlib"
export NUMBA_CACHE_DIR="$PROJECT/cache/numba" TFHUB_CACHE_DIR="$PROJECT/cache/tfhub"
export HF_HOME="$PROJECT/cache/huggingface" TORCH_HOME="$PROJECT/cache/torch"
export TORCH_EXTENSIONS_DIR="$PROJECT/cache/torch_extensions" CUDA_CACHE_PATH="$PROJECT/cache/cuda"
export PROJ_USER_WRITABLE_DIRECTORY="$PROJECT/cache/proj"
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 CUDA_VISIBLE_DEVICES=
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TF_NUM_INTRAOP_THREADS=1 TF_NUM_INTEROP_THREADS=1
mkdir -p "$TMPDIR" "$XDG_CONFIG_HOME" "$KERAS_HOME" "$MPLCONFIGDIR" "$NUMBA_CACHE_DIR" "$TFHUB_CACHE_DIR" \
  "$HF_HOME" "$TORCH_HOME" "$TORCH_EXTENSIONS_DIR" "$CUDA_CACHE_PATH" "$PROJ_USER_WRITABLE_DIRECTORY"
cd "$PROJECT/source"
exec "$PROJECT/runtime/$RUNTIME_NAME/bin/python" "$@"

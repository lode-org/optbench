#!/usr/bin/env bash
# CUDA runtime and one-device selection shared by native campaigns.
if [ -n "${GPR_GPU_PREFIX:-}" ]; then
    export LD_LIBRARY_PATH="${LD_LIBRARY_PATH:-}:$GPR_GPU_PREFIX/lib64:$GPR_GPU_PREFIX/lib"
fi
export CUDA_DEVICE_ORDER=PCI_BUS_ID
# Exclusive jobs can own every GPU on a node. The molecular cell uses the
# first allocated device, and its MPI step requests one GPU for all ranks.
if [ -n "${CUDA_VISIBLE_DEVICES:-}" ]; then
    export GPR_ALLOCATED_CUDA_DEVICES="$CUDA_VISIBLE_DEVICES"
    export CUDA_VISIBLE_DEVICES="${CUDA_VISIBLE_DEVICES%%,*}"
fi

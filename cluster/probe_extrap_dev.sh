#!/bin/bash
# Dissection probe of the CUDA Float64 ExtrapolationBC drift (tools/probe_extrap_dev.jl).
#   slurm run cluster/probe_extrap_dev.sh gpus=1 gputype=a30 cpus=4 mem=16 time=30 -- [env]
set -o pipefail
source "$(dirname "$0")/common.sh"
echo "probe: host=$(hostname) job=$SLURM_JOB_ID"; nvidia-smi --query-gpu=name --format=csv,noheader
julia --project="${1:-env_bnd_cuda}" tools/probe_extrap_dev.jl

#!/bin/bash
# probe_extrap.sh on the fix branches (env_rt_cuda). Finding 2b probe (tools/probe_extrap1d.jl): the 1-D ExtrapolationBC outflow on CPU and CUDA in one job.
#   slurm submit cluster/probe_extrap.sh gpus=1 gputype=a4000 cpus=4 mem=16 time=30 -- [tmax]
set -o pipefail
source "$(dirname "$0")/common.sh"
echo "probe: host=$(hostname) job=$SLURM_JOB_ID"; nvidia-smi --query-gpu=name --format=csv,noheader
julia --project=env_rt_cuda tools/probe_extrap1d.jl cpu,cuda "${1:-0.06}"

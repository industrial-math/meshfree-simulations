#!/bin/bash
# run_bnd.sh on the fix branches in vendor_rt/ (env_rt, env_rt_cuda). Boundary tests (experiments/Boundary, reports/2026-11-12-boundary-tests.md) on the cluster, one config and resolution per job:
#   slurm submit cluster/run_bnd.sh gpus=1 cpus=8 mem=32 time=120 -- CONFIG NS [cpu|cuda] [Float64[,Float32]] [all|vk|epd1|m3]
#   NS  the resolution: "400,240" for the Grid_Ns tuple of 2-D/3-D configs, "800" for the 1-D ones (Grid_Ns__1)
# Runs tools/run_sim.jl with env_bnd (cpu) or env_bnd_cuda (cuda: KABackend(CUDABackend())), once per precision.
# Results: results/*.jld2 of the run snapshot (slurm fetch).
set -o pipefail
source "$(dirname "$0")/common.sh"
config=$1 ns=$2 backend=${3:-cpu} precs=${4:-Float64} which=${5:-all}
env=$([ "$backend" = cuda ] && echo env_rt_cuda || echo env_rt)   # the fix branches (vendor_rt/)
case $which in
    all) ;; vk) export SIM_METHODS="RK2MUSCL2(VK,AR,MLS2)" ;; epd1) export SIM_METHODS="RK3MUSCL3(EPD1,AR,MLS2)" ;;
    m3) export SIM_METHODS="RK2MUSCL2(VK);RK3MUSCL3(EPD1)" ;;        # labels of experiments/Mach3Step (B15)
    *) echo "unknown method selection $which"; exit 2 ;;
esac
[[ $ns == *,* ]] && export SIM_VARY="Grid_Ns=[($ns)]" || export SIM_VARY="Grid_Ns__1=[$ns]"
export SIM_BACKEND=$backend SIM_SAVE=/work/results SIM_PROGRESS=600
echo "bnd: $config N=$ns $backend $precs methods=$which host=$(hostname) threads=$JULIA_NUM_THREADS job=$SLURM_JOB_ID"
[ "$backend" = cuda ] && nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
status=0
for T in ${precs//,/ }; do
    echo "---- $T"
    SIM_T=$T julia --project=$env tools/run_sim.jl "$config" || status=$?
done
echo "RESULT config=$config N=$ns backend=$backend precs=$precs status=$status"
exit $status

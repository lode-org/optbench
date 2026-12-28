#!/usr/bin/env bash
#SBATCH --job-name=public-gp-preflight
#SBATCH --partition=short
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:30:00
set -euo pipefail
repro=${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}
root=${PUBLIC_GP_ROOT:?Set PUBLIC_GP_ROOT}
source "$repro/scripts/native_environment.sh"
scripts="$repro/umaRuns/workflow/scripts"
bash "$scripts/install_public_gp_venv.sh"
py="${PUBLIC_GP_VENV:-$root/venv-native}/bin/python"
packages=$("$py" -c 'import sysconfig; print(sysconfig.get_paths()["purelib"])')
out="$root/preflight-native"
mkdir -p "$out"
status=0
probe() {
    local name=$1
    shift
    if "$@" > "$out/$name.log" 2>&1; then
        printf 'preflight ok %s\n' "$name"
    else
        printf 'preflight failed %s\n' "$name" >&2
        tail -40 "$out/$name.log" >&2
        status=1
    fi
}
probe torch "$py" -c 'import torch; print(torch.__version__, torch.__file__)'
probe catlearn "$py" "$scripts/run_mlneb_cell.py" --label preflight \
    --out "$out/catlearn.json" --preflight --catlearn-root "$packages"
probe aenet "$py" "$scripts/run_aenet_gpr_cell.py" --label preflight \
    --out "$out/aenet.json" --preflight
probe gpatom-neb "$py" "$scripts/run_gpatom_aidneb_cell.py" --label preflight \
    --out "$out/gpatom-neb.json" --preflight
probe gpr-calculator "$py" "$scripts/run_gpr_calculator_cell.py" --label preflight \
    --out "$out/gpr-calculator.json" --preflight --gpr-root "$packages"
exit "$status"

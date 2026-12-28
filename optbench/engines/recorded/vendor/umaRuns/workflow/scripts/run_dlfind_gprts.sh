#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Denzel/Kästner GPR in the 2021-07-05 DL-FIND snapshot.
#
# DLFIND_POTENTIAL=am1  (default) keeps the Baker 1996 TS-guess + mopacc path.
# DLFIND_POTENTIAL=uma  runs the same find.x on FAIRChem UMA (uma-s-1p1, omol).
# DLFIND_IOPT=101 is GPRTS (single-ended). DLFIND_IOPT=102 is GPR-MEP (path).
set -euo pipefail
export PATH="${HOME}/.local/bin:${PATH}"

REPRO="${GPR_OPTIM_REPRO:-${HOME}/Git/Github/TheochemUI/gpr_optim_repro}"
POTENTIAL="${DLFIND_POTENTIAL:-am1}"
IOPT="${DLFIND_IOPT:-101}"
LABEL="${1:-01_hcn}"
SCRATCH="${DLFIND_SCRATCH:-${HOME}/var/scratch/2026-10/gpridge-public-gp/dl-find-gpr}"
SRC="${SCRATCH}/dl-find_with_gprinternal_210705"
OUT="${DLFIND_OUT:-${REPRO}/umaRuns/provenance/dlfind_gprts}"
URL="https://www.chemshell.org/wp-content/uploads/2022/03/dl-find_with_gprinternal_210705.gar_-1.gz"
SHA="7b7cc7161fa4cc3b3db039e828ca8d98994517c59ab901129fdbd3afeb2086d1"
PY="${PUBLIC_GP_PYTHON:-python3}"
CHARGE="${DLFIND_CHARGE:-0}"
SPIN="${DLFIND_SPIN:-1}"
MODEL="${DLFIND_UMA_MODEL:-uma-s-1p1}"
TASK="${DLFIND_UMA_TASK:-omol}"
FMAX_TOL="${DLFIND_TOL:-3.0e-4}"
NIMAGE="${DLFIND_NIMAGE:-8}"

mkdir -p "${SCRATCH}/lib" "${OUT}"
# Compute nodes do not ship LAPACK. These are the login-node sonames.
if [[ ! -e "${SCRATCH}/lib/liblapack.so.3" ]]; then
  cp -a /usr/lib64/liblapack.so.3 /usr/lib64/liblapack.so.3.8 /usr/lib64/liblapack.so.3.8.0 \
    /usr/lib64/libblas.so.3 /usr/lib64/libblas.so.3.8 /usr/lib64/libblas.so.3.8.0 \
    "${SCRATCH}/lib/" 2>/dev/null || true
fi
ln -sfn liblapack.so.3 "${SCRATCH}/lib/liblapack.so"
ln -sfn libblas.so.3 "${SCRATCH}/lib/libblas.so"
export LD_LIBRARY_PATH="${SCRATCH}/lib:${LD_LIBRARY_PATH:-}"

exec 9>"${SCRATCH}/build.lock"
flock 9
tgz="${SCRATCH}/dl-find-gpr.tgz"
got=""
if [[ -f "${tgz}" ]]; then
  got="$(sha256sum "${tgz}" | awk '{print $1}')"
fi
if [[ "${got}" != "${SHA}" ]]; then
  curl -fsSL -o "${tgz}.partial" "${URL}"
  mv -f "${tgz}.partial" "${tgz}"
  got="$(sha256sum "${tgz}" | awk '{print $1}')"
fi
if [[ "${got}" != "${SHA}" ]]; then
  echo "sha256 mismatch: ${got}" >&2
  flock -u 9
  exit 2
fi
if [[ ! -f "${SRC}/Makefile.standalone" ]]; then
  rm -rf "${SRC}"
  tar -C "${SCRATCH}" -xzf "${tgz}"
fi
PATCHDIR="${REPRO}/software/dl-find-gpr/patches"
if [[ -d "${PATCHDIR}" ]]; then
  for p in "${PATCHDIR}"/*.patch; do
    [[ -f "${p}" ]] || continue
    set +e
    patch -d "${SRC}" -p1 -N -r - < "${p}" > "${SCRATCH}/patch.log" 2>&1
    prc=$?
    set -e
    if [[ "${prc}" -ne 0 ]] && ! grep -q "previously applied" "${SCRATCH}/patch.log"; then
      cat "${SCRATCH}/patch.log" >&2
      flock -u 9
      exit "${prc}"
    fi
  done
fi
if [[ "${DLFIND_REBUILD:-}" == "1" ]]; then
  rm -rf "${SRC}/gfortran" "${SRC}/find.x"
fi
if [[ ! -x "${SRC}/find.x" ]]; then
  # gpr.f90 uses oop_hdlc. The snapshot makefile compiles gpr.o first.
  dlf_make() {
    # The snapshot's gfortran flags trap underflow. GPR kernels hit that
    # and abort before a step. Invalid operations still trap.
    make -C "${SRC}" -f Makefile.standalone arch=gfortran \
      F90="${FC:-gfortran}" \
      F90FLAGS="-O2 -std=gnu -J ${SRC}/gfortran/objects -fbacktrace -ffpe-trap=invalid" \
      LDFLAGS="-L${SCRATCH}/lib -Wl,-rpath,${SCRATCH}/lib -llapack -lblas -fopenmp" \
      "$@"
  }
  for mod in dlf_stat_module dlf_global_module dlf_allocate dlf_checkpoint \
    dlf_hdlc_matrixlib dlf_hdlc_primitive dlf_hdlc_constraint dlf_gpr_hdlc; do
    dlf_make "gfortran/objects/${mod}.o"
  done
  dlf_make find
fi
flock -u 9
if [[ "${DLFIND_BUILD_ONLY:-}" == "1" ]]; then
  echo "built ${SRC}/find.x"
  exit 0
fi

work="${SRC}/work/${POTENTIAL}_iopt${IOPT}/${LABEL}"
rm -rf "${work}"
mkdir -p "${work}/bin"
if [[ "${POTENTIAL}" == "uma" ]]; then
  REACTANT="${DLFIND_REACTANT:?DLFIND_REACTANT is required for uma}"
  PRODUCT="${DLFIND_PRODUCT:?DLFIND_PRODUCT is required for uma}"
  if [[ "${IOPT}" == "102" ]]; then
    "${PY}" "${REPRO}/umaRuns/workflow/scripts/dlfind_prepare.py" \
      --mode pair --reactant "${REACTANT}" --product "${PRODUCT}" \
      --out-dir "${work}" --charge "${CHARGE}" --spin "${SPIN}"
    cp -f "${work}/reactant.xyz" "${work}/coords.xyz"
    cp -f "${work}/product.xyz" "${work}/coords2.xyz"
  else
    "${PY}" "${REPRO}/umaRuns/workflow/scripts/dlfind_prepare.py" \
      --mode midpoint --reactant "${REACTANT}" --product "${PRODUCT}" \
      --out "${work}/coords.xyz" --n-images "${NIMAGE}" \
      --charge "${CHARGE}" --spin "${SPIN}"
    cp -f "${work}/coords.xyz" "${work}/coords2.xyz"
  fi
  sock="/tmp/dlfuma-${LABEL}-$$.sock"
  ready="${work}/uma.ready"
  counter="${work}/uma.calls"
  summary="${work}/uma_summary.json"
  export DLFIND_UMA_SOCK="${sock}"
  export DLFIND_CHARGE="${CHARGE}"
  export DLFIND_SPIN="${SPIN}"
  cat > "${work}/bin/dlfind_grad" <<EOF
#!/bin/bash
exec "${PY}" "${REPRO}/umaRuns/workflow/scripts/dlfind_uma_grad.py" "\$@"
EOF
  chmod +x "${work}/bin/dlfind_grad"
  "${PY}" "${REPRO}/umaRuns/workflow/scripts/dlfind_uma_grad.py" \
    --serve --socket "${sock}" --ready "${ready}" --counter "${counter}" \
    --summary "${summary}" --model "${MODEL}" --task-name "${TASK}" \
    --charge "${CHARGE}" --spin "${SPIN}" \
    > "${work}/uma_server.log" 2>&1 &
  server_pid=$!
  for _ in $(seq 1 600); do
    [[ -f "${ready}" ]] && break
    if ! kill -0 "${server_pid}" 2>/dev/null; then
      echo "UMA server exited" >&2
      cat "${work}/uma_server.log" >&2 || true
      exit 3
    fi
    sleep 1
  done
  if [[ ! -f "${ready}" ]]; then
    echo "UMA server did not become ready" >&2
    kill "${server_pid}" 2>/dev/null || true
    exit 3
  fi
  cleanup() {
    if [[ -S "${sock}" ]]; then
      python3 - <<PY || true
import socket
s=socket.socket(socket.AF_UNIX, socket.SOCK_STREAM)
s.settimeout(5)
s.connect("${sock}")
s.sendall(b"STOP\\n")
s.recv(64)
PY
    fi
    kill "${server_pid}" 2>/dev/null || true
    wait "${server_pid}" 2>/dev/null || true
  }
  trap cleanup EXIT
elif [[ "${POTENTIAL}" == "am1" ]]; then
  MOPACC="${MOPACC_ROOT:-${HOME}/Git/Github/OmniPotentRPC/mopacc}"
  CON="${DLFIND_CON:-${REPRO}/umaRuns/provenance/baker1996_ts/${LABEL}.con}"
  if [[ ! -f "${CON}" ]]; then
    echo "missing Baker 1996 TS guess: ${CON}" >&2
    exit 4
  fi
  if [[ ! -f "${MOPACC}/build-mopac/libmopacc.so" ]]; then
    echo "missing libmopacc.so under ${MOPACC}" >&2
    exit 4
  fi
  export MOPACC_LIBRARY="${MOPACC}/build-mopac/libmopacc.so"
  export LD_LIBRARY_PATH="${MOPACC}/build-mopac:${LD_LIBRARY_PATH:-}"
  export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-${HOME}/.local/share/mamba}"
  set +u
  eval "$(micromamba shell hook -s bash)"
  micromamba activate "${MOPACC_SCRATCH:-${HOME}/var/scratch/2026-09/mopacc-env}"
  set -u
  uv run --script "${REPRO}/umaRuns/workflow/scripts/con_to_xyz.py" "${CON}" "${work}/coords.xyz"
  cp -f "${work}/coords.xyz" "${work}/coords2.xyz"
  cat > "${work}/bin/dlfind_grad" <<EOF
#!/bin/bash
exec uv run --script "${REPRO}/umaRuns/workflow/scripts/dlfind_mopacc_grad.py" "\$@"
EOF
  chmod +x "${work}/bin/dlfind_grad"
else
  echo "unknown DLFIND_POTENTIAL=${POTENTIAL}" >&2
  exit 2
fi

if ! masses="$("${PY}" "${REPRO}/umaRuns/workflow/scripts/dlfind_prepare.py" \
  --mode masses --reactant "${work}/coords.xyz")"; then
  nat="$(awk 'NR==1 {print $1; exit}' "${work}/coords.xyz")"
  masses="$(${PY} -c "print(' '.join(['1.00782503']*int('${nat}')))")"
fi
cat > "${work}/dlf.in" <<EOF
coords.xyz
coords2.xyz
${IOPT}
0
${NIMAGE}
0.9
0.0
${masses}
0.0
${FMAX_TOL}
EOF

export PATH="${work}/bin:${PATH}"
cp -f "${SRC}/find.x" "${work}/find.x"
cd "${work}"
set +e
./find.x > "${OUT}/${POTENTIAL}_iopt${IOPT}_${LABEL}.log" 2>&1
rc=$?
set -e
log="${OUT}/${POTENTIAL}_iopt${IOPT}_${LABEL}.log"
json="${OUT}/${POTENTIAL}_iopt${IOPT}_${LABEL}.json"
uv run --script "${REPRO}/umaRuns/workflow/scripts/parse_dlfind_gprts.py" \
  "${log}" "${json}" "${LABEL}" || true
calls_before_val=""
if [[ -f "${work}/uma.calls" ]]; then
  calls_before_val="$(tr -d '[:space:]' < "${work}/uma.calls")"
fi
if [[ "${POTENTIAL}" == "uma" && -f "${work}/path.xyz" ]]; then
  "${PY}" - <<PY
from pathlib import Path
text = Path("${work}/path.xyz").read_text().splitlines()
# Multi-frame xyz. The last frame is the geometry DL-FIND finished on.
starts = [i for i, line in enumerate(text) if line.strip().isdigit()]
if starts:
    start = starts[-1]
    n = int(text[start].strip())
    frame = text[start:start + 2 + n]
    Path("${work}/final_frame.xyz").write_text("\n".join(frame) + "\n")
PY
  if [[ -f "${work}/final_frame.xyz" ]]; then
    "${work}/bin/dlfind_grad" "${work}/final_frame.xyz" --grad || true
  fi
fi
${PY} - <<PY
import json
from pathlib import Path
path = Path("${json}")
rec = json.loads(path.read_text()) if path.is_file() else {"label": "${LABEL}", "calls": None, "ok": False}
rec["potential"] = "${POTENTIAL}"
rec["iopt"] = int("${IOPT}")
rec["icoord"] = 0
rec["coordinate_system"] = "Cartesian"
rec["model"] = "${MODEL}" if "${POTENTIAL}" == "uma" else "AM1"
rec["task_name"] = "${TASK}" if "${POTENTIAL}" == "uma" else None
rec["charge"] = int("${CHARGE}")
rec["spin"] = int("${SPIN}")
rec["tolerance_requested_ha_per_bohr"] = float("${FMAX_TOL}")
rec["nimage"] = int("${NIMAGE}")
rec["find_x_status"] = int("${rc}")
rec["work_dir"] = "${work}"
rec["log"] = "${log}"
rec["snapshot"] = "${URL}"
rec["snapshot_sha256"] = "${SHA}"
rec["oci_neb"] = False
if "${POTENTIAL}" == "uma" and int("${IOPT}") == 101:
    rec["start"] = "idpp-midpoint"
    rec["band"] = "single-ended-gprts"
    rec["neb_family"] = "gprts"
elif "${POTENTIAL}" == "uma":
    rec["start"] = "lst-endpoints"
    rec["band"] = "gpr-mep"
    rec["neb_family"] = "gpr-mep"
counter = Path("${work}/uma.calls")
if counter.is_file():
    rec["calls_server"] = int(counter.read_text().strip() or "0")
before = "${calls_before_val}"
if before.isdigit() and "calls_server" in rec:
    rec["calls_validation"] = rec["calls_server"] - int(before)
grad_path = Path("${work}/gradient")
frame = Path("${work}/final_frame.xyz")
if grad_path.is_file() and frame.is_file():
    from ase.units import Bohr, Hartree
    import numpy as np
    rows = []
    for line in grad_path.read_text().splitlines():
        parts = line.split()
        if len(parts) == 3:
            try:
                rows.append([float(x) for x in parts])
            except ValueError:
                pass
    if rows:
        grad = np.asarray(rows, dtype=float)
        forces = -grad * (Hartree / Bohr)
        fmax = float(np.sqrt((forces ** 2).sum(axis=1)).max())
        rec["validation"] = {
            "fmax": fmax,
            "meets_fmax": bool(fmax <= 0.0514221),
            "fmax_target": 0.0514221,
            "geometry": "last path.xyz frame",
        }
        rec["native_ok"] = bool(rec.get("ok"))
        rec["converged"] = rec["validation"]["meets_fmax"]
        rec["ok"] = rec["converged"]
if rec.get("potential") == "uma" and "validation" not in rec:
    rec["native_ok"] = bool(rec.get("ok"))
    rec["ok"] = False
    rec["converged"] = None
try:
    import sys
    sys.path.insert(0, "${REPRO}/umaRuns/workflow/scripts")
    from public_gp_runtime import apply_run_accounting
    apply_run_accounting(rec)
except Exception as exc:
    rec["limits_error"] = f"{type(exc).__name__}: {exc}"
path.write_text(json.dumps(rec, indent=2) + "\n")
print(path.read_text())
PY
if [[ "${rc}" -ne 0 ]]; then
  exit "${rc}"
fi

#!/bin/bash
#SBATCH --job-name=omy_opt
#SBATCH --mail-user=YOUR.EMAIL@example.com
#SBATCH --mail-type=end
#SBATCH --partition=main
#SBATCH --output=02_opt_%j.out
#SBATCH --error=02_opt_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --time=48:00:00
#SBATCH --mem=20G
#SBATCH --qos=standard
#
# 02_optimize.sh -- Gaussian geometry optimisation.
#
#   sbatch ./02_optimize.sh
#
# Self-contained: settings below, nothing sourced, no config file. Needs only
# OMY_opt.gjf from the previous step.
#
# WHAT THIS STEP IS FOR
#   The structure out of ChimeraX is built from idealised bond lengths and
#   angles, not from quantum mechanics. Before the electrostatic potential can
#   mean anything, the geometry has to sit at a real minimum of the chosen
#   level of theory. This finds that minimum and stores it in OMY_opt.chk,
#   which the next step reads directly.
#
# WHY B3LYP HERE AND HF LATER
#   B3LYP/6-31G* gives better geometries than HF at the same basis set -- HF
#   shortens bonds systematically and handles conjugation poorly, which
#   matters for an aromatic side chain. But the CHARGES in the later step must
#   come from HF/6-31G*, because that is the level the ff19SB charge model was
#   built at. Different jobs, different methods, on purpose.
#
# MEMORY
#   SBATCH --mem is 20G while %mem in the .gjf is 16GB. Gaussian needs working
#   space beyond %mem for the process itself; asking SLURM for exactly %mem is
#   how a job gets killed at hour 30 with no useful error.

set -euo pipefail

# ======================= SETTINGS -- EDIT THESE =======================
NCAA="OMY"
GAUSSIAN_MODULE="gaussian/g16_C02"
# ======================================================================

cd "${SLURM_SUBMIT_DIR:-$PWD}"

GJF="${NCAA}_opt.gjf"
LOG="${NCAA}_opt.log"
CHK="${NCAA}_opt.chk"
RESTART_GJF="${NCAA}_opt_restart.gjf"

echo "=== ${NCAA} geometry optimisation ==="
echo "    directory: $(pwd)"
echo "    started:   $(date)"

if [ ! -s "${GJF}" ]; then
    echo "ERROR: ${GJF} not found. Run 01_make_gjf.sh first." >&2
    exit 1
fi

# --- sanity: %nproc in the input should match the cores SLURM gave us ----
GJF_NPROC=$(grep -oP '^%nproc=\K[0-9]+' "${GJF}" || echo "")
if [ -n "${GJF_NPROC}" ] && [ -n "${SLURM_NTASKS:-}" ] \
   && [ "${GJF_NPROC}" != "${SLURM_NTASKS}" ]; then
    echo "WARNING: %nproc=${GJF_NPROC} in ${GJF} but SLURM gave"
    echo "         ${SLURM_NTASKS} tasks. Gaussian will use ${GJF_NPROC}"
    echo "         threads regardless, so these should agree."
fi

module load "${GAUSSIAN_MODULE}"

# --- fresh run, or pick up where a timed-out job left off ----------------
# The old script tested [ -f $NCAA_opt.chk ], which bash read as the variable
# NCAA_opt -- unset -- so the test was [ -f .chk ] and never true. The restart
# branch was dead code: every resubmit after a timeout silently started again
# from the initial geometry.
if [ -s "${CHK}" ]; then
    echo ""
    echo "Found ${CHK} ($(du -h "${CHK}" | cut -f1)) -- restarting from it."
    echo "A restart reads the route, geometry and accumulated Hessian from the"
    echo "checkpoint, so the input needs nothing but the route line."
    ROUTE=$(grep -m1 '^#' "${GJF}" | sed 's/opt=([^)]*)/opt=restart/')
    {
        grep -m1 '^%nproc' "${GJF}" || true
        grep -m1 '^%mem'   "${GJF}" || true
        echo "%chk=${CHK}"
        echo "${ROUTE}"
        echo ""
    } > "${RESTART_GJF}"
    echo ""
    echo "--- ${RESTART_GJF} ---"
    sed 's/^/    /' "${RESTART_GJF}"
    echo ""
    g16 "${RESTART_GJF}" "${LOG}"
else
    echo ""
    echo "No checkpoint -- starting fresh from ${GJF}."
    g16 "${GJF}" "${LOG}"
fi

echo ""
echo "    finished:  $(date)"
echo ""

# --- did it converge? ----------------------------------------------------
if grep -q "Optimization completed" "${LOG}"; then
    echo "=== CONVERGED ==="
    echo ""
    echo "Final convergence criteria (all four should read YES):"
    grep -E "Maximum Force|RMS +Force|Maximum Displacement|RMS +Displacement" \
        "${LOG}" | tail -4 | sed 's/^/    /'
    echo ""
    echo "Optimisation steps: $(grep -c 'Step number' "${LOG}" 2>/dev/null || true)"
    echo ""
    echo "LOOK AT THE GEOMETRY before going further. A converged structure can"
    echo "still be a folded conformer, which gives charges for a shape the"
    echo "residue never adopts in a protein -- and no later check catches that:"
    echo ""
    echo "    obabel ${LOG} -O ${NCAA}_opt.pdb && pymol ${NCAA}_opt.pdb"
    echo ""
    echo "Check: ring still planar, both amides planar and trans, L"
    echo "configuration at CA, side chain not folded onto the backbone."
else
    echo "=== DID NOT CONVERGE in the time allowed ==="
    echo ""
    grep -E "Maximum Force|RMS +Force|Maximum Displacement|RMS +Displacement" \
        "${LOG}" | tail -4 | sed 's/^/    /'
    echo ""
    if grep -qE "Error termination|galloc|Out-of-memory" "${LOG}"; then
        echo "Gaussian reported an error rather than simply running out of time:"
        grep -E "Error termination|galloc|Out-of-memory" "${LOG}" \
            | tail -3 | sed 's/^/    /'
        echo ""
        echo "Memory errors mean %mem in the .gjf is too close to SBATCH --mem."
    else
        echo "${CHK} holds the latest geometry. Resubmit this same script and"
        echo "it will restart from the checkpoint -- which, unlike the old"
        echo "version, now actually happens."
    fi
    exit 1
fi

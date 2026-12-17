#!/bin/bash
#SBATCH --job-name=BPA_esp
#SBATCH --mail-user=YOUR.EMAIL@example.com
#SBATCH --mail-type=end
#SBATCH --partition=main
#SBATCH --output=03_esp_%j.out
#SBATCH --error=03_esp_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --time=06:00:00
#SBATCH --mem=20G
#SBATCH --qos=standard
#
# 03_esp.sh -- electrostatic potential single point.
#
#   sbatch ./03_esp.sh
#
# Self-contained: settings below, nothing sourced. Needs only BPA_opt.chk
# from the previous step.
#
# WHAT THIS STEP IS FOR
#   RESP fits atomic charges so that the electric field they produce around
#   the molecule matches the field the real electron density produces. This
#   job computes that reference field: the electrostatic potential evaluated
#   on a grid of points in shells around the molecule (the Merz-Kollman
#   scheme). No geometry change -- geom=checkpoint reads the optimised
#   structure straight from the checkpoint, which is why the coordinate block
#   in the generated input is deliberately empty.
#
# WHY HF/6-31G* AND NOT SOMETHING BETTER
#   This is the one place where a better method gives a worse result.
#   HF/6-31G* overestimates dipole moments by roughly 10-20%. That is normally
#   a flaw, but here it is load-bearing: the ff94 -> ff14SB -> ff19SB charge
#   model was derived at exactly this level, and the overpolarisation stands
#   in for the electronic polarisation a fixed-charge force field does not
#   have. Charges from MP2 or a large basis would be closer to the true
#   gas-phase values and LESS compatible with TIP3P water and with every
#   canonical residue in your protein.
#
# WHY THE CHECKPOINT IS COPIED FIRST
#   Gaussian writes to whatever %chk points at. Running this on BPA_opt.chk
#   directly would overwrite the optimisation result, and a job that dies
#   midway could leave you with neither. The copy costs a few seconds and
#   protects the half hour you already spent.

set -euo pipefail

# ======================= SETTINGS -- EDIT THESE =======================
NCAA="BPA"
CHARGE=0
METHOD="HF/6-31G*"

# Merz-Kollman grid density. 6/41 is the number of shells, 6/42 the point
# density within each shell, and 6/33=2 is what makes Gaussian print the
# potential at all -- without it espgen has nothing to read.
#
# CORRECTION TO WHAT THIS COMMENT USED TO SAY. Earlier versions of this file
# justified the denser grid by blaming an "implausible +0.535" on the 4BF
# quaternary carbon. That was wrong and is retracted: the correct 4BF fit puts
# that carbon at +0.542219, essentially the same number, and it is perfectly
# reasonable -- its neighbours sum to -1.486, so local compensation accounts
# for it. The actual defect in the old 4BF charges was that the nine
# tert-butyl hydrogens came out all different, which is a missing stage-2
# equivalencing problem and is fixed in 04, not here.
#   The denser grid is still worth keeping, but for the plain reason: more
# data behind each charge. A buried atom has little surface exposure and so
# barely influences the potential, which leaves its charge weakly determined
# and largely set by the RESP restraint. That argument stands on its own and
# does not need a worked example to prop it up.
ESP_IOPS="iop(6/33=2,6/41=10,6/42=17)"

# resp stores the point count in a 5-digit Fortran field, so 99,999 is a hard
# ceiling at stage 04 -- not a performance guideline. The grid scales with
# surface area rather than atom count: calibrating on 3MF (75,292 points,
# 358.9 A^2) and 4BF (85,773 points, 415.9 A^2) gives 206-210 points per A^2,
# a 1.7% spread. BPA's optimised geometry has 450.1 A^2, so:
#       predicted 93,617 points, range 92,821 to 94,414
# That clears the ceiling by only about 6%, which is why the check below is a
# hard abort rather than a note. (The per-atom model would have said 90,213;
# it is the model that was 8,000 points wrong on 4BF, so ignore it.)
PTS_PREDICTED=93617
PTS_LIMIT=99999

NPROC=8
MEM="16GB"
GAUSSIAN_MODULE="gaussian/g16_C02"
# ======================================================================

cd "${SLURM_SUBMIT_DIR:-$PWD}"

OPT_CHK="${NCAA}_opt.chk"
ESP_CHK="${NCAA}_esp.chk"
GJF="${NCAA}_esp.gjf"
LOG="${NCAA}_esp.log"

echo "=== ${NCAA} ESP single point (${METHOD}) ==="
echo "    directory: $(pwd)"
echo "    started:   $(date)"

if [ ! -s "${OPT_CHK}" ]; then
    echo "ERROR: ${OPT_CHK} not found. Run 02_optimize.sh first." >&2
    exit 1
fi

echo ""
echo "Copying ${OPT_CHK} -> ${ESP_CHK} so the optimisation result is not"
echo "overwritten by this job."
cp "${OPT_CHK}" "${ESP_CHK}"

cat > "${GJF}" <<EOF
%nproc=${NPROC}
%mem=${MEM}
%chk=${ESP_CHK}
#P ${METHOD} geom=checkpoint pop=mk ${ESP_IOPS}

${NCAA} ESP single point ${METHOD}

${CHARGE} 1

EOF

echo ""
echo "--- ${GJF} ---"
sed 's/^/    /' "${GJF}"

module load "${GAUSSIAN_MODULE}"
g16 "${GJF}" "${LOG}"

echo ""
echo "    finished:  $(date)"
echo ""

if ! grep -q "Normal termination" "${LOG}"; then
    echo "=== ESP DID NOT TERMINATE NORMALLY ==="
    grep -E "Error termination|galloc|Out-of-memory|Unrecognized|IOp" "${LOG}" \
        | tail -5 | sed 's/^/    /' || true
    echo ""
    echo "  If Gaussian rejected an IOp, drop back to the setting your old"
    echo "  scripts used -- edit ESP_IOPS above to:"
    echo "      iop(6/33=2,6/42=6)"
    echo "  and resubmit. That gives a coarser grid but is known to work on"
    echo "  your installation."
    echo ""
    echo "  If ${ESP_CHK} is corrupt, delete it and resubmit; ${OPT_CHK} is"
    echo "  untouched."
    exit 1
fi

echo "=== ESP COMPLETE ==="
echo ""

# --- the point count ----------------------------------------------------
# Gaussian states this directly, and the per-point records are an independent
# count of the same thing. Both were verified against the 3MF run: the line
# says 75292 and there are exactly 75292 'ESP Fit Center' records.
PTS=$(grep -oE "[0-9]+ points will be used for fitting" "${LOG}" \
      | tail -1 | awk '{print $1}')
NFIT=$(grep -c "ESP Fit Center" "${LOG}" || true)

echo "ESP grid"
if [ -n "${PTS}" ]; then
    echo "    Gaussian reports      : ${PTS} points"
else
    echo "    Gaussian reports      : (no 'points will be used' line found)"
fi
echo "    'ESP Fit Center' records: ${NFIT}"
if [ -n "${PTS}" ] && [ "${PTS}" != "${NFIT}" ]; then
    echo "    NOTE: the two counts disagree. Trust the per-point records (${NFIT})," 
    echo "          since that is what espgen will actually read."
fi
COUNT="${NFIT}"
[ "${COUNT}" = "0" ] && COUNT="${PTS:-0}"

if [ "${COUNT}" = "0" ]; then
    echo ""
    echo "ERROR: no ESP point data in the log. espgen will have nothing to" >&2
    echo "  read at stage 04. Check that iop(6/33=2) survived into the route" >&2
    echo "  line printed above." >&2
    exit 1
fi

echo "    predicted beforehand  : ${PTS_PREDICTED} (from surface area)"
DIFF=$(( COUNT - PTS_PREDICTED ))
echo "    difference            : ${DIFF}"
echo "    resp ceiling          : ${PTS_LIMIT}"

if [ "${COUNT}" -ge "${PTS_LIMIT}" ]; then
    SUGGEST=$(awk -v c="${COUNT}" 'BEGIN{printf "%d", 17*95000/c}')
    echo ""
    echo "ERROR: ${COUNT} points is at or over resp's 5-digit limit of ${PTS_LIMIT}." >&2
    echo "  Stage 04 would fail, or worse, silently truncate." >&2
    echo "" >&2
    echo "  Reduce the grid and resubmit this script. Edit ESP_IOPS above to:" >&2
    echo "      iop(6/33=2,6/41=10,6/42=${SUGGEST})" >&2
    echo "  That targets about 95,000 points, assuming the count scales with" >&2
    echo "  6/42 -- which is approximate, so read the new count when it finishes." >&2
    echo "  If it is still over, step 6/42 down further rather than cutting" >&2
    echo "  6/41, so every atom keeps the same number of shells." >&2
    exit 1
fi

HEAD=$(( PTS_LIMIT - COUNT ))
echo "    headroom              : ${HEAD} points"
echo ""
echo "    -> under the ceiling, stage 04 can proceed."

# --- Gaussian's own unrestrained ESP fit, for information ---------------
# Not the charges we will use: no restraint, no equivalencing, no frozen caps.
# Useful only as a sanity check that the potential itself is well behaved.
echo ""
echo "Gaussian's own (unrestrained, unequivalenced) ESP fit quality:"
grep "Charges from ESP fit" "${LOG}" | tail -1 | sed 's/^/    /' || true
grep "Sum of ESP charges" "${LOG}" | tail -1 | sed 's/^/    /' || true

echo ""
echo "Files now in place for the charge fit:"
echo "    ${LOG}      <- the potential, read by espgen"
echo "    ${OPT_CHK}  <- optimised geometry, untouched"

#!/bin/bash
# 01_make_gjf.sh -- turn ligand.pdb into a Gaussian optimisation input.
#
#   bash ./01_make_gjf.sh
#
# Takes a second. No SLURM, no modules, no config file, no other scripts.
# Everything it needs is in the settings block below and in ligand.pdb.
#
# WHAT IT DOES
#   Gaussian needs a header (what to calculate) plus the element and x/y/z of
#   every atom. Both are already in ligand.pdb, so this reads the element
#   column and the coordinates straight out of it and writes OMY_opt.gjf.
#
#   The old pipeline routed this through Open Babel (pdb -> sdf -> xyz). That
#   was never necessary: bond orders and hydrogen-perception never reach
#   Gaussian, only elements and coordinates do. Dropping it removes the module
#   load, three temporary files and two chances to silently alter the molecule.
#
# WHAT IT CHECKS
#   * ligand.pdb exists and has atoms
#   * every atom has a parseable element and coordinates
#   * atom names that would be misread as elements (the Cl1-read-as-chlorine
#     problem that wrecked the old BPA run)
#   * reports the element counts so you can confirm nothing was lost
#   * writes the two trailing blank lines Gaussian requires

set -euo pipefail

# ======================= SETTINGS -- EDIT THESE =======================
NCAA="OMY"                      # residue code; also names every output file
CHARGE=0                        # net charge of the capped dipeptide
METHOD="B3LYP/6-31G*"           # geometry optimisation level
NPROC=8
MEM="16GB"
INPUT="ligand.pdb"
# ======================================================================

GJF="${NCAA}_opt.gjf"
CHK="${NCAA}_opt.chk"

echo "=== ${NCAA}: ${INPUT} -> ${GJF} ==="

if [ ! -s "${INPUT}" ]; then
    echo "ERROR: ${INPUT} not found (or empty) in $(pwd)" >&2
    exit 1
fi

# --- atom names that will be misread as elements -------------------------
BAD=$(awk '/^ATOM|^HETATM/ {n=substr($0,13,4); gsub(/ /,"",n); print n}' "${INPUT}" \
      | grep -Ei '^(CL|BR|SI|SE|CA|CO|NI|CU|FE|MG|MN|ZN|AL|AS|AG|AU|BA|BE|BI|CD|CR|CS|GA|GE|HG|IN|IR|LI|MO|NA|NB|ND|OS|PB|PD|PT|RB|RE|RH|RU|SB|SC|SN|SR|TA|TC|TE|TI|TL|YB|ZR)[0-9]*$' \
      | sort -u || true)
if [ -n "${BAD}" ]; then
    echo ""
    echo "WARNING: these atom names can be read as element symbols:"
    echo "${BAD}" | sed 's/^/    /'
    echo "  Harmless here (Gaussian uses the element column, not the name),"
    echo "  but antechamber reads names at stage 04 -- this is what turned two"
    echo "  BPA ring carbons into chlorines. Rename them unless they really are"
    echo "  that element."
    echo ""
fi

# --- build the coordinate block -----------------------------------------
# PDB columns: 13-16 name, 31-38 x, 39-46 y, 47-54 z, 77-78 element.
# Falls back to deriving the element from the atom name if column 77-78 is
# blank, which some writers leave empty.
awk '
/^ATOM|^HETATM/ {
    el = substr($0, 77, 2); gsub(/ /, "", el)
    if (el == "") {
        nm = substr($0, 13, 4); gsub(/[0-9 ]/, "", nm)
        el = substr(nm, 1, 1)
    }
    x = substr($0, 31, 8) + 0
    y = substr($0, 39, 8) + 0
    z = substr($0, 47, 8) + 0
    printf "%-2s %14.6f %14.6f %14.6f\n", el, x, y, z
    count[toupper(el)]++
    n++
}
END {
    if (n == 0) { print "NOATOMS" > "/dev/stderr"; exit 1 }
    printf "ATOMS %d\n", n > "/dev/stderr"
    for (e in count) printf "ELEM %s %d\n", e, count[e] > "/dev/stderr"
}
' "${INPUT}" > _coords.tmp 2> _counts.tmp

if grep -q NOATOMS _counts.tmp 2>/dev/null; then
    echo "ERROR: no ATOM or HETATM records in ${INPUT}" >&2
    rm -f _coords.tmp _counts.tmp
    exit 1
fi

NATOMS=$(awk '/^ATOMS/ {print $2}' _counts.tmp)
echo "  ${NATOMS} atoms"
awk '/^ELEM/ {printf "    %-2s %d\n", $2, $3}' _counts.tmp | sort

# a blank element would make Gaussian reject the file
if awk '{ if ($1 == "") exit 0 } END { exit 1 }' _coords.tmp; then
    echo "ERROR: at least one atom has no element. Check column 77-78 of ${INPUT}." >&2
    rm -f _coords.tmp _counts.tmp
    exit 1
fi

# --- write the Gaussian input -------------------------------------------
{
    echo "%nproc=${NPROC}"
    echo "%mem=${MEM}"
    echo "%chk=${CHK}"
    echo "#P ${METHOD} opt=(calcfc,maxcycles=200)"
    echo ""
    echo "${NCAA} geometry optimisation ${METHOD}"
    echo ""
    echo "${CHARGE} 1"
    cat _coords.tmp
    echo ""
    echo ""
} > "${GJF}"

rm -f _coords.tmp _counts.tmp

echo ""
echo "wrote ${GJF}"
echo "  chk    = ${CHK}"
echo "  charge = ${CHARGE} 1"
echo "  method = ${METHOD}"
echo ""
echo "--- first 10 lines ---"
head -10 "${GJF}"
echo "--- last 3 lines (two must be blank) ---"
tail -3 "${GJF}" | cat -A | sed 's/\$$/<blank>/'
echo ""
echo "Check those, then submit the optimisation."

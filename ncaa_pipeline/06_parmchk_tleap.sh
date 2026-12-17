#!/bin/bash
#SBATCH --job-name=BPA_parmchk
#SBATCH --mail-user=YOUR.EMAIL@example.com
#SBATCH --mail-type=end
#SBATCH --partition=main
#SBATCH --output=06_parmchk_%j.out
#SBATCH --error=06_parmchk_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=00:30:00
#SBATCH --mem=8G
#SBATCH --qos=standard
#
# 06_parmchk_tleap.sh -- find the missing force-field parameters, clean
# them up, and prove the result does not disturb the rest of the force field.
#
#   sbatch ./06_parmchk_tleap.sh          <- RUN THIS ON THE CLUSTER
#
# Self-contained: settings below, nothing sourced, no helper scripts. Needs
# BPA.prepin from stage 05.
#
# RUN IT ON THE CLUSTER, NOT LOCALLY
#   Unlike stage 05, this stage reads the force field itself: parmchk2
#   consults gaff2.dat to decide which parameters are missing, and tleap reads
#   leaprc.protein.ff19SB. Generate the parameters with the same AmberTools
#   you will simulate with.
#
# WHY IT READS THE PREPIN AND NOT THE .ac
#   1. TYPES. Stage 05 retyped the BACKBONE in the prepin to ff19SB types
#      (N, H, CX, H1, C, O). The .ac still carries GAFF2 types throughout, so
#      parmchk2 run on it emits terms like c3-ns while the prepin declares CX
#      and N, and tleap then cannot find a bond parameter for CX-c3.
#   2. SCOPE. The .ac still contains the 12 ACE and NME atoms, so parmchk2
#      would generate cap-amide terms that no atom in the real system needs.
#
# THE TWO GATES
#   1. ATTN. parmchk2 marks a parameter it could not even guess with
#      "ATTN, need revision" and a zero force constant -- not a weak
#      parameter but the absence of one. This aborts on any.
#   2. STRIPPING. A frcmod OVERRIDES the loaded force field. A term is kept
#      only if at least one of its atom types is GAFF2. GAFF2 types are
#      lowercase and ff19SB protein types are not, so the rule is mechanical.
#      What survives is the cross-terms spanning the ff19SB/GAFF2 boundary.
#
# WHAT IS DIFFERENT ABOUT BPA
#   BPA is the first residue in this set whose SIDE CHAIN contains a carbonyl.
#   Its ketone carries GAFF2 types c and o, which differ from the protein
#   types C and O only by case. The strip rule is case-sensitive and therefore
#   still correct -- 'c' is kept, 'C' is dropped -- but a single case slip
#   anywhere in the chain would silently reassign every protein carbonyl in
#   the system. The checks below confirm all four types survive as distinct
#   entries in the built topology.
#
#   This stage now also runs the Lennard-Jones leak check itself, rather than
#   only building the two topologies for it. An empty NONBON section is good
#   evidence of no leak, since LJ terms can only come from NONBON entries, but
#   comparing the built topologies is the direct measurement.

set -euo pipefail

# ======================= SETTINGS -- EDIT THESE =======================
NCAA="BPA"
TYPING="gaff2"
AMBER_MODULE="Amber/22.4-foss-2022a-AmberTools-22.5-CUDA-11.7.0"
WATER="tip3p"
# ======================================================================

cd "${SLURM_SUBMIT_DIR:-$PWD}"

AC="${NCAA}.ac"
PREPIN="${NCAA}.prepin"
RAW="${NCAA}_raw.frcmod"
FRCMOD="${NCAA}.frcmod"
STRIPLOG="${NCAA}_stripped.log"

echo "=== ${NCAA}: parameters ==="
echo "    directory: $(pwd)"

[ -s "${PREPIN}" ] || { echo "ERROR: ${PREPIN} not found. Run stage 05 first." >&2
                        exit 1; }

BADTYPE=$(awk 'NF==11 && $1 ~ /^[0-9]+$/ && $2 != "DUMM" \
               && ($2=="N"||$2=="H"||$2=="CA"||$2=="HA"||$2=="C"||$2=="O") \
               {printf "%s=%s ", $2, $3}' "${PREPIN}")
echo "  backbone types in ${PREPIN}: ${BADTYPE}"
case "${BADTYPE}" in
    *"CA=CX"*) ;;
    *) echo "" >&2
       echo "ERROR: CA is not typed CX in ${PREPIN}." >&2
       echo "  Stage 05 should have retyped the backbone." >&2
       exit 1 ;;
esac

# The ketone must still be lowercase GAFF2 in the prepin. If stage 05's
# retyping had matched by type instead of by name it could have caught these.
KET=$(awk 'NF==11 && $1 ~ /^[0-9]+$/ && ($2=="CK"||$2=="OK") \
           {printf "%s=%s ", $2, $3}' "${PREPIN}")
echo "  ketone types in ${PREPIN}: ${KET}"
case "${KET}" in
    *"CK=c "*|*"CK=c"*) ;;
    *) echo "ERROR: CK is not typed lowercase 'c'. The side-chain carbonyl" >&2
       echo "  must stay GAFF2, or the strip rule will drop its terms." >&2
       exit 1 ;;
esac

if command -v module >/dev/null 2>&1; then
    module load "${AMBER_MODULE}"
else
    echo "  note: no 'module' command -- using the AmberTools on PATH."
fi
for exe in parmchk2 tleap; do
    command -v "${exe}" >/dev/null 2>&1 || {
        echo "ERROR: ${exe} is not on PATH." >&2; exit 1; }
done
echo "  parmchk2: $(command -v parmchk2)"
echo "  tleap:    $(command -v tleap)"

# ---------------------------------------------------------------------------
echo ""
echo "[1/6] parmchk2 -s ${TYPING} on ${PREPIN} (prepi format)"
parmchk2 -i "${PREPIN}" -f prepi -o "${RAW}" -s "${TYPING}"
[ -s "${RAW}" ] || { echo "ERROR: ${RAW} not written." >&2; exit 1; }
echo "      ${RAW}: $(grep -c . "${RAW}") non-empty lines"

# ---------------------------------------------------------------------------
echo ""
echo "[2/6] checking for unresolved parameters"
if grep -q "ATTN" "${RAW}"; then
    echo "ERROR: ${RAW} contains unresolved terms:" >&2
    grep -n "ATTN" "${RAW}" | sed 's/^/    /' >&2
    echo "" >&2
    echo "  These carry zero force constants. Do NOT run MD." >&2
    exit 1
fi
echo "      no ATTN flags"

HIGH=$(grep -n "penalty score" "${RAW}" \
       | awk -F'penalty score=' '$2+0 > 50 {print}' || true)
if [ -n "${HIGH}" ]; then
    echo ""
    echo "      WARNING: parameters guessed by distant analogy (penalty > 50):"
    echo "${HIGH}" | sed 's/^/        /'
    echo "      Not fatal, but these are the weakest terms in the residue."
else
    echo "      no penalty score above 50"
fi

# ---------------------------------------------------------------------------
echo ""
echo "[3/6] stripping pure-protein terms"
python3 -I - "${RAW}" "${FRCMOD}" "${STRIPLOG}" <<'PYEOF'
import sys

src, dst, log = sys.argv[1], sys.argv[2], sys.argv[3]

LAYOUT = {"MASS": (0, 1), "BOND": (0, 2), "ANGLE": (0, 3),
          "DIHE": (0, 4), "IMPROPER": (0, 4), "NONBON": (2, 1)}


def types_of(line, start, n):
    """Atom types sit in 2-char fields separated by '-', so the stride is 3."""
    return [line[start + 3 * i: start + 3 * i + 2].strip() for i in range(n)]


section = None
kept = dropped = 0
out, dlog, kept_terms = [], [], []

for raw in open(src):
    line = raw.rstrip("\n")
    stripped = line.strip()

    if stripped in LAYOUT:
        section = stripped
        out.append(line)
        continue
    if not stripped:
        section = None
        out.append(line)
        continue
    if section is None:
        out.append(line)
        continue

    start, n = LAYOUT[section]
    ts = types_of(line, start, n)
    # keep the term if ANY of its types is GAFF2 (lowercase)
    if any(t and t == t.lower() for t in ts):
        out.append(line)
        kept += 1
        kept_terms.append((section, "-".join(ts)))
    else:
        dropped += 1
        dlog.append(f"dropped  [{section:<8}] {'-'.join(ts)}")

open(dst, "w").write("\n".join(out) + "\n")
with open(log, "w") as fh:
    fh.write("\n".join(dlog) + "\n")
    fh.write(f"\nkept {kept} term(s), dropped {dropped} pure-protein term(s)\n")

print(f"      kept {kept}, dropped {dropped} pure-protein term(s)")
by = {}
for s, t in kept_terms:
    by.setdefault(s, []).append(t)
for s in ("MASS", "BOND", "ANGLE", "DIHE", "IMPROPER", "NONBON"):
    if s in by:
        print(f"        {s:<9} {len(by[s])}: {' '.join(by[s])}")
if kept == 0:
    sys.exit("ERROR: every term was dropped. The residue has no GAFF2 types, "
             "so the backbone retyping in stage 05 probably did not run.")
if "NONBON" in by:
    sys.exit(f"ERROR: {len(by['NONBON'])} NONBON entry/entries survived the "
             "strip. A NONBON line in a frcmod replaces that atom type's "
             "Lennard-Jones parameters everywhere in the system. Inspect them "
             "before going on.")
print("      NONBON section is empty -- no Lennard-Jones override")
PYEOF
[ -s "${FRCMOD}" ] || { echo "ERROR: ${FRCMOD} not written." >&2; exit 1; }

echo ""
echo "      --- ${FRCMOD} ---"
sed 's/^/        /' "${FRCMOD}"

# ---------------------------------------------------------------------------
echo ""
echo "[4/6] tleap test build of ACE-${NCAA}-NME"
tleap -f - > tleap_test.out 2>&1 <<EOF
source leaprc.protein.ff19SB
source leaprc.gaff2
source leaprc.water.${WATER}
loadamberprep ${PREPIN}
loadamberparams ${FRCMOD}
test_aa = sequence { ACE ${NCAA} NME }
saveAmberParm test_aa ${NCAA}_test.prmtop ${NCAA}_test.rst7
savePDB test_aa ${NCAA}_test.pdb
quit
EOF

if grep -qiE "FATAL|Could not find|unknown element|no parameters|Parameter file was not saved" tleap_test.out; then
    echo "ERROR: tleap failed." >&2
    sed 's/^/    /' tleap_test.out >&2
    exit 1
fi
[ -s "${NCAA}_test.prmtop" ] || {
    echo "ERROR: ${NCAA}_test.prmtop not built." >&2
    sed 's/^/    /' tleap_test.out >&2; exit 1; }
echo "      ${NCAA}_test.prmtop built"
grep -iE "Errors|Warnings|Notes" tleap_test.out | sed 's/^/        /' || true

# ---------------------------------------------------------------------------
echo ""
echo "[5/6] reference prmtop WITHOUT the ncAA frcmod, for the leak check"
tleap -f - > tleap_ref.out 2>&1 <<EOF
source leaprc.protein.ff19SB
source leaprc.water.${WATER}
ref_aa = sequence { ACE ALA NME }
saveAmberParm ref_aa ref_ALA.prmtop ref_ALA.rst7
quit
EOF
[ -s ref_ALA.prmtop ] || { echo "ERROR: ref_ALA.prmtop not built." >&2
                           sed 's/^/    /' tleap_ref.out >&2; exit 1; }
echo "      ref_ALA.prmtop built"

# ---------------------------------------------------------------------------
echo ""
echo "[6/6] Lennard-Jones leak check and backbone comparison"
python3 -I - "${NCAA}_test.prmtop" ref_ALA.prmtop "${NCAA}.ac" <<'PYEOF'
import sys, re, math

def flags(p):
    t = open(p).read(); out = {}
    for m in re.finditer(r"%FLAG (\S+)\s*\n%FORMAT\(([^)]*)\)\s*\n(.*?)(?=%FLAG|\Z)",
                         t, re.S):
        out[m.group(1)] = m.group(3)
    return out

def fixed(b, w):
    s = b.replace("\n", "")
    return [s[i:i + w].strip() for i in range(0, len(s), w) if s[i:i + w].strip()]

nums = lambda b: [float(x) for x in b.split()]
ints = lambda b: [int(x) for x in b.split()]

new, ref = flags(sys.argv[1]), flags(sys.argv[2])

def lj(f):
    ty = fixed(f["AMBER_ATOM_TYPE"], 4)
    idx = ints(f["ATOM_TYPE_INDEX"]); npi = ints(f["NONBONDED_PARM_INDEX"])
    A = nums(f["LENNARD_JONES_ACOEF"]); B = nums(f["LENNARD_JONES_BCOEF"])
    nt = max(idx); out = {}
    for t, i in zip(ty, idx):
        k = npi[nt * (i - 1) + (i - 1)] - 1
        out[t] = (A[k], B[k])
    return out, set(ty)

ljn, tn = lj(new); ljr, tr = lj(ref)
bad_case = False
print(f"  atom types in the ncAA topology : {' '.join(sorted(tn))}")
print(f"  atom types in the ALA reference  : {' '.join(sorted(tr))}")

shared = sorted(tn & tr)
print(f"\n  LENNARD-JONES LEAK CHECK -- {len(shared)} shared types")
leak = []
for t in shared:
    a1, b1 = ljr[t]; a2, b2 = ljn[t]
    same = abs(a1 - a2) < 1e-6 and abs(b1 - b2) < 1e-6
    if not same:
        leak.append(t)
    print(f"    {t:4s} ref A={a1:14.4f} B={b1:10.4f}   new A={a2:14.4f} "
          f"B={b2:10.4f}   {'OK' if same else '*** LEAK ***'}")
print(f"    leaked types: {leak if leak else 'NONE'}")
print(f"    types only in the ncAA topology: {sorted(tn - tr)}")

# The case-sensitivity point. Which lowercase types the SIDE CHAIN actually
# uses is read from the .ac rather than assumed, so this is a real requirement
# for a residue with a side-chain carbonyl and silently inapplicable for one
# without (4BF, NAL and 3MF have no lowercase c or o at all).
BB = {"N", "H", "CA", "HA", "C", "O"}
side_types = set()
for line in open(sys.argv[3]):
    if line.startswith("ATOM"):
        nm = line[13:17].strip(); rs = line[17:20].strip()
        if rs not in ("ACE", "NME") and nm not in BB:
            side_types.add(line.split()[-1])
want = [u for u in ("C", "O") if u.lower() in side_types]
print(f"\n  side chain uses the lowercase GAFF2 types: "
      f"{' '.join(sorted(side_types)) or '(none)'}")
if not want:
    print("    no side-chain carbonyl here, so there is no C/c or O/o pair to"
          " separate")
for u in want:
    l = u.lower()
    if u not in tn or l not in tn:
        print(f"    {u}/{l}: ONLY {u if u in tn else l} is in the topology")
        bad_case = True
    elif ljn[u] == ljn[l]:
        print(f"    {u}/{l}: IDENTICAL Lennard-Jones -- the case distinction "
              "collapsed")
        bad_case = True
    else:
        print(f"    {u} A={ljn[u][0]:.4f} B={ljn[u][1]:.4f}   "
              f"{l} A={ljn[l][0]:.4f} B={ljn[l][1]:.4f}   distinct")

def bonded(f):
    ty = fixed(f["AMBER_ATOM_TYPE"], 4); nm = fixed(f["ATOM_NAME"], 4)
    bk = nums(f["BOND_FORCE_CONSTANT"]); be = nums(f["BOND_EQUIL_VALUE"])
    ak = nums(f["ANGLE_FORCE_CONSTANT"]); ae = nums(f["ANGLE_EQUIL_VALUE"])
    bonds = {}
    for fl in ("BONDS_INC_HYDROGEN", "BONDS_WITHOUT_HYDROGEN"):
        w = ints(f[fl])
        for k in range(0, len(w), 3):
            i, j, p = w[k] // 3, w[k + 1] // 3, w[k + 2] - 1
            bonds[tuple(sorted((nm[i], nm[j])))] = (bk[p], be[p])
    angs = {}
    for fl in ("ANGLES_INC_HYDROGEN", "ANGLES_WITHOUT_HYDROGEN"):
        w = ints(f[fl])
        for k in range(0, len(w), 4):
            i, j, l, p = w[k] // 3, w[k + 1] // 3, w[k + 2] // 3, w[k + 3] - 1
            angs[(min(nm[i], nm[l]), nm[j], max(nm[i], nm[l]))] = (
                ak[p], math.degrees(ae[p]))
    return bonds, angs, ty, nm

bn, an, tyn, nmn = bonded(new); br, ar, tyr, nmr = bonded(ref)
print("\n  BACKBONE BONDED TERMS vs canonical ALA")
print(f"    alpha-carbon type: reference {tyr[nmr.index('CA')]}   "
      f"ncAA {tyn[nmn.index('CA')]}   "
      "(CX and XC are aliases with identical parameters)")
bad = 0
for k in (("CA", "N"), ("C", "CA"), ("CA", "HA"), ("H", "N"), ("CA", "CB")):
    kk = tuple(sorted(k))
    if kk in br and kk in bn:
        same = br[kk] == bn[kk]
        note = ""
        if not same and kk == tuple(sorted(("CA", "CB"))):
            note = "   (expected: the CX-c3 hybrid boundary)"
        elif not same:
            bad += 1
            note = "   *** UNEXPECTED ***"
        print(f"    bond {'-'.join(k):8s} ref {br[kk]}   new {bn[kk]}   "
              f"{'OK' if same else 'DIFFER'}{note}")
for k in (("CA", "C", "O"), ("C", "CA", "N")):
    kk = (min(k[0], k[2]), k[1], max(k[0], k[2]))
    if kk in ar and kk in an:
        same = (abs(ar[kk][0] - an[kk][0]) < 1e-6
                and abs(ar[kk][1] - an[kk][1]) < 1e-4)
        if not same:
            bad += 1
        print(f"    angle {'-'.join(k):9s} ref ({ar[kk][0]:.1f}, {ar[kk][1]:.2f})"
              f"   new ({an[kk][0]:.1f}, {an[kk][1]:.2f})   "
              f"{'OK' if same else 'DIFFER ***'}")

q = {}
for line in open(sys.argv[3]):
    if line.startswith("ATOM"):
        q[line[13:17].strip()] = float(line.split()[-2])
pq = nums(new["CHARGE"]); pn = fixed(new["ATOM_NAME"], 4)
print("\n  CHARGES: .ac -> prmtop")
for n in ("CK", "OK", "CG", "CP1", "HP4"):
    if n in q and n in pn:
        v = pq[pn.index(n)] / 18.2223
        d = abs(v - q[n]); bad += d > 1e-5
        print(f"    {n:5s} .ac {q[n]:+.6f}   prmtop {v:+.6f}   "
              f"{'OK' if d < 1e-5 else 'DIFFER ***'}")
print(f"\n  net charge in the prmtop: {sum(pq)/18.2223:+.6f}")
print(f"  CMAP_COUNT   ncAA: {new.get('CMAP_COUNT','(absent)').split()}   "
      f"ref ALA: {ref.get('CMAP_COUNT','(absent)').split()}")
print("    (0 0 for the ncAA is the expected ff19SB limitation: the CMAP")
print("     correction is keyed to canonical residue names)")

if leak or bad or bad_case:
    sys.exit("\n  PROBLEM FOUND -- do not use these parameters")
print("\n  all checks passed")
PYEOF

echo ""
echo "=== ${NCAA} PARAMETERS BUILT ==="
echo ""
echo "Keep these three files:"
echo "    ${PREPIN}       -> loadamberprep"
echo "    ${FRCMOD}       -> loadamberparams   (ONE frcmod, stripped)"
echo "    ${STRIPLOG}     -> record of what was removed, for the methods"
echo ""
echo "Load order for your protein system:"
echo "    source leaprc.protein.ff19SB"
echo "    source leaprc.gaff2"
echo "    source leaprc.water.${WATER}"
echo "    loadamberprep   ${PREPIN}"
echo "    loadamberparams ${FRCMOD}"
echo "    mol = loadpdb your_protein.pdb"
echo ""
echo "NEXT: sbatch 07_test_dipeptide.sh"

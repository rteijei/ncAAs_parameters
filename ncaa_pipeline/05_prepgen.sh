#!/bin/bash
# 05_prepgen.sh -- build the residue template and set the backbone types.
#
#   bash ./05_prepgen.sh
#
# Seconds, no SLURM. Self-contained: settings below, nothing sourced, no other
# scripts. Needs BPA.ac and BPA.mc from stage 04.
#
# WHAT THIS STEP IS FOR
#   prepgen turns the capped dipeptide into a RESIDUE TEMPLATE -- the thing
#   tleap reads to know what BPA is. Three jobs:
#     * drop the 12 cap atoms listed in the .mc, leaving the 32 residue atoms
#     * declare N as the head and C as the tail, so tleap knows how to bond
#       the residue into a chain
#     * convert Cartesian coordinates into the internal-coordinate tree the
#       prepin format uses
#
# WHY THE BACKBONE IS RETYPED AFTERWARDS
#   antechamber -at gaff2 typed every atom with GAFF2, the backbone included:
#   the alpha carbon came out c3, a generic sp3 carbon, and the amide N as ns.
#   ff19SB expects CX at the alpha carbon -- that is the type every canonical
#   residue uses -- with N, H, C, O on the amide and carbonyl.
#
#   Atom types are how parameters are looked up. An alpha carbon typed c3
#   draws its bonded terms from GAFF2 while every neighbouring residue draws
#   them from ff19SB, so the phi and psi torsions either side of the ncAA
#   differ from those everywhere else in the protein -- not because the
#   chemistry differs but because of a typing accident.
#
#   The retyping matches by NAME, so it is unaffected by whether the .ac
#   called the amide nitrogen ns (gaff2) or n (gaff).
#
#   After this the residue is a hybrid: ff19SB backbone, GAFF2 side chain.
#   Stage 06 then keeps only the cross-terms that join the two.
#
# WHAT IS NEW FOR BPA
#   Two separate rings instead of one, so TWO ring-closure LOOP bonds are
#   needed rather than 4BF's one (NAL needed two as well, for the fused pair).
#
#   And BPA has an sp2 carbon that is NOT in a ring: the bridging ketone CK.
#   Every improper prepgen wrote for OMY, NAL, 3MF and 4BF was centred either
#   on a ring atom or on a backbone amide, so whether it also covers an
#   isolated sp2 centre is untested here. Without an improper, CK is free to
#   pyramidalize: nothing else in the force field holds a three-coordinate
#   carbon flat. The check below verifies every sp2 side-chain atom has one
#   and adds CK's if it is missing.

set -euo pipefail

# ======================= SETTINGS -- EDIT THESE =======================
NCAA="BPA"
AMBER_MODULE="Amber/22.4-foss-2022a-AmberTools-22.5-CUDA-11.7.0"
NATOMS_EXPECTED=32          # 44 in the capped molecule minus 12 cap atoms
LOOPS_EXPECTED=2            # one ring closure per ring
# ======================================================================

AC="${NCAA}.ac"
MC="${NCAA}.mc"
PREPIN="${NCAA}.prepin"

echo "=== ${NCAA}: ${AC} -> ${PREPIN} ==="

for f in "${AC}" "${MC}"; do
    [ -s "${f}" ] || { echo "ERROR: ${f} not found. Run 04_resp.sh first." >&2
                       exit 1; }
done

if command -v module >/dev/null 2>&1; then
    module load "${AMBER_MODULE}"
else
    echo "  note: no 'module' command here, so running with the AmberTools"
    echo "        already on PATH (not the cluster)"
fi

if ! command -v prepgen >/dev/null 2>&1; then
    echo "" >&2
    echo "ERROR: prepgen is not on PATH." >&2
    echo "  Either run this on the cluster:" >&2
    echo "      module load ${AMBER_MODULE}" >&2
    echo "      bash ./05_prepgen.sh" >&2
    echo "  or install AmberTools locally:" >&2
    echo "      conda install -c conda-forge ambertools" >&2
    exit 1
fi
echo "  prepgen: $(command -v prepgen)"

# --- the names prepgen and the retyping both depend on -------------------
for n in N H CA HA CB C O; do
    awk -v n="$n" '/^ATOM/ && substr($0,14,4) ~ "^"n" *$" {found=1} END {exit !found}' "${AC}" || {
        echo "ERROR: no atom named '${n}' in ${AC}." >&2
        echo "  Stage 04 should have named it from connectivity." >&2
        exit 1; }
done
echo "  backbone names present: N H CA HA CB C O"

# --- OMIT_NAME entries must be unambiguous ------------------------------
# prepgen matches OMIT_NAME by atom name across the whole file. If a cap atom
# shared a name with a residue atom, the residue's own backbone would be
# omitted too and the template would come out quietly wrong.
#
# The .ac is FIXED-COLUMN: name at 14-17, residue at 18-20. The old version of
# this check used awk's $3 and $4, which breaks the moment a name fills all
# four characters -- 'HT114BF' became a single token and the check silently
# compared only 23 of 4BF's 32 residue atoms, missing all nine tert-butyl
# hydrogens. BPA's names are all three characters or fewer so it would not
# bite here, but the column form is the correct one either way.
awk '/^OMIT_NAME/ {print $2}' "${MC}" | sort > _omit.tmp
awk -v r="${NCAA}" '/^ATOM/ {
        nm=substr($0,14,4); gsub(/ /,"",nm)
        rs=substr($0,18,3); gsub(/ /,"",rs)
        if (rs==r) print nm
     }' "${AC}" | sort > _res.tmp
CLASH=$(comm -12 _omit.tmp _res.tmp)
NOMIT=$(wc -l < _omit.tmp); NRES=$(wc -l < _res.tmp)
rm -f _omit.tmp _res.tmp
echo "  OMIT_NAME entries: ${NOMIT}   residue atoms seen by the clash check: ${NRES}"
if [ "${NRES}" -ne "${NATOMS_EXPECTED}" ]; then
    echo "ERROR: the clash check sees ${NRES} residue atoms, expected ${NATOMS_EXPECTED}." >&2
    echo "  The column offsets are wrong for this file; fix them before trusting" >&2
    echo "  the comparison below." >&2
    exit 1
fi
if [ -n "${CLASH}" ]; then
    echo "ERROR: these OMIT_NAME entries also name residue atoms:" >&2
    echo "${CLASH}" | sed 's/^/    /' >&2
    echo "  prepgen would omit the residue's own atoms. Do not continue." >&2
    exit 1
fi
echo "  OMIT_NAME entries are unambiguous"

# --- prepgen ------------------------------------------------------------
rm -f "${PREPIN}"
prepgen -i "${AC}" -o "${PREPIN}" -m "${MC}" -rn "${NCAA}" > prepgen.log 2>&1 || {
    echo "ERROR: prepgen failed. See prepgen.log" >&2
    tail -20 prepgen.log >&2
    exit 1; }
[ -s "${PREPIN}" ] || { echo "ERROR: ${PREPIN} not written. See prepgen.log" >&2
                        tail -20 prepgen.log >&2; exit 1; }

NAT=$(awk 'NF==11 && $1 ~ /^[0-9]+$/ && $2 != "DUMM" {n++} END {print n+0}' \
      "${PREPIN}")
echo "  ${PREPIN} written: ${NAT} atoms (${NATOMS_EXPECTED} expected)"
if [ "${NAT}" -ne "${NATOMS_EXPECTED}" ]; then
    echo "ERROR: wrong atom count in the template. prepgen either kept a cap" >&2
    echo "  atom or dropped a residue atom; either way the residue is wrong." >&2
    exit 1
fi

# --- retype the backbone to ff19SB protein types -------------------------
cp "${PREPIN}" "${PREPIN}.gaff2"
python3 -I - "${PREPIN}" <<'PYEOF'
import re, sys

TYPES = {"N": "N", "H": "H", "CA": "CX", "HA": "H1", "C": "C", "O": "O"}

# prepin atom line: index, name, type, tree, 3 connectivity ints, 3 internals,
# charge. The tree field is M/S/B/E or a DIGIT at a branch point -- an
# [A-Z]-only pattern silently skips every branch atom.
LINE = re.compile(r"^(\s*\d+\s+)(\S+)(\s+)(\S+)(\s+[A-Z0-9]\s+.*)$")

path = sys.argv[1]
out, changed, seen = [], [], set()
for raw in open(path):
    m = LINE.match(raw.rstrip("\n"))
    if m:
        name, old = m.group(2), m.group(4)
        if name in TYPES and name not in seen:
            seen.add(name)
            new = TYPES[name]
            width = max(len(m.group(4)), len(new))
            raw = (m.group(1) + m.group(2) + m.group(3)
                   + f"{new:<{width}s}" + m.group(5) + "\n")
            changed.append((name, old, new))
    out.append(raw)

missing = sorted(set(TYPES) - seen)
if missing:
    sys.exit(f"ERROR: backbone atoms not found in the prepin: "
             f"{', '.join(missing)}")

open(path, "w").writelines(out)
for name, old, new in changed:
    print(f"    {name:<3s} {old:<4s} -> {new}")
print(f"  {sum(1 for _, o, n in changed if o != n)} type(s) changed")
PYEOF

# --- ring closures and impropers ----------------------------------------
python3 -I - "${PREPIN}" "${AC}" "${LOOPS_EXPECTED}" "${NCAA}" <<'PYEOF'
import sys, collections

prepin, ac, loops_expected, ncaa = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]

# connectivity, types and residue labels from the .ac (fixed columns)
names, types, resn, adj = {}, {}, {}, collections.defaultdict(set)
for line in open(ac):
    if line.startswith("ATOM"):
        i = int(line[4:11]); nm = line[13:17].strip()
        names[i] = nm; types[nm] = line.split()[-1]; resn[nm] = line[17:20].strip()
    elif line.startswith("BOND"):
        p = line.split(); a, b = names[int(p[2])], names[int(p[3])]
        adj[a].add(b); adj[b].add(a)

text = open(prepin).read().splitlines()

def block(tag):
    """line indices of a section's entries. Does NOT stop at a blank line, so
    the result stays correct if this script has already appended to it."""
    try:
        i = next(k for k, l in enumerate(text) if l.strip() == tag)
    except StopIteration:
        return []
    out = []
    for k in range(i + 1, len(text)):
        s = text[k].strip()
        if s in ("LOOP", "IMPROPER", "DONE", "STOP"):
            break
        if s:
            out.append(k)
    return out

loop_i = block("LOOP")
impr_i = block("IMPROPER")
loops = [text[k].split() for k in loop_i]
impr  = [text[k].split() for k in impr_i]

print(f"\n  ring closures (LOOP): {len(loops)}  (expected {loops_expected})")
for l in loops:
    print(f"    {l[0]:>5s} {l[1]:>5s}")
if len(loops) != loops_expected:
    sys.exit(f"ERROR: {len(loops)} ring-closure bond(s) declared, "
             f"{loops_expected} expected. The internal-coordinate tree cannot "
             "express a ring without one LOOP entry per ring; tleap would "
             "build an open chain.")

# Candidates are RESIDUE atoms only. Cap atoms (ACE/NME) never reach the
# prepin -- prepgen omits them -- so an sp2 cap carbon such as the acetyl
# carbonyl must not be counted as missing.
BB = {"N", "H", "CA", "HA", "C", "O"}
centres = {l[2] for l in impr if len(l) == 4}
sp2 = sorted(n for n, t in types.items()
             if t in ("ca", "c") and resn.get(n) == ncaa
             and n not in BB and len(adj[n]) == 3)
print(f"\n  impropers: {len(impr)}   centred on: {' '.join(sorted(centres))}")
print(f"  sp2 side-chain atoms needing one: {len(sp2)}  ({' '.join(sp2)})")

missing = [n for n in sp2 if n not in centres]
if not missing:
    print("  -> every sp2 side-chain atom is held planar")
else:
    print(f"  MISSING impropers on: {' '.join(missing)}")
    added = []
    for n in missing:
        nb = sorted(adj[n])
        # AMBER convention, as in the amide line '+M CA C O': substituents
        # first, the central atom third, the odd one out (the oxygen) last.
        o = [x for x in nb if types[x].startswith("o")]
        rest = [x for x in nb if x not in o]
        order = rest + o if o else nb
        added.append(f"  {order[0]:>4s} {order[1]:>4s} {n:>4s} {order[2]:>4s}")
    # append inside the IMPROPER block, directly after its last entry, so a
    # second run sees them and adds nothing
    at = (impr_i[-1] + 1) if impr_i else (
        next(k for k, l in enumerate(text) if l.strip() == "IMPROPER") + 1)
    text[at:at] = added
    open(prepin, "w").write("\n".join(text) + "\n")
    print(f"  -> added {len(added)} improper(s):")
    for a in added:
        print(f"    {a.strip()}")
    print("     (without one, an isolated sp2 carbon has nothing holding it")
    print("      planar, and it pyramidalizes during MD)")
PYEOF

echo ""
echo "=== ${PREPIN} ready ==="
echo ""
echo "--- backbone and first side-chain atoms ---"
awk 'NF==11 && $1 ~ /^[0-9]+$/ && $2 != "DUMM" \
     {printf "    %-5s %-5s\n", $2, $3}' "${PREPIN}" | head -12
echo ""
echo "Charge sum in the prepin (must be ~0):"
awk 'NF==11 && $1 ~ /^[0-9]+$/ && $2 != "DUMM" {s+=$NF} \
     END {printf "    %+.6f\n", s}' "${PREPIN}"
echo ""
echo "The GAFF2-typed version is kept as ${PREPIN}.gaff2 if you want to diff."
echo "NEXT: sbatch 06_parmchk_tleap.sh"

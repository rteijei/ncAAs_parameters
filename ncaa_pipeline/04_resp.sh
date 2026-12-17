#!/bin/bash
#SBATCH --job-name=BPA_resp
#SBATCH --mail-user=YOUR.EMAIL@example.com
#SBATCH --mail-type=end
#SBATCH --partition=main
#SBATCH --output=04_resp_%j.out
#SBATCH --error=04_resp_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=01:00:00
#SBATCH --mem=4G
#SBATCH --qos=standard

# ============================ SETTINGS ============================
NCAA="BPA"
AMBER_MODULE="Amber/22.4-foss-2022a-AmberTools-22.5-CUDA-11.7.0"

# Side-chain atoms in the order assign_backbone.py walks them: level-by-level
# breadth-first from CB, the whole frontier re-sorted by atom index at each
# level. Derived from the optimised geometry and verified against that exact
# traversal, so the element column should match on the first run -- if it does
# not, the script prints the correct template and aborts rather than guessing.
#
# Ring 2 is numbered so the symmetry reads off the names: CP1 is ipso and the
# equivalent pairs are 2<->6 and 3<->5.
SIDECHAIN_RENAME="CG:C HB2:H HB3:H CD1:C CD2:C CE1:C HD1:H CE2:C HD2:H CZ:C HE1:H HE2:H CK:C OK:O CP1:C CP2:C CP6:C CP3:C HP2:H CP5:C HP6:H CP4:C HP3:H HP5:H HP4:H"

NATOMS_EXPECTED=44
PTS_LIMIT=99999

# Pairs that RESP must make bit-identical. Ring 1 is para-substituted and
# ring 2 monosubstituted, so there are four carbon pairs and four hydrogen
# pairs, plus the CB methylene. BPA has no side-chain methyl, so stage 2 does
# much less here than it did for 3MF (3 pointers) or 4BF (11).
EQUIV_PAIRS="CD1:CD2 CE1:CE2 HD1:HD2 HE1:HE2 CP2:CP6 CP3:CP5 HP2:HP6 HP3:HP5 HB2:HB3"
# ==================================================================

set -uo pipefail

cd "${SLURM_SUBMIT_DIR:-$PWD}"

ESPLOG="${NCAA}_esp.log"
ESPDAT="${NCAA}_esp.dat"

echo "=== ${NCAA} charge fit ==="
echo "    directory: $(pwd)"
echo "    started:   $(date)"
echo

module add "${AMBER_MODULE}" 2>/dev/null || module load "${AMBER_MODULE}"

if ! grep -q "Normal termination" "${ESPLOG}" 2>/dev/null; then
    echo "ERROR: ${ESPLOG} missing or did not terminate normally." >&2
    exit 1
fi

# --- the helpers, written out here so there is nothing to copy in -------
# These two files are identical to the ones used for OMY, NAL, 3MF and 4BF.
# They are written rather than sourced because forgetting to copy them is what
# cost two submissions on NAL and 3MF.
cat > assign_backbone.py <<'PYEOF_ASSIGN'
#!/usr/bin/env python3
"""
assign_backbone.py -- name the atoms of a capped dipeptide .ac file.

WHY CONNECTIVITY AND NOT RESIDUE NAMES
--------------------------------------
antechamber reads the Gaussian log with -fi gout, and a Gaussian log carries
only elements and coordinates. No residue information survives the QM steps,
so every atom arrives here in a single residue called MOL -- whatever the
input PDB said. An earlier version of this script looked for ACE and NME by
residue name and could therefore never work on real input.

Everything here is derived from the bond graph instead:

    ACE CH3 -- C(=O) -- N(-H) -- CA(-HA) -- C(=O) -- N(-H) -- CH3 NME
                                   |
                                   CB  (first side-chain heavy atom)

A terminal methyl is a carbon with three hydrogens and exactly one heavy
neighbour. Of those, the ACE methyl is the one whose neighbour is a carbon
bearing both a terminal oxygen and an amide nitrogen; the NME methyl is the
one whose neighbour is a nitrogen. The acetyl test is what keeps this safe for
4BF, whose three tert-butyl methyls would otherwise all look like ACE
methyls -- their shared neighbour carries no oxygen. OMY's methoxy methyl is
excluded too, since its neighbour is an oxygen.

Elements come from the atom TYPE, never the atom name. The reverse is what
read two BPA ring carbons as chlorine.

WHAT IT WRITES
    <out>.ac    same file with residue names ACE / <NCAA> / NME and standard
                atom names; charges, types, coordinates and bonds untouched
    <mc>        the prepgen main-chain file, OMIT_NAME lines included
    <map>       old name -> new name, for the record

USAGE
    assign_backbone.py --ac OMY_tmp.ac --out OMY_named.ac --mc OMY.mc \
        [--ncaa OMY] [--sidechain "CG:C HB2:H ..."] [--map-out OMY_rename.txt]
"""

import argparse
import re
import sys
from collections import defaultdict

# Cap atoms KEEP their original antechamber names (C1, C2, O1, H1 ...) and
# only have their residue label set to ACE or NME.
#
# They must not be renamed to the library names (CH3, C, O, N, H ...), because
# prepgen matches OMIT_NAME by atom name across the whole file: an
# "OMIT_NAME C" would omit the residue's own backbone carbonyl as well as the
# acetyl one, and "CH3" would be ambiguous between the two caps. The original
# names are globally unique, which is why the hand-written .mc files worked.
#
# resp_constraints.py therefore identifies cap atoms by residue label and
# works out each one's ROLE from connectivity, rather than looking the name up
# in the library.

ELEMENT_BY_TYPE = {"c": "C", "n": "N", "o": "O", "h": "H", "s": "S",
                   "p": "P", "f": "F", "i": "I"}
TWO_LETTER = {"si": "Si", "br": "Br", "cl": "Cl"}


def die(msg):
    print(f"ERROR: {msg}", file=sys.stderr)
    sys.exit(1)


def element_of(atom_type):
    t = atom_type.lower()
    for pref, el in TWO_LETTER.items():
        if t.startswith(pref):
            return el
    return ELEMENT_BY_TYPE.get(t[0], t[0].upper())


def parse_ac(path):
    atoms, bonds = [], []
    for line in open(path):
        if line.startswith("ATOM"):
            p = line.split()
            atoms.append({"idx": int(p[1]), "name": p[2], "res": p[3],
                          "type": p[-1], "line": line.rstrip("\n")})
        elif line.startswith("BOND"):
            p = line.split()
            bonds.append((int(p[2]), int(p[3])))
    if not atoms:
        die(f"no ATOM records in {path}")
    if not bonds:
        die(f"no BOND records in {path}; connectivity is required")
    for a in atoms:
        a["el"] = element_of(a["type"])
    return atoms, bonds


def find_caps(atoms, adj):
    by = {a["idx"]: a for a in atoms}

    def nbrs(i, el=None, heavy=None):
        out = []
        for j in adj[i]:
            if el and by[j]["el"] != el:
                continue
            if heavy is True and by[j]["el"] == "H":
                continue
            out.append(j)
        return out

    ace = nme = None
    for a in atoms:
        if a["el"] != "C":
            continue
        i = a["idx"]
        hs = nbrs(i, el="H")
        heavies = nbrs(i, heavy=True)
        if len(hs) != 3 or len(heavies) != 1:
            continue
        anchor = heavies[0]
        if by[anchor]["el"] == "C":
            term_o = [j for j in nbrs(anchor, el="O")
                      if len(nbrs(j, heavy=True)) == 1]
            amide_n = nbrs(anchor, el="N")
            if term_o and amide_n:
                if ace:
                    die("two acetyl-like caps found; cannot tell them apart")
                ace = {"CH3": i, "H": sorted(hs), "C": anchor,
                       "O": term_o[0], "N": amide_n[0]}
        elif by[anchor]["el"] == "N":
            if nme:
                die("two N-methylamide-like caps found")
            nh = nbrs(anchor, el="H")
            if not nh:
                die("the N-methylamide nitrogen carries no hydrogen")
            nme = {"CH3": i, "H": sorted(hs), "N": anchor, "NH": nh[0]}

    if not ace:
        die("no ACE cap found. Expected a CH3 bonded to a C(=O) that also "
            "carries an amide N.")
    if not nme:
        die("no NME cap found. Expected a CH3 bonded to an amide N.")
    return ace, nme


def find_backbone(atoms, adj, ace, nme):
    by = {a["idx"]: a for a in atoms}
    cap_idx = ({ace["CH3"], ace["C"], ace["O"]} | set(ace["H"])
               | {nme["CH3"], nme["N"], nme["NH"]} | set(nme["H"]))
    res_idx = {a["idx"] for a in atoms if a["idx"] not in cap_idx}

    n = ace["N"]
    if n not in res_idx:
        die("the ACE amide nitrogen was classified as a cap atom")

    hs = [j for j in adj[n] if by[j]["el"] == "H" and j in res_idx]
    if len(hs) != 1:
        die(f"expected one H on the backbone N, found {len(hs)}")

    cas = [j for j in adj[n] if by[j]["el"] == "C" and j in res_idx]
    if len(cas) != 1:
        die(f"expected one residue C bonded to N (CA), found {len(cas)}")
    ca = cas[0]

    cs = [j for j in adj[nme["N"]] if by[j]["el"] == "C" and j in res_idx]
    if len(cs) != 1:
        die(f"expected one residue C bonded to the NME N, found {len(cs)}")
    c = cs[0]

    os_ = [j for j in adj[c] if by[j]["el"] == "O"]
    if len(os_) != 1:
        die(f"expected one O on the backbone carbonyl, found {len(os_)}")

    rest = [j for j in adj[ca] if j not in (n, c)]
    ha = [j for j in rest if by[j]["el"] == "H"]
    cb = [j for j in rest if by[j]["el"] != "H"]
    if len(ha) != 1:
        die(f"expected one HA on CA, found {len(ha)} -- is this an "
            "alpha-amino acid?")
    if len(cb) != 1:
        die(f"expected one CB on CA, found {len(cb)}")

    return {"N": n, "H": hs[0], "CA": ca, "HA": ha[0],
            "C": c, "O": os_[0], "CB": cb[0]}, res_idx


def sidechain_order(adj, by, res_idx, cb, skip_idx):
    """Breadth-first from CB so the config list is consumed deterministically."""
    seen, order, frontier = {cb}, [], [cb]
    while frontier:
        nxt = []
        for i in sorted(frontier):
            for j in sorted(adj[i]):
                if j in res_idx and j not in seen:
                    seen.add(j)
                    if j not in skip_idx:
                        order.append(by[j])
                    nxt.append(j)
        frontier = nxt
    return order


def rewrite(line, name=None, res=None):
    """.ac columns: atom name at 13-16, residue name at 17-19 (0-based)."""
    out = line
    if name is not None:
        out = out[:13] + f"{name:<4s}" + out[17:]
    if res is not None:
        out = out[:17] + f"{res:<3s}" + out[20:]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ac", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--mc", required=True)
    ap.add_argument("--ncaa", default=None,
                    help="residue code for the central residue; defaults to "
                         "the stem of --mc")
    ap.add_argument("--sidechain", default="")
    ap.add_argument("--map-out", default=None)
    args = ap.parse_args()

    ncaa = args.ncaa or args.mc.rsplit("/", 1)[-1].rsplit(".", 1)[0]

    atoms, bonds = parse_ac(args.ac)
    by = {a["idx"]: a for a in atoms}
    adj = defaultdict(set)
    for i, j in bonds:
        adj[i].add(j)
        adj[j].add(i)

    print(f"=== assign_backbone.py -- {args.ac} ===")
    print(f"  {len(atoms)} atoms, {len(bonds)} bonds, residue code {ncaa}")
    print(f"  residue names in the input: "
          f"{sorted({a['res'] for a in atoms})}  <- ignored; caps are found "
          "by connectivity")

    ace, nme = find_caps(atoms, adj)
    bb, res_idx = find_backbone(atoms, adj, ace, nme)

    # --- build the rename plan -------------------------------------------
    plan = {}          # idx -> (residue name, atom name)
    # caps: residue label only, names untouched
    for j in [ace["CH3"], ace["C"], ace["O"]] + list(ace["H"]):
        plan[j] = ("ACE", by[j]["name"])
    for j in [nme["N"], nme["NH"], nme["CH3"]] + list(nme["H"]):
        plan[j] = ("NME", by[j]["name"])
    # backbone: standard names
    for std, idx in bb.items():
        plan[idx] = (ncaa, std)

    print("\n  caps found by connectivity (names kept, residue label set):")
    roles = {ace["CH3"]: "CH3", ace["C"]: "C", ace["O"]: "O",
             nme["N"]: "N", nme["NH"]: "H", nme["CH3"]: "CH3"}
    for j in ace["H"] + nme["H"]:
        roles[j] = "HH3"
    for j in sorted(k for k, v in plan.items() if v[0] in ("ACE", "NME")):
        print(f"    {by[j]['name']:<5s} {plan[j][0]}  role={roles[j]}")
    print("\n  backbone found by connectivity:")
    for std in ("N", "H", "CA", "HA", "C", "O", "CB"):
        print(f"    {by[bb[std]]['name']:<5s} -> {std}")

    # --- side chain -------------------------------------------------------
    chain = sidechain_order(adj, by, res_idx, bb["CB"], set(bb.values()))

    def template():
        print("\n  side-chain atoms, breadth-first from CB:")
        for k, a in enumerate(chain, 1):
            print(f"    {k:3d}  {a['name']:<5s} {a['el']:<2s} type={a['type']}")
        print("\n  Paste this into SIDECHAIN_RENAME, replacing each XX and "
              "keeping the elements:\n")
        print('  SIDECHAIN_RENAME="'
              + " ".join(f"XX:{a['el']}" for a in chain) + '"')

    raw = args.sidechain.split()
    if not raw:
        template()
    else:
        entries = []
        for tok in raw:
            if ":" not in tok:
                die(f"entry '{tok}' must be NAME:ELEMENT, e.g. CG:C")
            nm, el = tok.split(":", 1)
            if nm in ("CB",) or nm in bb:
                die(f"do not list backbone atom {nm}; it is assigned from "
                    "connectivity")
            entries.append((nm, el))
        if len(entries) != len(chain):
            print(f"\nERROR: {len(entries)} names given, {len(chain)} "
                  "side-chain atoms found.", file=sys.stderr)
            template()
            die("fix SIDECHAIN_RENAME and rerun")
        bad = [(k + 1, nm, el, a["name"], a["el"])
               for k, ((nm, el), a) in enumerate(zip(entries, chain))
               if el != a["el"]]
        if bad:
            print("\nERROR: element mismatch -- the list is out of order.",
                  file=sys.stderr)
            for pos, nm, el, an, ae in bad:
                print(f"  position {pos}: config says {nm}:{el}, atom {an} "
                      f"is {ae}", file=sys.stderr)
            template()
            die("reorder SIDECHAIN_RENAME to match")
        print("\n  side chain (elements verified):")
        for a, (nm, el) in zip(chain, entries):
            plan[a["idx"]] = (ncaa, nm)
            print(f"    {a['name']:<5s} -> {nm:<5s} ({a['el']}, {a['type']})")

    # --- no duplicate names within a residue ------------------------------
    per_res = defaultdict(list)
    for idx, (res, nm) in plan.items():
        per_res[res].append(nm)
    for res, names in per_res.items():
        dupes = {x for x in names if names.count(x) > 1}
        if dupes:
            die(f"duplicate atom names in {res}: {sorted(dupes)}")

    # --- write the renamed .ac -------------------------------------------
    unassigned = [by[i]["name"] for i in res_idx if i not in plan]
    with open(args.out, "w") as fh:
        for line in open(args.ac):
            if line.startswith("ATOM"):
                idx = int(line.split()[1])
                if idx in plan:
                    res, nm = plan[idx]
                    line = rewrite(line.rstrip("\n"), name=nm, res=res) + "\n"
                else:
                    line = rewrite(line.rstrip("\n"), res=ncaa) + "\n"
            fh.write(line)
    print(f"\nwrote {args.out}")
    if unassigned:
        print(f"  note: {len(unassigned)} side-chain atom(s) keep their "
              f"original names for now: {', '.join(unassigned[:8])}"
              + (" ..." if len(unassigned) > 8 else ""))

    # --- .mc --------------------------------------------------------------
    cap_new = [plan[j][1] for j in sorted(k for k, v in plan.items()
                                          if v[0] in ("ACE", "NME"))]
    with open(args.mc, "w") as fh:
        fh.write("HEAD_NAME N\n")
        fh.write("TAIL_NAME C\n")
        fh.write("MAIN_CHAIN CA\n")
        for nm in cap_new:
            fh.write(f"OMIT_NAME {nm}\n")
        fh.write("PRE_HEAD_TYPE C\n")
        fh.write("POST_TAIL_TYPE N\n")
        fh.write("CHARGE 0.0\n")
    print(f"wrote {args.mc} ({len(cap_new)} cap atoms omitted)")

    if args.map_out:
        with open(args.map_out, "w") as fh:
            for idx in sorted(plan):
                fh.write(f"{by[idx]['name']}\t{plan[idx][1]}\t{plan[idx][0]}\n")
        print(f"wrote {args.map_out}")


if __name__ == "__main__":
    main()
PYEOF_ASSIGN
cat > resp_constraints.py <<'PYEOF_CONSTR'
#!/usr/bin/env python3
"""
resp_constraints.py -- build constrained two-stage RESP inputs for an ncAA.

WHAT WENT WRONG BEFORE
----------------------
The previous fix_resp_constraints.py had three failures that all printed
success:

  1. Its atom-line regex expected four integers per line. The atom block of
     ANTECHAMBER_RESP*.IN is two (NAT IVARY, format 2I5), so it matched
     nothing and wrote an unmodified copy of the file.
  2. It reported "N atoms flagged as constrained" counted from the .ac file,
     not from substitutions actually performed -- so the number looked right
     whatever happened.
  3. Nothing set iqopt = 2 in the &cntrl namelist. Without it `resp` ignores
     the -q file completely, so even a correctly flagged input would have
     fitted every charge freely.

WHAT THIS DOES
--------------
Writes resp.qin plus stage-1 and stage-2 constrained inputs, freezing:
  * all ACE and NME cap atoms, to their ff19SB library values
  * optionally the ncAA backbone (N, H, CA, HA, C, O), to ff19SB ALA values

Freezing the backbone is what makes residues interchangeable: every ncAA then
presents an identical electrostatic backbone to the rest of the protein, and
the side chain absorbs the remainder. The six ALA backbone charges sum to
+0.0016, so a neutral residue's side chain must fit to -0.0016 -- which
07_verify.py checks.

Every substitution is counted and cross-checked against the expected count.
A mismatch aborts; it does not warn.

IVARY semantics in a RESP atom block:
     0  -> charge fitted freely
   < 0  -> charge frozen at its value in the -q file
     n  -> charge forced equal to that of atom n (equivalencing)

The frozen sentinel is written as -99, which is what antechamber itself emits
in ANTECHAMBER_RESP2.IN. The RESP documentation describes -1, and resp appears
to treat any negative value as frozen, but -99 is the value empirically known
to work in this AmberTools installation -- so that is the one used rather than
the one in the manual. Override with --frozen-flag if your build differs.

Stage 2 carries the equivalence groups that make chemically identical methyl
and methylene hydrogens share a charge. Running stage 1 alone is why 4BF's
tert-butyl came out with nine different hydrogen charges.

USAGE
    resp_constraints.py --ncaa OMY --ac OMY_tmp.ac \
        [--resp1 ANTECHAMBER_RESP1.IN] [--resp2 ANTECHAMBER_RESP2.IN] \
        [--no-freeze-backbone] [--leaprc leaprc.protein.ff19SB]
"""

import argparse
import os
import re
import subprocess
import sys
from collections import defaultdict

CAP_RESIDUES = {"ACE", "NME", "NHE"}

# ff19SB / ff14SB ALA backbone charges. Sum = +0.0016, so the side chain of a
# neutral residue must fit to -0.0016 (ALA's own CB + 3 HB do exactly that).
ALA_BACKBONE = {
    "N": -0.4157,
    "H": 0.2719,
    "CA": 0.0337,
    "HA": 0.0823,
    "C": 0.5973,
    "O": -0.5679,
}
ALA_BACKBONE_SUM = round(sum(ALA_BACKBONE.values()), 4)


def element_from_type(atom_type):
    """Element from an atom TYPE string, for AMBER, GAFF and Sybyl alike.

    tleap's savemol2 writes AMBER types (HC, CT, H1, C, O, N), not Sybyl ones,
    whatever the sybyl flag suggests. Capitalising those gives "Hc" and "Ct",
    which match no element -- so the type is decoded here instead: strip any
    Sybyl ".3" suffix, check the two-letter elements, then take the first
    character. HC -> H, CT -> C, H1 -> H, C.3 -> C, os -> O, ca -> C.
    """
    tt = atom_type.split(".")[0].strip().lower()
    if not tt:
        return ""
    for pref, el in (("si", "Si"), ("cl", "Cl"), ("br", "Br")):
        if tt.startswith(pref):
            return el
    return {"c": "C", "n": "N", "o": "O", "h": "H", "s": "S", "p": "P",
            "f": "F", "i": "I"}.get(tt[0], tt[0].upper())


def die(msg):
    print(f"ERROR: {msg}", file=sys.stderr)
    sys.exit(1)


def roles_from_graph(atoms, bonds, caps=CAP_RESIDUES):
    """Work out each cap atom's ROLE from connectivity alone.

    Used on BOTH sides -- the molecule being fitted and the tleap reference --
    because neither side's atom names can be trusted. The molecule keeps its
    antechamber names (C1, C2, O1 ...) since prepgen matches OMIT_NAME by
    name and library names would collide with the residue's own backbone. And
    the library itself does not use the names one might guess: in this ff19SB
    installation the ACE hydrogens are H1/H2/H3, not HH31/HH32/HH33, and
    NME's methyl carbon is called C, not CH3.

    Roles: CH3 (carbon bearing three hydrogens), HH3 (those hydrogens),
           C (a carbonyl carbon), O (its oxygen), N, H (the hydrogen on N).

    atoms: dicts with idx, name, res, el.  Returns {idx: role}.
    """
    by = {a["idx"]: a for a in atoms}
    adj = defaultdict(set)
    for i, j in bonds:
        adj[i].add(j)
        adj[j].add(i)

    out = {}
    for cap in caps:
        members = [a["idx"] for a in atoms if a["res"] == cap]
        if not members:
            continue
        mset = set(members)
        for i in members:
            el = by[i]["el"]
            hs = [j for j in adj[i] if j in by and by[j]["el"] == "H"]
            if el == "C" and len(hs) == 3:
                out[i] = "CH3"
                for j in hs:
                    out[j] = "HH3"
            elif el == "C" and any(j in by and by[j]["el"] == "O"
                                   for j in adj[i]):
                out[i] = "C"
            elif el == "O":
                out[i] = "O"
            elif el == "N":
                out[i] = "N"
                for j in adj[i]:
                    if j in mset and by[j]["el"] == "H":
                        out[j] = "H"
        missing = [by[i]["name"] for i in members if i not in out]
        if missing:
            die(f"could not assign a role to {cap} atom(s) {missing}")
    return out


# ---------------------------------------------------------------------------
# Cap charges, read from the user's own ff19SB installation rather than
# hardcoded, so they track whatever AmberTools version is loaded.
# ---------------------------------------------------------------------------
def cap_charges_from_ff(leaprc):
    """Build {cap: {role: charge}} from a tleap-built ACE-ALA-NME.

    Two routes. Connectivity first, as for the molecule itself. But tleap's
    savemol2 layout is not something to rely on sight unseen, so if that
    fails there is a fallback that needs no bonds at all, using the fixed
    composition of the two caps:

        ACE  2 C, 3 H, 1 O   NME  1 N, 1 C, 4 H

    In ACE the carbonyl carbon is strongly positive and the methyl carbon
    negative in every AMBER protein library, which separates them without
    ambiguity; the three hydrogens are equivalent. In NME there is no
    carbonyl, so the single carbon is the methyl, and of the four hydrogens
    three share a charge (the methyl) and one differs (the amide H).

    Both routes are checked by requiring each cap to sum to zero.
    """
    tleap_in = (
        f"source {leaprc}\n"
        "ref = sequence { ACE ALA NME }\n"
        "savemol2 ref _ref_cap.mol2 1\n"
        "quit\n"
    )
    with open("_tleap_cap.in", "w") as fh:
        fh.write(tleap_in)

    res = subprocess.run(
        ["tleap", "-f", "_tleap_cap.in"], capture_output=True, text=True
    )
    if not os.path.exists("_ref_cap.mol2"):
        print(res.stdout, file=sys.stderr)
        print(res.stderr, file=sys.stderr)
        die("tleap could not build ACE-ALA-NME; is the leaprc available?")

    atoms, bonds, q, sec = [], [], {}, None
    with open("_ref_cap.mol2") as fh:
        for line in fh:
            if line.startswith("@<TRIPOS>"):
                sec = line.strip().split(">")[-1].strip()
                continue
            p = line.split()
            if sec == "ATOM" and len(p) >= 9:
                idx = int(p[0])
                atoms.append({"idx": idx, "name": p[1],
                              "res": re.sub(r"\d+$", "", p[7]),
                              "el": element_from_type(p[5])})
                q[idx] = float(p[8])
            elif sec == "BOND" and len(p) >= 3:
                try:
                    bonds.append((int(p[1]), int(p[2])))
                except ValueError:
                    pass

    if not atoms:
        die("could not parse atoms from the tleap reference mol2")

    print(f"  reference: {len(atoms)} atoms, {len(bonds)} bonds")
    for cap in ("ACE", "NME"):
        members = [a for a in atoms if a["res"] == cap]
        desc = "  ".join(f"{a['name']}({a['el']},{q[a['idx']]:+.4f})"
                         for a in members)
        print(f"    {cap}: {desc}")

    charges = {"ACE": {}, "NME": {}, "NHE": {}}

    # --- route 1: connectivity -------------------------------------------
    used = "connectivity"
    ok = bool(bonds)
    if ok:
        try:
            roles = roles_from_graph(atoms, bonds, caps=("ACE", "NME"))
        except SystemExit:
            ok = False
        else:
            for a in atoms:
                if a["res"] in ("ACE", "NME") and a["idx"] in roles:
                    charges[a["res"]][roles[a["idx"]]] = q[a["idx"]]
            ok = bool(charges["ACE"]) and bool(charges["NME"])

    # --- route 2: composition, no bonds needed ---------------------------
    if not ok:
        used = "composition (no usable bonds in the reference mol2)"
        charges = {"ACE": {}, "NME": {}, "NHE": {}}

        ace = [a for a in atoms if a["res"] == "ACE"]
        cs = [a for a in ace if a["el"] == "C"]
        hs = [a for a in ace if a["el"] == "H"]
        os_ = [a for a in ace if a["el"] == "O"]
        if len(cs) != 2 or len(hs) != 3 or len(os_) != 1:
            die(f"ACE has {len(cs)} C, {len(hs)} H, {len(os_)} O; "
                "expected 2, 3, 1")
        pos = [a for a in cs if q[a["idx"]] > 0.3]
        neg = [a for a in cs if q[a["idx"]] < 0.0]
        if len(pos) != 1 or len(neg) != 1:
            die("could not tell the ACE carbonyl carbon from the methyl "
                f"carbon by charge: {[q[a['idx']] for a in cs]}")
        charges["ACE"]["C"] = q[pos[0]["idx"]]
        charges["ACE"]["CH3"] = q[neg[0]["idx"]]
        charges["ACE"]["O"] = q[os_[0]["idx"]]
        hq = {round(q[a["idx"]], 6) for a in hs}
        if len(hq) != 1:
            die(f"the three ACE hydrogens differ in charge: {sorted(hq)}")
        charges["ACE"]["HH3"] = hq.pop()

        nme = [a for a in atoms if a["res"] == "NME"]
        ns = [a for a in nme if a["el"] == "N"]
        cs = [a for a in nme if a["el"] == "C"]
        hs = [a for a in nme if a["el"] == "H"]
        if len(ns) != 1 or len(cs) != 1 or len(hs) != 4:
            die(f"NME has {len(ns)} N, {len(cs)} C, {len(hs)} H; "
                "expected 1, 1, 4")
        charges["NME"]["N"] = q[ns[0]["idx"]]
        charges["NME"]["CH3"] = q[cs[0]["idx"]]
        counts = {}
        for a in hs:
            counts.setdefault(round(q[a["idx"]], 6), []).append(a)
        triple = [v for v in counts.values() if len(v) == 3]
        single = [v for v in counts.values() if len(v) == 1]
        if len(triple) != 1 or len(single) != 1:
            die("could not separate the NME methyl hydrogens from the amide "
                f"hydrogen by charge: {sorted(counts)}")
        charges["NME"]["HH3"] = q[triple[0][0]["idx"]]
        charges["NME"]["H"] = q[single[0][0]["idx"]]

    for r, v in charges["NME"].items():
        charges["NHE"][r] = v

    print(f"  roles assigned by: {used}")
    for cap in ("ACE", "NME"):
        if not charges[cap]:
            die(f"no {cap} roles resolved")
        mult = {"HH3": 3}
        total = sum(v * mult.get(r, 1) for r, v in charges[cap].items())
        detail = "  ".join(f"{r}={v:+.4f}"
                           for r, v in sorted(charges[cap].items()))
        print(f"    {cap}: {detail}")
        print(f"          sum over atoms = {total:+.4f}")
        if abs(total) > 1e-3:
            die(f"{cap} charges sum to {total:+.4f}, expected 0.0000 -- the "
                "roles are mismapped, do not proceed")
    return charges


# ---------------------------------------------------------------------------
# .ac parsing
# ---------------------------------------------------------------------------
def parse_ac(path):
    atoms, bonds = [], []
    with open(path) as fh:
        for line in fh:
            if line.startswith("ATOM"):
                p = line.split()
                atoms.append({"idx": int(p[1]), "name": p[2], "res": p[3],
                              "type": p[-1]})
            elif line.startswith("BOND"):
                p = line.split()
                bonds.append((int(p[2]), int(p[3])))
    if not atoms:
        die(f"no ATOM records in {path}")
    if not bonds:
        die(f"no BOND records in {path}; cap roles are derived from "
            "connectivity, so bonds are required")
    for a in atoms:
        a["el"] = element_from_type(a["type"])
    return atoms, bonds


def classify(atoms, freeze_backbone):
    """Split the molecule into cap atoms and residue atoms by residue label.

    The labels were written by assign_backbone.py, which derived them from
    connectivity -- the Gaussian log carries no residue information, so the
    labels in the original PDB do not survive to here.
    """
    caps = [a for a in atoms if a["res"] in CAP_RESIDUES]
    residue = [a for a in atoms if a["res"] not in CAP_RESIDUES]
    if not caps:
        die("no ACE/NME cap atoms found. Run assign_backbone.py on the .ac "
            "first -- it is what writes the residue labels.")
    if not residue:
        die("every atom belongs to a cap; nothing left to fit")
    return {}, caps, residue


# ---------------------------------------------------------------------------
# resp.qin -- 8 values per line, Fortran 8F10.6
# ---------------------------------------------------------------------------
def write_qin(atoms, frozen, path="resp.qin"):
    with open(path, "w") as fh:
        for i, a in enumerate(atoms):
            fh.write(f"{frozen.get(a['idx'], 0.0):10.6f}")
            if (i + 1) % 8 == 0:
                fh.write("\n")
        if len(atoms) % 8 != 0:
            fh.write("\n")
    print(f"  wrote {path}: {len(atoms)} values, {len(frozen)} non-zero (frozen)")


# ---------------------------------------------------------------------------
# RESP input rewriting
# ---------------------------------------------------------------------------
ATOM_LINE = re.compile(r"^\s*(\d+)\s+(-?\d+)\s*$")


def locate_atom_block(lines, natoms):
    """
    Find the atom block. Structure of ANTECHAMBER_RESP*.IN:

        <title>
         &cntrl ... &end
            1.0                  <- weight
        <title>
            <charge>  <natoms>   <- control line
            6    0               <- natoms lines of (NAT, IVARY)
            ...

    Returns (start_index, control_line_index). Located by finding a control
    line whose second field equals natoms and which is followed by exactly
    natoms parseable two-integer lines -- not by line number, which varies.
    """
    for i, line in enumerate(lines):
        p = line.split()
        if len(p) == 2:
            try:
                declared = int(p[1])
            except ValueError:
                continue
            if declared != natoms:
                continue
            block = lines[i + 1: i + 1 + natoms]
            if len(block) == natoms and all(ATOM_LINE.match(b) for b in block):
                return i + 1, i
    die(
        f"could not locate an atom block of {natoms} atoms.\n"
        "  Inspect the file: head -25 ANTECHAMBER_RESP1.IN\n"
        "  If its layout differs from (NAT IVARY) pairs, this parser needs "
        "updating -- do not work around it by skipping constraints."
    )


def set_iqopt(lines):
    """Force iqopt = 2 so that resp reads the -q file. Without this the
    whole constraint scheme is inert."""
    out, done = [], False
    for line in lines:
        if re.match(r"^\s*iqopt\s*=", line):
            out.append(" iqopt = 2,\n")
            done = True
        else:
            out.append(line)
    if not done:
        # insert just after the &cntrl line
        for i, line in enumerate(out):
            if "&cntrl" in line:
                out.insert(i + 1, " iqopt = 2,\n")
                done = True
                break
    if not done:
        die("no &cntrl namelist found; cannot set iqopt=2")
    return out


def propagate_equivalences(src, frozen, natoms):
    """Extend the frozen set along equivalence pointers.

    If atom j carries IVARY = i and atom i is frozen, then j must be frozen
    too -- otherwise resp is asked to make a fitted charge equal to a fixed
    one, which is at best redundant and at worst inconsistent. Resolved
    transitively, since pointers can chain.

    Returns (added, conflicts). A conflict is an atom we are freezing that
    points at an atom we are NOT freezing: there the explicit freeze wins and
    the pointer is overwritten, which is worth reporting rather than doing
    silently.
    """
    with open(src) as fh:
        lines = fh.readlines()
    start, _ = locate_atom_block(lines, natoms)

    pointer = {}
    for n in range(natoms):
        m = ATOM_LINE.match(lines[start + n])
        ivary = int(m.group(2))
        if ivary > 0:
            pointer[n + 1] = ivary

    added = {}
    changed = True
    while changed:
        changed = False
        for j, i in pointer.items():
            if j not in frozen and j not in added:
                target = i
                seen = set()
                while target in pointer and target not in seen:
                    seen.add(target)
                    target = pointer[target]
                src_q = frozen.get(target, added.get(target))
                if src_q is not None:
                    added[j] = src_q
                    changed = True

    conflicts = [j for j in pointer
                 if j in frozen and pointer[j] not in frozen
                 and pointer[j] not in added]
    return added, conflicts


def apply_constraints(src, dst, frozen_idx, natoms, stage, frozen_flag):
    with open(src) as fh:
        lines = fh.readlines()

    lines = set_iqopt(lines)
    start, _ = locate_atom_block(lines, natoms)

    changed = 0          # lines we rewrote
    already = 0          # lines antechamber had already frozen
    verified = 0         # frozen atoms carrying a negative IVARY when done
    preserved_equiv = 0  # equivalence pointers left untouched

    for n in range(natoms):
        li = start + n
        m = ATOM_LINE.match(lines[li])
        nat, ivary = int(m.group(1)), int(m.group(2))
        atom_idx = n + 1

        if atom_idx in frozen_idx:
            if ivary < 0:
                already += 1
            else:
                lines[li] = f"{nat:5d}{frozen_flag:5d}\n"
                changed += 1
            verified += 1
        elif ivary > 0:
            # an equivalence pointer written by antechamber -- leave it alone,
            # this is what shares charge between identical methyl hydrogens
            preserved_equiv += 1

    with open(dst, "w") as fh:
        fh.writelines(lines)

    expected = len(frozen_idx)
    print(f"  stage {stage}: {dst}")
    print(f"    frozen atoms requested   : {expected}")
    print(f"    already frozen by antechamber: {already}")
    print(f"    IVARY rewritten to {frozen_flag:<4d} : {changed}")
    print(f"    now frozen (verified)    : {verified}")
    print(f"    equivalence pointers kept: {preserved_equiv}")

    # Stage 2 inputs legitimately arrive with many atoms already at -1, since
    # that stage only refits the equivalenced hydrogens. So the test is on the
    # verified total, not on how many lines we had to touch.
    if verified != expected:
        die(
            f"stage {stage}: {verified} of {expected} requested atoms are "
            "frozen in the written file. The constraint scheme is not being "
            "applied -- do not proceed to resp."
        )
    return changed


# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ncaa", required=True)
    ap.add_argument("--ac", required=True)
    ap.add_argument("--resp1", default="ANTECHAMBER_RESP1.IN")
    ap.add_argument("--resp2", default="ANTECHAMBER_RESP2.IN")
    ap.add_argument("--leaprc", default="leaprc.protein.ff19SB")
    ap.add_argument(
        "--frozen-flag", type=int, default=-99,
        help="IVARY sentinel for a frozen charge. Default -99, which is what "
             "antechamber emits in ANTECHAMBER_RESP2.IN. The manual says -1; "
             "resp appears to accept any negative value.",
    )
    ap.add_argument(
        "--no-freeze-backbone",
        action="store_true",
        help="fit the ncAA backbone freely (NOT recommended: breaks uniformity "
             "between residues)",
    )
    args = ap.parse_args()

    for f in (args.ac, args.resp1):
        if not os.path.exists(f):
            die(f"{f} not found")
    if not os.path.exists(args.resp2):
        die(
            f"{args.resp2} not found. antechamber -c resp should emit both "
            "stage files; without stage 2 no equivalencing is applied and "
            "methyl hydrogens get different charges."
        )

    print(f"=== resp_constraints.py -- {args.ncaa} ===")
    atoms, bonds = parse_ac(args.ac)
    natoms = len(atoms)
    print(f"  {natoms} atoms in {args.ac}")

    print("\n[1/5] cap charges from the force field")
    caps = cap_charges_from_ff(args.leaprc)

    print("\n[2/5] selecting atoms to freeze")
    frozen, cap_atoms, residue_atoms = classify(
        atoms, not args.no_freeze_backbone
    )

    roles = roles_from_graph(atoms, bonds)
    by = {a["idx"]: a for a in atoms}
    for a in cap_atoms:
        role = roles.get(a["idx"])
        table = caps.get(a["res"], {})
        if role is None or role not in table:
            die(f"cap atom '{a['name']}' of {a['res']} resolved to role "
                f"'{role}', which is not in the library ({sorted(table)}).")
        frozen[a["idx"]] = table[role]
    print(f"  cap atoms frozen: {len(cap_atoms)}")
    for a in cap_atoms:
        print(f"    {a['name']:<5s} {a['res']}  role={roles[a['idx']]:<4s} "
              f"q={frozen[a['idx']]:+.4f}")

    if not args.no_freeze_backbone:
        found = {}
        for a in residue_atoms:
            if a["name"] in ALA_BACKBONE:
                frozen[a["idx"]] = ALA_BACKBONE[a["name"]]
                found[a["name"]] = a["idx"]
        missing = sorted(set(ALA_BACKBONE) - set(found))
        if missing:
            die(
                "backbone atoms not found by name in the .ac: "
                f"{', '.join(missing)}.\n"
                "  Run bin/assign_backbone.py first so backbone atoms carry "
                "their standard names (N, H, CA, HA, C, O) before RESP."
            )
        print(f"  backbone atoms frozen: {len(found)} "
              f"(sum {ALA_BACKBONE_SUM:+.4f}; side chain must fit to "
              f"{-ALA_BACKBONE_SUM:+.4f})")
    else:
        print("  backbone NOT frozen (--no-freeze-backbone)")

    print("\n[3/5] propagating along equivalence pointers")
    for stage_src in (args.resp1, args.resp2):
        added, conflicts = propagate_equivalences(stage_src, frozen, natoms)
        if added:
            for j, q in sorted(added.items()):
                nm = next((a["name"] for a in atoms if a["idx"] == j), f"#{j}")
                print(f"  atom {j} ({nm}) is equivalenced to a frozen atom "
                      f"-> freezing at {q:+.4f}")
            frozen.update(added)
        if conflicts:
            for j in sorted(conflicts):
                nm = next((a["name"] for a in atoms if a["idx"] == j), f"#{j}")
                print(f"  NOTE atom {j} ({nm}) was equivalenced to an unfrozen "
                      "atom; the explicit freeze overrides that pointer")
    print(f"  frozen set now {len(frozen)} atoms")

    print("\n[4/5] writing resp.qin")
    write_qin(atoms, frozen, "resp.qin")

    print("\n[5/5] writing constrained stage inputs")
    frozen_idx = set(frozen)
    apply_constraints(args.resp1, "resp1_constrained.in", frozen_idx, natoms,
                      1, args.frozen_flag)
    apply_constraints(args.resp2, "resp2_constrained.in", frozen_idx, natoms,
                      2, args.frozen_flag)

    print("\n=== done ===")
    print("Stage 1: resp -O -i resp1_constrained.in -o resp1.out -p resp1.pch \\")
    print("              -t resp1.chg -q resp.qin  -e " + f"{args.ncaa}_esp.dat")
    print("Stage 2: resp -O -i resp2_constrained.in -o resp2.out -p resp2.pch \\")
    print("              -t resp2.chg -q resp1.chg -e " + f"{args.ncaa}_esp.dat")


if __name__ == "__main__":
    main()
PYEOF_CONSTR
chmod +x assign_backbone.py resp_constraints.py
echo "helpers written: assign_backbone.py resp_constraints.py"
echo

# --- [1/6] espgen -------------------------------------------------------
echo "[1/6] espgen -- extract the potential into the format resp reads"
PTS=$(grep -c "ESP Fit Center" "${ESPLOG}" || true)
echo "      ${PTS} ESP points in ${ESPLOG}"
if [ "${PTS}" -ge "${PTS_LIMIT}" ]; then
    echo "ERROR: ${PTS} points is at or over resp's 5-digit limit (${PTS_LIMIT})." >&2
    echo "  Re-run stage 03 with a coarser grid before fitting charges." >&2
    exit 1
fi
espgen -i "${ESPLOG}" -o "${ESPDAT}"
if [ ! -s "${ESPDAT}" ]; then
    echo "ERROR: ${ESPDAT} not created." >&2
    exit 1
fi
echo
echo "      ${ESPDAT}: $(head -1 "${ESPDAT}")  <- atoms and points as resp sees them"
echo

# --- [2/6] antechamber --------------------------------------------------
echo "[2/6] antechamber -- atom types and the two RESP templates"
antechamber -i "${ESPLOG}" -fi gout -o "${NCAA}_tmp.ac" -fo ac \
            -c resp -nc 0 -at gaff2 -bk "${NCAA}" -s 2 > antechamber_step1.log 2>&1
if [ ! -s "${NCAA}_tmp.ac" ]; then
    echo "ERROR: ${NCAA}_tmp.ac not created. See antechamber_step1.log" >&2
    tail -20 antechamber_step1.log >&2
    exit 1
fi
for f in ANTECHAMBER_RESP1.IN ANTECHAMBER_RESP2.IN; do
    if [ ! -s "${f}" ]; then
        echo "ERROR: ${f} not generated. Without stage 2 there is no" >&2
        echo "  equivalencing, which is what left 4BF with nine different" >&2
        echo "  tert-butyl hydrogen charges." >&2
        exit 1
    fi
done
NAT=$(grep -c "^ATOM" "${NCAA}_tmp.ac")
echo "      ${NCAA}_tmp.ac written (${NAT} atoms), both RESP templates present"
if [ "${NAT}" -ne "${NATOMS_EXPECTED}" ]; then
    echo "ERROR: expected ${NATOMS_EXPECTED} atoms, found ${NAT}" >&2
    exit 1
fi
echo
echo "      GAFF2 atom types assigned:"
awk '/^ATOM/ {print $NF}' "${NCAA}_tmp.ac" | sort | uniq -c | sort -rn \
    | awk '{printf "        %-6s %d\n", $2, $1}'
echo

# --- [3/6] naming -------------------------------------------------------
echo "[3/6] naming the backbone from connectivity"
python3 assign_backbone.py --ac "${NCAA}_tmp.ac" --out "${NCAA}_named.ac" \
        --mc "${NCAA}.mc" --ncaa "${NCAA}" \
        --sidechain "${SIDECHAIN_RENAME}" --map-out "${NCAA}_rename.txt"
RC=$?
if [ "${RC}" -ne 0 ] || [ ! -s "${NCAA}_named.ac" ]; then
    echo "ERROR: assign_backbone.py failed. If it printed a SIDECHAIN_RENAME" >&2
    echo "  template above, paste that into the settings block." >&2
    exit 1
fi
echo

# --- [4/6] constraints --------------------------------------------------
echo "[4/6] building the constrained RESP inputs"
python3 resp_constraints.py --ncaa "${NCAA}" --ac "${NCAA}_named.ac"
if [ ! -s resp.qin ] || [ ! -s resp1_constrained.in ] || [ ! -s resp2_constrained.in ]; then
    echo "ERROR: resp_constraints.py did not produce the expected files" >&2
    exit 1
fi
echo

# --- [5/6] the two RESP stages ------------------------------------------
echo "[5/6] RESP stage 1 (weak restraint)"
resp -O -i resp1_constrained.in -o resp1.out -p resp1.pch \
     -t resp1.chg -q resp.qin -e "${ESPDAT}" > resp1_run.log 2>&1
if [ ! -s resp1.chg ]; then
    echo "ERROR: stage 1 produced no charges. See resp1.out" >&2
    tail -25 resp1.out >&2 2>/dev/null
    exit 1
fi
echo "      RESP stage 2 (stronger restraint, equivalenced atoms tied)"
resp -O -i resp2_constrained.in -o resp2.out -p resp2.pch \
     -t resp2.chg -q resp1.chg -e "${ESPDAT}" > resp2_run.log 2>&1
if [ ! -s resp2.chg ]; then
    echo "ERROR: stage 2 produced no charges. See resp2.out" >&2
    tail -25 resp2.out >&2 2>/dev/null
    exit 1
fi
echo
for s in 1 2; do
    printf "      stage %s: %s\n" "${s}" \
        "$(grep -i "relative RMS" resp${s}.out | tail -1 | sed 's/^ *//')"
done
echo "      (OMY 11.5%, NAL 9.9%, 3MF 11.6%, 4BF 9.5->10.7%. Gaussian's"
echo "       unconstrained MK fit on BPA: RRMS 0.0662, the best of the set."
echo "       BPA has no side-chain methyl, so the stage1->stage2 jump should"
echo "       be SMALL -- stage 2 ties only the ring pairs and HB2/HB3.)"
echo

# --- [6/6] apply ---------------------------------------------------------
echo "[6/6] applying the stage-2 charges"
antechamber -i "${NCAA}_named.ac" -fi ac -o "${NCAA}.ac" -fo ac \
            -c rc -cf resp2.chg -nc 0 -s 2 > antechamber_step2.log 2>&1
if [ ! -s "${NCAA}.ac" ]; then
    echo "ERROR: ${NCAA}.ac not created. See antechamber_step2.log" >&2
    tail -20 antechamber_step2.log >&2
    exit 1
fi
echo
echo "    finished:  $(date)"
echo
echo "=== CHARGE FIT COMPLETE ==="

python3 - "${NCAA}.ac" "${EQUIV_PAIRS}" <<'PYEOF_CHECK'
import sys
# .ac is fixed-column: name at 13-17, residue at 18-20. A 4-character name
# leaves no space before the residue, which is what made 'HT114BF' one token
# and crashed this block for 4BF. Parse by column, never by split().
q={}; res={}
for line in open(sys.argv[1]):
    if not line.startswith("ATOM"): continue
    nm=line[13:17].strip(); rs=line[17:20].strip()
    q[nm]=float(line.split()[-2]); res[nm]=rs
ALA={"N":-0.4157,"H":0.2719,"CA":0.0337,"HA":0.0823,"C":0.5973,"O":-0.5679}
print("\nBackbone charges, which must be EXACTLY the ff19SB ALA values:")
print("    atom     fitted   reference")
bad=0
for a in ("N","CA","HA","C","O","H"):
    d=abs(q[a]-ALA[a]); bad += d>5e-5
    print(f"    {a:<6s} {q[a]:+8.4f}    {ALA[a]:+8.4f}{'   DIFFERS' if d>5e-5 else ''}")
net=sum(q.values())
print(f"\nNet charge: {net:+.6f}")
caps={n for n,r in res.items() if r in ("ACE","NME")}
side=sum(v for n,v in q.items() if n not in caps and n not in ALA)
print(f"\nSide-chain sum (must be -0.001600, the complement of the frozen backbone):")
print(f"    {side:+.6f}{'   DIFFERS' if abs(side+0.0016)>2e-4 else ''}")
print(f"\nEquivalenced pairs -- each must be bit-identical:")
for tok in sys.argv[2].split():
    a,b=tok.split(":")
    if a not in q or b not in q:
        print(f"    {a}/{b}: MISSING from the .ac"); bad+=1; continue
    same = q[a]==q[b]
    print(f"    {a:<4s} {q[a]:+.6f}   {b:<4s} {q[b]:+.6f}   "
          f"{'identical' if same else 'DIFFER by %.6f' % abs(q[a]-q[b])}")
    bad += 0 if same else 1
print(f"\n{'PROBLEM FOUND -- do not go on to stage 05' if bad else 'all checks passed'}")
PYEOF_CHECK

echo
echo "Next: bash ./05_prepgen.sh   (bash, not sbatch)"

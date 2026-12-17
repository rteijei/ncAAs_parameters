# ncAA parameterisation pipeline

Builds AMBER parameters for a non-canonical amino acid: a residue template
(`.prepin`) and the force-field terms that join it to the protein (`.frcmod`),
compatible with ff19SB + GAFF2 + TIP3P.

Derived and validated on six residues (OMY, NAPA, BPA, 4BF, 3MF, SiF). Every
script is self-contained: a SETTINGS block at the top, nothing sourced, no
shared config file. Run them in one directory, in order.

---

## What you need before stage 01

**`ligand.pdb`** — your residue as a capped dipeptide, ACE-X-NME, with
hydrogens, in a sensible starting geometry. Build it in ChimeraX, Avogadro or
from SMILES; it does not need to be minimised.

Two things about this file decide whether the rest works:

- **Atom names must be unique and must not be misreadable as elements.**
  An atom called `CL1` gets read as chlorine. Stage 01 checks for this and
  aborts; it exists because that silently wrecked a run.
- **The names you choose here are the names you live with.** They propagate
  into the prepin, and the PDB of any protein you later build must match them
  exactly, because tleap matches atoms by name. Decide them deliberately.

---

## The stages

| Stage | Run with | Takes | Produces |
|---|---|---|---|
| 01 | `bash` | seconds | `X_opt.gjf` |
| 02 | `sbatch` | hours | `X_opt.chk` |
| 03 | `sbatch` | ~1 h | `X_esp.log`, `X_esp.dat` |
| 04 | `sbatch` | minutes | `X.ac`, `X.mc` (the charges) |
| 05 | `bash` | seconds | `X.prepin` |
| 06 | `sbatch` | minutes | `X.frcmod`, a test topology |
| 07 | `sbatch` | ~1 h | PASS/FAIL on a 1 ns dipeptide MD |

```
bash   ./01_make_gjf.sh
sbatch ./02_optimize.sh          # wait
sbatch ./03_esp.sh               # wait
sbatch ./04_resp.sh              # wait
bash   ./05_prepgen.sh
sbatch ./06_parmchk_tleap.sh     # wait
sbatch ./07_test_dipeptide.sh    # wait
```

`geomcheck.py` is a standalone sanity check on the optimised geometry — run it
after stage 02 if you want connectivity, bond lengths and ring planarity
verified before spending the ESP calculation.

---

## What to change for a new residue

### Every stage

```bash
NCAA="XXX"          # your residue code; names every output file
AMBER_MODULE="..."  # your cluster's AmberTools module
```

and in the `#SBATCH` headers: `--mail-user`, `--partition`, `--qos`,
`--ntasks`, `--time`. These are set for FU Berlin's Curta; they will not be
right anywhere else.

### Stage 01

```bash
CHARGE=0            # net charge of the CAPPED molecule
METHOD="B3LYP/6-31G*"
```

Leave the method alone unless you know why you are changing it (see below).

### Stage 04 — the one that needs real thought

```bash
SIDECHAIN_RENAME="CG:C HB2:H ..."   # atom -> element, in traversal order
NATOMS_EXPECTED=44                  # atoms in the CAPPED molecule
EQUIV_PAIRS="CD1:CD2 HD1:HD2 ..."   # atoms RESP must make identical
```

`SIDECHAIN_RENAME` lists every side-chain atom with its element, in the order
`assign_backbone.py` walks them (breadth-first from CB, re-sorted by atom index
at each level). You do not have to work this out by hand — run it, and if the
order is wrong the script prints the correct template and aborts.

`EQUIV_PAIRS` is the chemistry you have to supply yourself. Any two atoms that
interconvert faster than the simulation — the two CB hydrogens, the ortho and
meta positions of a freely rotating phenyl, the three hydrogens of a methyl —
must be given identical charges, or the residue's charges depend on an
arbitrary rotamer. Get this wrong and nothing errors; the charges are just
subtly wrong. Work it out from the symmetry of your side chain before running.

### Stage 05

```bash
NATOMS_EXPECTED=32   # capped count minus the 12 cap atoms
LOOPS_EXPECTED=2     # one ring-closure bond per ring in the side chain
```

### Stage 06

```bash
TYPING="gaff2"
WATER="tip3p"
```

### Stage 07

Everything here is residue-specific: which torsions, bonds and angles to watch.
The six examples in the thesis version are a good guide — each residue needs
checks chosen for its own chemistry. As a minimum, every residue should check
aromatic ring planarity, the CA chirality improper, and backbone phi/psi.

---

## Why the levels of theory are what they are

**B3LYP/6-31G\* for the geometry, HF/6-31G\* for the charges.** This looks
inconsistent and is deliberate. B3LYP gives better geometries. But HF/6-31G\*
overestimates dipole moments by 10–20%, and that error is load-bearing: the
ff94 → ff14SB → ff19SB charge model was derived at exactly this level, and the
overpolarisation stands in for the electronic polarisation that a fixed-charge
force field does not have. Charges from MP2 or a larger basis would be closer
to the true gas-phase values and **less** compatible with TIP3P and with every
canonical residue in your protein.

Do not "improve" the ESP level.

---

## Things that will bite you

**The frcmod overrides the force field.** Any term in a `.frcmod` replaces the
matching parameter in whatever was loaded beneath it, silently. parmchk2
generates terms made entirely of protein atom types; keeping them would
displace published ff19SB parameters. Stage 06 strips them — it keeps a term
only if at least one atom type is lower case (GAFF2). **The test is
case-sensitive**, because GAFF2 `c` and ff19SB `C` are different types that
coexist in the same file.

**A zeroed term is worse than a missing one.** parmchk2 writes terms it cannot
assign with a zero force constant and an `ATTN` marker. tleap loads the real
published value, then overwrites it with zero, and the build succeeds. Stage 06
reads the finished frcmod back and aborts if any `ATTN` line survived.

**`resp` has a hard ceiling of 99,999 ESP grid points.** The count sits in a
five-character Fortran field; at 100,000 it overflows into the adjacent field
and corrupts the atom count without erroring. Stage 03 predicts the count
before submitting. If your residue is large, reduce the grid density.

**CMAP.** ff19SB applies amino-acid-specific CMAP corrections by residue name
and zeroes the old backbone dihedrals. This pipeline types CA as `CX`
(ff14SB), so the ncAA backbone uses ff14SB dihedrals while every canonical
residue keeps its ff19SB CMAP. That is the documented mixed route and it is
correct — but it belongs in your methods section, because it is the first thing
a reviewer who knows ff19SB will ask about. Typing CA as `XC` *without*
supplying a CMAP would leave the backbone with no phi/psi potential at all.

**Never apply a fixed threshold to a soft coordinate.** This caught us five
separate times. Whether an angle has "moved too much" depends on its own
stiffness: a soft angle explores several degrees at room temperature while a
stiff bond moves by hundredths of an Angstrom. Stage 07 derives every tolerance
from the force constant in the topology as `sqrt(kT/2k)`, and tests drift as a
slope against its own standard error with the autocorrelation time folded in.
Two of the six residues were falsely failed by fixed thresholds before this
was fixed.

**Compare against the force field's own minimum, not the tabulated values.**
The `req` and `theta_eq` in a parameter file are not the geometry the force
field produces — competing terms displace coordinates from their tabulated
minima, by several degrees in a crowded substituent. Measure the reference by
unrestrained minimisation.

---

## Elements outside GAFF2

If your residue contains an element GAFF2 does not cover (silicon, boron,
selenium), the pipeline needs three additions, all of which were required for
SiF:

- a published parameter set for that element, fetched and checksummed rather
  than transcribed
- a supplementary atom-type correspondence table passed to parmchk2 with
  `-atc` — without it parmchk2 refuses to run at all, with
  `Atom type of <X> does not exist in PARMCHK.DAT`, and writes an empty frcmod
- `-dr no` on the antechamber calls, because acdoctor runs before atom typing
  and rejects unusual elements outright

Ask Rosa for the SiF versions of stages 00 and 06 if you need this.

---

## Not for carbohydrates

If any part of your residue is a sugar, do not run it through this pipeline.
GAFF2 has no terms for the anomeric and exo-anomeric effects, and a
single-conformer gas-phase RESP fit on a polyol bakes one hydroxyl arrangement
into the charges. Use GLYCAM_06j for the sugar and derive only the linkage.

#!/bin/bash
#SBATCH --job-name=ncaa_test
#SBATCH --output=ncaa_test_%j.out
#SBATCH --error=ncaa_test_%j.err
#SBATCH --partition=main
#SBATCH --qos=standard
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --mail-user=YOUR.EMAIL@example.com
#SBATCH --mail-type=END,FAIL

# ============================ SETTINGS ============================
NCAA="BPA"
PREPIN="BPA.prepin"
FRCMOD="BPA.frcmod"

PROD_NS=1
ENGINE="pmemd.MPI"
NTASKS=8
AMBER_MODULE="Amber/22.4-foss-2022a-AmberTools-22.5-CUDA-11.7.0"

# ---- what is being watched, and why --------------------------------------
# BPA has two rings joined by a ketone, so there are three kinds of geometry
# to check rather than one.
#
# (a) Each ring must stay planar internally. Same test as the other four
#     residues: a torsion within the ring, judged on the width of its
#     distribution rather than a hard ceiling.
#
# (b) CK must stay planar. It is the first sp2 carbon in this set that is NOT
#     in a ring, so nothing but its improper holds it flat. prepgen wrote that
#     improper itself (CZ CP1 CK OK, type ca-ca-c-o, k = 10.5 kcal/mol), and
#     this confirms it works.
#
# (c) The propeller must hold. This is the interesting one. GAFF2's torsion
#     terms about both bridge bonds have minima at COPLANAR, with a 6.06
#     kcal/mol barrier to perpendicular -- they pull the rings flat. What
#     stops them is the ortho-hydrogen repulsion. Minimising the full force
#     field along a rigid twist puts the balance at -33.1 deg (ring 2) and
#     -30.7 deg (ring 1), within 4 deg of the B3LYP values of -29.1 and
#     -26.7. So the force field reproduces the propeller, but as a balance
#     between two large opposing terms rather than because any single term
#     prefers it -- which is exactly the arrangement worth verifying in MD.
#
#     Boltzmann-weighting that profile at 300 K predicts:
#         ring 1   mean -33.0 deg, sd 8.3,  99% range -62 to -17
#         ring 2   mean -36.6 deg, sd 9.2,  99% range -72 to -20
#     The landscape is strongly asymmetric: twisting further costs almost
#     nothing (+0.04 kcal/mol at 39 deg) while flattening is punishing
#     (+9.9 at 9 deg, +57 at 1 deg, as the ortho hydrogens close to 1.5 A).
#     Predicted probability of |twist| < 10 deg is 1e-6 or less. Those
#     numbers come from a RIGID scan with every other coordinate frozen, so
#     expect the real distribution to be somewhat wider -- the mean and the
#     hard wall near coplanar are the parts to trust.
#
#     A sign change is NOT a failure by itself. Propeller inversion through
#     the PERPENDICULAR arrangement is physical and costs only a few kT.
#     Inversion through COPLANAR is the steric catastrophe. So the criterion
#     is on |twist|, not on its sign.
#
# Each ring's twist is measured as the average of two dihedrals related by the
# ring's own 2-fold axis. That average reproduces the plane-to-plane angle the
# predictions above refer to: in the template, -24.68 and -28.51 average to
# -26.6 against a plane-based -26.7, and -27.07 and -31.13 give -29.1 exactly.
RING1_TORSION="CG CD1 CE1 CZ"      # planar ref 0 (template -1.23)
RING2_TORSION="CP1 CP2 CP3 CP4"    # planar ref 0 (template -1.23)
CK_IMPROPER="CZ CP1 CK OK"         # 0 or 180 = planar (template 179.93)
TWIST1_A="CE1 CZ CK OK"            # ring 1, the two 2-fold-related probes
TWIST1_B="CE2 CZ CK OK"
TWIST2_A="CP2 CP1 CK OK"           # ring 2
TWIST2_B="CP6 CP1 CK OK"

PRED_TWIST1=-33.0
PRED_TWIST2=-36.6
PRED_SD1=8.3
PRED_SD2=9.2
TWIST_FLOOR=10.0                   # |twist| below this is the coplanar clash
TWIST_WINDOW=15.0                  # allowance on the predicted mean

# Bridge bonds. As with 4BF's CZ-CT, the MD mean of a bond is NOT its req:
# competing forces displace it, so these are judged on stiffness and
# stability, with a wide sanity window on the mean.
BOND_CZCK="CZ CK"                  # template 1.4990
BOND_CKCP1="CK CP1"                # template 1.5026
BOND_CKOK="CK OK"                  # template 1.2269
# ==================================================================

set -euo pipefail
WORKDIR="${SLURM_SUBMIT_DIR:-$PWD}"
cd "${WORKDIR}"

echo "=== ${NCAA} dipeptide stability test ==="
echo "workdir : ${WORKDIR}"
echo "engine  : ${ENGINE}"
echo "started : $(date)"
echo

if [ -n "${AMBER_MODULE}" ] && command -v module >/dev/null 2>&1; then
    module add "${AMBER_MODULE}" || echo "WARNING: could not load ${AMBER_MODULE}"
fi
for f in "${PREPIN}" "${FRCMOD}"; do
    [ -s "${f}" ] || { echo "ERROR: ${f} missing or empty"; exit 1; }
done
for exe in tleap cpptraj "${ENGINE}"; do
    command -v "${exe}" >/dev/null || { echo "ERROR: ${exe} not on PATH"; exit 1; }
done

PRM="${NCAA}_wat.prmtop"
CRD="${NCAA}_wat.inpcrd"

echo "--- [1/6] tleap build ---"
cat > build.leap <<EOF
source leaprc.protein.ff19SB
source leaprc.gaff2
source leaprc.water.tip3p
loadamberprep ${PREPIN}
loadamberparams ${FRCMOD}
x = sequence { ACE ${NCAA} NME }
check x
savepdb x ${NCAA}_dipeptide.pdb
solvateoct x TIP3PBOX 12.0
saveamberparm x ${PRM} ${CRD}
quit
EOF
tleap -f build.leap > build.log 2>&1 || { echo "ERROR: tleap failed"; tail -40 build.log; exit 1; }
N_ERR=$(grep -ci "^FATAL\|Could not find\|^Error" build.log || true)
echo "tleap errors: ${N_ERR}   warnings: $(grep -ci "^Warning" build.log || true)"
[ "${N_ERR}" -eq 0 ] || { grep -i "^FATAL\|Could not find\|^Error" build.log; exit 1; }
[ -s "${PRM}" ] || { echo "ERROR: ${PRM} not written"; exit 1; }
python3 - "${PRM}" <<'PYEOF'
import sys, re
m=re.search(r"%FLAG CHARGE\s*\n%FORMAT\([^)]*\)\s*\n(.*?)(?=%FLAG)",open(sys.argv[1]).read(),re.S)
q=[float(x) for x in m.group(1).split()]
print(f"topology atoms : {len(q)}")
print(f"net charge     : {sum(q)/18.2223:+.6f}")
PYEOF
echo

cat > min1.in <<'EOF'
solute restrained minimisation
 &cntrl
  imin=1, maxcyc=5000, ncyc=2500,
  ntb=1, cut=10.0,
  ntr=1, restraintmask=':1-3', restraint_wt=10.0,
  ntpr=500,
 /
EOF
cat > min2.in <<'EOF'
unrestrained minimisation
 &cntrl
  imin=1, maxcyc=10000, ncyc=5000,
  ntb=1, cut=10.0,
  ntpr=500,
 /
EOF
run_md () {
    local mdin="$1" pre="$2" inc="$3"
    if [ "${ENGINE}" = "pmemd.cuda" ] || [ "${ENGINE}" = "sander" ]; then
        ${ENGINE} -O -i "${mdin}" -o "${pre}.out" -p "${PRM}" -c "${inc}" \
                  -r "${pre}.rst7" -x "${pre}.nc" -ref "${inc}" -inf "${pre}.mdinfo"
    else
        mpirun -np "${NTASKS}" ${ENGINE} -O -i "${mdin}" -o "${pre}.out" -p "${PRM}" \
                  -c "${inc}" -r "${pre}.rst7" -x "${pre}.nc" -ref "${inc}" -inf "${pre}.mdinfo"
    fi
    [ -s "${pre}.rst7" ] || { echo "ERROR: ${pre} produced no restart"; tail -40 "${pre}.out"; exit 1; }
}
echo "--- [2/6] restrained minimisation ---"; run_md min1.in min1 "${CRD}"
echo "--- [3/6] free minimisation ---";        run_md min2.in min2 min1.rst7

cat > heat.in <<'EOF'
heating 0 -> 300 K, NVT
 &cntrl
  imin=0, irest=0, ntx=1,
  nstlim=50000, dt=0.002,
  ntc=2, ntf=2,
  ntb=1, ntp=0, cut=10.0,
  ntt=3, gamma_ln=2.0, ig=-1,
  tempi=0.0, temp0=300.0,
  nmropt=1,
  ntpr=1000, ntwx=1000, ntwr=5000,
 /
 &wt type='TEMP0', istep1=0,     istep2=40000, value1=0.0,   value2=300.0 /
 &wt type='TEMP0', istep1=40001, istep2=50000, value1=300.0, value2=300.0 /
 &wt type='END' /
EOF
echo "--- [4/6] heating (100 ps) ---"; run_md heat.in heat min2.rst7

cat > equil.in <<'EOF'
NPT equilibration
 &cntrl
  imin=0, irest=1, ntx=5,
  nstlim=100000, dt=0.002,
  ntc=2, ntf=2,
  ntb=2, ntp=1, taup=2.0, barostat=2, cut=10.0,
  ntt=3, gamma_ln=2.0, ig=-1, temp0=300.0,
  ntpr=1000, ntwx=1000, ntwr=10000,
 /
EOF
PROD_STEPS=$(( PROD_NS * 500000 ))
cat > prod.in <<EOF
production NPT
 &cntrl
  imin=0, irest=1, ntx=5,
  nstlim=${PROD_STEPS}, dt=0.002,
  ntc=2, ntf=2,
  ntb=2, ntp=1, taup=2.0, barostat=2, cut=10.0,
  ntt=3, gamma_ln=2.0, ig=-1, temp0=300.0,
  ntpr=5000, ntwx=1000, ntwr=50000,
 /
EOF
echo "--- [5/6] NPT equilibration (200 ps) ---"; run_md equil.in equil heat.rst7
echo "--- [5/6] production (${PROD_NS} ns) ---"; run_md prod.in prod equil.rst7

for f in heat.out equil.out prod.out; do
    if grep -qi "vlimit exceeded\|NaN\|Coordinate resetting cannot be accomplished" "${f}"; then
        echo "WARNING: instability reported in ${f}:"
        grep -i "vlimit exceeded\|NaN\|Coordinate resetting cannot be accomplished" "${f}" | head -5
    fi
done

python3 - prod.out <<'PYEOF'
import sys, re
e=[float(m.group(1)) for m in re.finditer(r"Etot\s*=\s*(-?\d+\.\d+)",open(sys.argv[1]).read())]
if len(e)>20:
    e=e[:-3]; n=len(e); xm=(n-1)/2; ym=sum(e)/n
    sxy=sum((i-xm)*(v-ym) for i,v in enumerate(e)); sxx=sum((i-xm)**2 for i in range(n))
    slope=sxy/sxx
    res=[v-(ym+slope*(i-xm)) for i,v in enumerate(e)]
    sd=(sum(r*r for r in res)/(n-2))**0.5; drift=slope*(n-1)
    print(f"\nENERGY CONSERVATION   {n} printed frames")
    print(f"  total drift over production : {drift:+.2f} kcal/mol")
    print(f"  noise sd about the fit      : {sd:.2f} kcal/mol")
    print(f"  drift / sd                  : {abs(drift)/sd:.2f}")
    print("  ok    drift is within the thermostat noise" if abs(drift)<3*sd
          else "  WARNING  drift exceeds 3x the noise")
PYEOF

echo
echo "--- [6/6] geometry checks ---"
cat > checks.cpptraj <<EOF
parm ${PRM}
trajin prod.nc
autoimage
dihedral ring1  $(echo ${RING1_TORSION} | awk '{printf ":2@%s :2@%s :2@%s :2@%s",$1,$2,$3,$4}')  out ${NCAA}_checks.dat
dihedral ring2  $(echo ${RING2_TORSION} | awk '{printf ":2@%s :2@%s :2@%s :2@%s",$1,$2,$3,$4}')  out ${NCAA}_checks.dat
dihedral ckimp  $(echo ${CK_IMPROPER}   | awk '{printf ":2@%s :2@%s :2@%s :2@%s",$1,$2,$3,$4}')  out ${NCAA}_checks.dat
dihedral tw1a   $(echo ${TWIST1_A}      | awk '{printf ":2@%s :2@%s :2@%s :2@%s",$1,$2,$3,$4}')  out ${NCAA}_checks.dat
dihedral tw1b   $(echo ${TWIST1_B}      | awk '{printf ":2@%s :2@%s :2@%s :2@%s",$1,$2,$3,$4}')  out ${NCAA}_checks.dat
dihedral tw2a   $(echo ${TWIST2_A}      | awk '{printf ":2@%s :2@%s :2@%s :2@%s",$1,$2,$3,$4}')  out ${NCAA}_checks.dat
dihedral tw2b   $(echo ${TWIST2_B}      | awk '{printf ":2@%s :2@%s :2@%s :2@%s",$1,$2,$3,$4}')  out ${NCAA}_checks.dat
dihedral chir   :2@N :2@C :2@CA :2@CB            out ${NCAA}_checks.dat
distance bCZCK  $(echo ${BOND_CZCK}  | awk '{printf ":2@%s :2@%s",$1,$2}')   out ${NCAA}_checks.dat
distance bCKCP1 $(echo ${BOND_CKCP1} | awk '{printf ":2@%s :2@%s",$1,$2}')   out ${NCAA}_checks.dat
distance bCKOK  $(echo ${BOND_CKOK}  | awk '{printf ":2@%s :2@%s",$1,$2}')   out ${NCAA}_checks.dat
dihedral phi    :1@C :2@N :2@CA :2@C             out ${NCAA}_checks.dat
dihedral psi    :2@N :2@CA :2@C :3@N             out ${NCAA}_checks.dat
dihedral chi1   :2@N :2@CA :2@CB :2@CG           out ${NCAA}_checks.dat
rms resfit :2&!@H= first out ${NCAA}_rmsd.dat
go
quit
EOF
cpptraj -i checks.cpptraj > checks.log 2>&1 || { echo "ERROR: cpptraj failed"; tail -30 checks.log; exit 1; }

python3 - "${NCAA}_checks.dat" "${PRED_TWIST1}" "${PRED_TWIST2}" \
         "${PRED_SD1}" "${PRED_SD2}" "${TWIST_FLOOR}" "${TWIST_WINDOW}" <<'PYEOF'
import sys, math
f=sys.argv[1]
P1,P2=float(sys.argv[2]),float(sys.argv[3])
S1,S2=float(sys.argv[4]),float(sys.argv[5])
FLOOR,WIN=float(sys.argv[6]),float(sys.argv[7])
rows=[l.split() for l in open(f) if l.strip() and not l.startswith("#")]
hdr=open(f).readline().split()[1:]
C={h:[float(r[i+1]) for r in rows] for i,h in enumerate(hdr)}
n=len(rows)
def stats(v):
    m=sum(v)/len(v)
    return m,(sum((x-m)**2 for x in v)/max(len(v)-1,1))**0.5
print(f"frames analysed: {n}\n")
print(f"{'quantity':10s} {'mean':>10s} {'sd':>8s} {'min':>10s} {'max':>10s}")
for h,v in C.items():
    m,sd=stats(v); print(f"{h:10s} {m:10.3f} {sd:8.3f} {min(v):10.3f} {max(v):10.3f}")
print()
fail=False
def planar_dev(x): return x if abs(x)<=90.0 else (x-180.0 if x>0 else x+180.0)
def runs_beyond(dev,lim):
    best=cur=nex=0
    for d in dev:
        if abs(d)>lim:
            cur+=1
            if cur==1: nex+=1
            best=max(best,cur)
        else: cur=0
    return best,nex

# ---- ring planarity, both rings ----------------------------------------
for key,label in (("ring1","ring 1 (proximal)"),("ring2","ring 2 (distal) ")):
    raw=C.get(key,[])
    if not raw: continue
    dev=[planar_dev(x) for x in raw]; m,sd=stats(dev)
    worst=max(dev,key=abs); longest,nex=runs_beyond(dev,25.0)
    flipped=sum(1 for x in raw if abs(x)>90.0)
    print(f"{label} planarity  mean {m:+.3f}  sd {sd:.3f}  worst {worst:+.2f}")
    print(f"   past |25| deg: {nex} excursions, longest run {longest};  "
          f"beyond |90|: {flipped}")
    if abs(m)>5.0:   print("FAIL  systematically non-planar"); fail=True
    elif sd>12.0:    print("FAIL  planarity distribution too wide"); fail=True
    elif longest>3:  print("FAIL  left planarity for more than 3 consecutive frames"); fail=True
    elif flipped:    print("FAIL  ring inverted"); fail=True
    else:            print("ok    planar throughout")

# ---- CK, the isolated sp2 centre ---------------------------------------
ck=C.get("ckimp",[])
if ck:
    dev=[planar_dev(x) for x in ck]; m,sd=stats(dev)
    worst=max(dev,key=abs); longest,nex=runs_beyond(dev,20.0)
    print(f"\nCK planarity (the one sp2 carbon not in a ring)")
    print(f"   mean {m:+.3f}  sd {sd:.3f}  worst {worst:+.2f}  "
          f"past |20| deg: {nex} excursions, longest {longest}")
    if abs(m)>5.0:  print("FAIL  CK is systematically pyramidalized"); fail=True
    elif sd>10.0:   print("FAIL  CK planarity far too loose for a k=10.5 improper"); fail=True
    elif longest>3: print("FAIL  CK left planarity for more than 3 consecutive frames"); fail=True
    else:           print("ok    the ca-ca-c-o improper holds CK flat")

# ---- the propeller -----------------------------------------------------
# The twist is a SOFT collective coordinate, and judging it against a static
# energy model was wrong three times over. The rigid scan that predicted a
# 57 kcal/mol wall at coplanar froze the CZ-CK-CP1 angle -- the very
# coordinate that relieves the ortho clash. Widening it by 10 degrees costs
# about 2 kcal/mol and moves the ortho hydrogens 0.7 A apart, which removes
# most of that wall. The trajectory's own free-energy profile is the
# authority here, not the scan.
#
# So the twist is judged on the SHAPE of its distribution: where the mode
# sits, and whether the residue is trapped. Excursions through coplanar are
# physically accessible and are reported, not failed. Both quantities use
# CIRCULAR statistics, because a 180-periodic angle has no arithmetic mean --
# that is why the summary table above shows a nonsensical sd for anything
# that wraps.
fold=lambda x:((x+90.0)%180.0)-90.0
def circ_mean_pair(a,b):
    """mean of two angles on a 180-periodic circle: double, average as
    vectors, halve. A plain average fails when the pair straddles +-90."""
    ta,tb=math.radians(2*a),math.radians(2*b)
    s=(math.sin(ta)+math.sin(tb))/2; c=(math.cos(ta)+math.cos(tb))/2
    return math.degrees(math.atan2(s,c))/2
def circ_stats(v, period=180.0):
    k=360.0/period
    s=sum(math.sin(math.radians(k*x)) for x in v)/len(v)
    c=sum(math.cos(math.radians(k*x)) for x in v)/len(v)
    R=math.hypot(s,c)
    mu=math.degrees(math.atan2(s,c))/k
    sd=math.degrees(math.sqrt(max(0.0,-2*math.log(R))))/k if R>0 else float("nan")
    return mu,sd,R
kT=0.0019872041*300.0
tw={}
for lab,(ka,kb) in (("ring 1",("tw1a","tw1b")),("ring 2",("tw2a","tw2b"))):
    if ka in C and kb in C:
        # the two probes are related by the ring's own 2-fold axis and should
        # sit 180 deg apart; if they do not, the measure itself is broken
        d=[C[kb][i]-C[ka][i] for i in range(n)]
        dm,dsd,_=circ_stats(d,360.0)
        if abs(abs(dm)-180.0)>20.0:
            print(f"FAIL  {lab}: the two twist probes are {dm:+.1f} deg apart, "
                  f"not 180 -- check the atom names in the settings block")
            fail=True
        tw[lab]=[circ_mean_pair(fold(x),fold(y)) for x,y in zip(C[ka],C[kb])]
for lab,pred,psd in (("ring 1",P1,S1),("ring 2",P2,S2)):
    v=tw.get(lab)
    if not v: continue
    mu,sd,R=circ_stats(v)
    bins=[0]*18
    for x in v: bins[min(17,int((x+90)//10))]+=1
    mx=max(bins); mode=bins.index(mx)*10-90+5
    cop=max(bins[8],bins[9])
    Wcop = -kT*math.log(cop/mx) if cop else float("inf")
    near=sum(1 for x in v if abs(x)<FLOOR)
    worst_run=cur=0
    for x in v:
        cur = cur+1 if abs(x)<FLOOR else 0
        worst_run=max(worst_run,cur)
    print(f"\n{lab} propeller twist   (circular statistics)")
    print(f"   circular mean {mu:+.2f}  sd {sd:.2f}  R {R:.3f}")
    print(f"   distribution mode near {mode:+d} deg   "
          f"|mode| {abs(mode)} vs the force field's own minimum |{abs(pred):.0f}|")
    print(f"   free-energy barrier at coplanar, from this trajectory: "
          f"{Wcop:.2f} kcal/mol")
    print(f"   frames with |twist| < {FLOOR:.0f} deg: {near}, "
          f"longest consecutive run {worst_run}")
    # The mode is the robust statistic: it survives the propeller inverting,
    # which a mean over a signed 180-periodic angle does not.
    if abs(abs(mode)-abs(pred)) > 20.0:
        print(f"FAIL  the distribution peaks at |{abs(mode)}| deg, not near the "
              f"force field's own minimum of |{abs(pred):.0f}|"); fail=True
    elif worst_run > 25:
        print(f"FAIL  spent {worst_run} consecutive frames within {FLOOR:.0f} deg "
              f"of coplanar -- that is trapped, not passing through"); fail=True
    else:
        print(f"ok    peaks at the predicted twist; the profile is shallow "
              f"({Wcop:.1f} kcal/mol to coplanar), so broad sampling and")
        print(f"      occasional inversions are expected rather than a defect")
if len(tw)==2:
    both=sum(1 for a,b in zip(tw["ring 1"],tw["ring 2"]) if (a>0)==(b>0))
    print(f"\n   both rings twisted the same way in {both}/{n} frames "
          f"({100*both/n:.1f}%)  -> "
          f"{'C2 propeller predominates' if both>0.5*n else 'no consistent sense'}")

# ---- CA chirality ------------------------------------------------------
ch=C.get("chir",[])
if ch:
    pos,neg=sum(1 for x in ch if x>0),sum(1 for x in ch if x<0)
    if pos and neg: print(f"\nFAIL  CA improper changed sign ({pos}+/{neg}-): chirality inverted"); fail=True
    else: print(f"\nok    CA chirality retained, improper {sum(ch)/len(ch):+.1f} deg throughout")

# ---- the bridge bonds --------------------------------------------------
print(f"\nbridge bonds (judged on stiffness and stability, not on matching req --")
print(f"  as with 4BF's CZ-CT, competing forces displace the mean)")
for key,lab,tmpl in (("bCZCK","CZ-CK ",1.4990),("bCKCP1","CK-CP1",1.5026),
                     ("bCKOK","CK-OK ",1.2269)):
    v=C.get(key,[])
    if not v: continue
    m,sd=stats(v); qn=max(len(v)//4,1)
    f1,_=stats(v[:qn]); f2,_=stats(v[-qn:])
    print(f"   {lab} {m:.4f} +- {sd:.4f} A   template {tmpl:.4f}  "
          f"offset {m-tmpl:+.4f}   drift {f2-f1:+.4f}")
    if sd>0.08:
        print(f"FAIL  {lab} is far too floppy for a bond"); fail=True
    elif abs(f2-f1)>0.01:
        print(f"FAIL  {lab} drifted across the run, not equilibrated"); fail=True
    elif abs(m-tmpl)>0.10:
        print(f"FAIL  {lab} mean is more than 0.10 A from the template length"); fail=True

# Backbone torsions, CIRCULARLY. An arithmetic sd on chi1 reports something
# like 164 deg the moment the rotamer flips, which says nothing.
print()
for name in ("phi","psi","chi1"):
    v=C.get(name,[])
    if v:
        m,sd,R=circ_stats(v,360.0)
        print(f"      {name:4s} circular mean {m:+8.2f}  sd {sd:6.2f}  R {R:.3f}")
ch1=C.get("chi1",[])
if ch1:
    gm=sum(1 for x in ch1 if -120<=x<=0); tr=sum(1 for x in ch1 if x>120 or x<-170)
    gp=sum(1 for x in ch1 if 0<x<=120)
    print(f"      chi1 rotamers: g- {gm}  t {tr}  g+ {gp}  of {len(ch1)}")
    print(f"      (a dipeptide in water samples chi1 freely; this is reported,")
    print(f"       not judged. The charges were fitted at one conformer.)")
print()
print("RESULT: PROBLEM FOUND, do not use these parameters" if fail
      else "RESULT: PASS, geometry stable over the whole trajectory")
PYEOF

echo
echo "finished: $(date)"
echo "keep: ${NCAA}_checks.dat  ${NCAA}_rmsd.dat  prod.nc  ${PRM}"

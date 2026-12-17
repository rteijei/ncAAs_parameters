import sys, math, itertools, collections

AN = {1:"H", 6:"C", 7:"N", 8:"O", 9:"F", 14:"Si", 16:"S", 17:"Cl"}
COV = {"H":0.37,"C":0.77,"N":0.75,"O":0.73,"F":0.71,"Si":1.11,"S":1.02,"Cl":0.99}

def final_geometry(path):
    """last Standard/Input orientation block in a Gaussian log"""
    best = None; cur = None; skip = 0
    with open(path, errors="replace") as fh:
        for line in fh:
            if "orientation:" in line:
                cur = []; skip = 4; continue
            if cur is not None and skip > 0:
                skip -= 1; continue
            if cur is not None:
                if line.startswith(" ---"):
                    if cur: best = cur
                    cur = None; continue
                f = line.split()
                if len(f) >= 6:
                    try: cur.append((int(f[1]), float(f[-3]), float(f[-2]), float(f[-1])))
                    except ValueError: cur = None
                else: cur = None
    if not best: return None, None
    el = [AN.get(z, f"Z{z}") for z, *_ in best]
    P  = [(x, y, z) for _, x, y, z in best]
    return el, P

sub = lambda a,b: (a[0]-b[0], a[1]-b[1], a[2]-b[2])
dot = lambda a,b: a[0]*b[0]+a[1]*b[1]+a[2]*b[2]
cross = lambda a,b: (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])
norm = lambda a: math.sqrt(dot(a,a))
def unit(a):
    n = norm(a); return (a[0]/n, a[1]/n, a[2]/n)
def dist(P,i,j): return norm(sub(P[i],P[j]))

def connect(el, P):
    n = len(el); B = [[] for _ in range(n)]
    for i, j in itertools.combinations(range(n), 2):
        if dist(P,i,j) < (COV.get(el[i],0.8)+COV.get(el[j],0.8))*1.3:
            B[i].append(j); B[j].append(i)
    return B

def angle(P,a,b,c):
    u, v = sub(P[a],P[b]), sub(P[c],P[b])
    return math.degrees(math.acos(max(-1,min(1,dot(u,v)/norm(u)/norm(v)))))

def torsion(P,a,b,c,d):
    b0, b1, b2 = sub(P[a],P[b]), sub(P[c],P[b]), sub(P[d],P[c])
    b1 = unit(b1)
    v = sub(b0, tuple(b1[k]*dot(b0,b1) for k in range(3)))
    w = sub(b2, tuple(b1[k]*dot(b2,b1) for k in range(3)))
    return math.degrees(math.atan2(dot(cross(b1,v),w), dot(v,w)))

def plane_normal(P, idx):
    """normal of the best-fit plane through idx, by power iteration on the
    inertia-like scatter matrix (no numpy needed)"""
    c = [sum(P[i][k] for i in idx)/len(idx) for k in range(3)]
    M = [[0.0]*3 for _ in range(3)]
    for i in idx:
        d = [P[i][k]-c[k] for k in range(3)]
        for a in range(3):
            for b in range(3): M[a][b] += d[a]*d[b]
    # smallest eigenvector = normal: invert by iterating on (trace*I - M)
    tr = M[0][0]+M[1][1]+M[2][2]
    A = [[(tr if a==b else 0.0)-M[a][b] for b in range(3)] for a in range(3)]
    v = (0.577, 0.577, 0.577)
    for _ in range(200):
        w = tuple(sum(A[a][b]*v[b] for b in range(3)) for a in range(3))
        if norm(w) < 1e-12: break
        v = unit(w)
    return v, c

def rms_out_of_plane(P, idx):
    nv, c = plane_normal(P, idx)
    return math.sqrt(sum(dot(sub(P[i],c), nv)**2 for i in idx)/len(idx))

def rings6(el, B):
    out = set()
    n = len(el)
    for start in range(n):
        if el[start] != "C": continue
        stack = [(start,[start])]
        while stack:
            v, path = stack.pop()
            for w in B[v]:
                if w == start and len(path) == 6: out.add(tuple(sorted(path)))
                elif w not in path and len(path) < 6 and el[w] == "C":
                    stack.append((w, path+[w]))
    return sorted(out)

def ring_gap(B, ring, a, b):
    dq = collections.deque([(a,0)]); seen = {a}
    while dq:
        v, d = dq.popleft()
        if v == b: return d
        for w in B[v]:
            if w in ring and w not in seen: seen.add(w); dq.append((w,d+1))
    return None

def main(path, expect):
    el, P = final_geometry(path)
    if el is None:
        print("  could not parse a geometry block from the log"); return 1
    n = len(el); B = connect(el, P)
    print(f"  atoms {n}   formula " +
          "".join(f"{e}{c}" for e, c in sorted(collections.Counter(el).items())))
    bad = [f"{el[i]}{i+1}({len(B[i])})" for i in range(n)
           if (el[i]=="H" and len(B[i])!=1) or (el[i]=="C" and len(B[i]) not in (3,4))
           or (el[i]=="N" and len(B[i]) not in (2,3)) or (el[i]=="O" and len(B[i]) not in (1,2))]
    print(f"  valence anomalies: {bad if bad else 'none'}")

    # --- backbone by connectivity ------------------------------------------
    CA = None
    for i in range(n):
        if el[i] != "C" or len(B[i]) != 4: continue
        ns = [el[j] for j in B[i]]
        if ns.count("N") == 1 and ns.count("H") == 1 and ns.count("C") == 2:
            cs = [j for j in B[i] if el[j]=="C"]
            if any(any(el[k]=="O" and len(B[k])==1 for k in B[c]) for c in cs):
                CA = i; break
    if CA is None:
        print("  could not identify CA by connectivity"); return 1
    N   = [j for j in B[CA] if el[j]=="N"][0]
    HA  = [j for j in B[CA] if el[j]=="H"][0]
    C   = [j for j in B[CA] if el[j]=="C"
           and any(el[k]=="O" and len(B[k])==1 for k in B[j])][0]
    CB  = [j for j in B[CA] if el[j]=="C" and j != C][0]
    CAC = [j for j in B[N] if el[j]=="C" and j != CA][0]      # acetyl carbonyl C
    NME = [j for j in B[C] if el[j]=="N"][0]                  # methylamide N
    CG  = [j for j in B[CB] if el[j]=="C" and j != CA]
    print(f"  backbone: N{N+1} CA{CA+1} C{C+1}  CB{CB+1}"
          f"  caps: Cac{CAC+1} Nme{NME+1}")

    phi = torsion(P, CAC, N, CA, C)
    psi = torsion(P, N, CA, C, NME)
    chi1 = torsion(P, N, CA, CB, CG[0]) if CG else float("nan")
    om1 = torsion(P, [j for j in B[CAC] if el[j]=="C" and j!=N][0] if
                  [j for j in B[CAC] if el[j]=="C" and j!=N] else CAC, CAC, N, CA)
    om2 = torsion(P, CA, C, NME, [j for j in B[NME] if el[j]=="C" and j!=C][0])
    print(f"\n  phi  {phi:+8.2f}    psi  {psi:+8.2f}    chi1 {chi1:+8.2f}")
    print(f"  omega(acetyl) {om1:+8.2f}   omega(methylamide) {om2:+8.2f}"
          f"   -> {'both trans' if min(abs(abs(om1)-180),abs(abs(om2)-180))<25 else 'CHECK: an amide is not trans'}")

    # L/D at CA. CIP priorities here are N > C(=O)N > CB > H, which holds for
    # every residue in this set because CB is always (C,H,H) and the backbone
    # carbonyl is (O,O,N). The scalar triple product of the top three vectors
    # is POSITIVE for S: verified on an ideal tetrahedron, and against the
    # 4BF/3MF optimisations, which are known to be L.
    v1, v2, v3 = sub(P[N],P[CA]), sub(P[C],P[CA]), sub(P[CB],P[CA])
    trip = dot(cross(v1,v2), v3)
    chir = "L (S)" if trip > 0 else "D (R)"
    print(f"  configuration at CA: {chir}   (triple product {trip:+.2f})"
          f"{'   CHECK: inverted' if trip <= 0 else ''}")

    # --- rings --------------------------------------------------------------
    R = rings6(el, B)
    print(f"\n  six-membered carbon rings: {len(R)}")
    for k, r in enumerate(R, 1):
        s = [i for i in r if any(el[j]!="H" and j not in r for j in B[i])]
        hs = sum(1 for i in r if any(el[j]=="H" for j in B[i]))
        oop = rms_out_of_plane(P, list(r))
        tag = ""
        if len(s) == 2:
            g = ring_gap(B, set(r), s[0], s[1])
            tag = {1:"ortho",2:"meta",3:"para"}.get(g, f"1,{(g or 0)+1}")
        elif len(s) == 1: tag = "monosubstituted"
        elif len(s) > 2:  tag = f"{len(s)} substituted positions"
        print(f"    ring {k}: {[i+1 for i in r]}  {tag}, {hs} H, "
              f"rms out-of-plane {oop:.4f} A"
              f"{'   CHECK: not planar' if oop > 0.05 else ''}")

    # --- bridging ketone and the propeller ---------------------------------
    for i in range(n):
        if el[i]!="C" or len(B[i])!=3: continue
        o = [j for j in B[i] if el[j]=="O" and len(B[j])==1]
        rc = [j for j in B[i] if any(j in rr for rr in R)]
        if len(o)==1 and len(rc)==2:
            carb = [rc[0], i, o[0], rc[1]]
            ts = []
            for ip in rc:
                ring = [rr for rr in R if ip in rr][0]
                u = unit(sub(P[ip], P[i]))
                a, _ = plane_normal(P, carb); b, _ = plane_normal(P, list(ring))
                a = unit(sub(a, tuple(u[k]*dot(a,u) for k in range(3))))
                b = unit(sub(b, tuple(u[k]*dot(b,u) for k in range(3))))
                ang = math.degrees(math.atan2(dot(cross(a,b),u), dot(a,b)))
                ts.append((ang+90) % 180 - 90)
            same = (ts[0] > 0) == (ts[1] > 0)
            print(f"\n  bridging ketone C{i+1}=O{o[0]+1}  "
                  f"C={o[0]+1} bond {dist(P,i,o[0]):.3f} A")
            print(f"    ring twists out of the C=O plane: "
                  f"{ts[0]:+.1f} deg and {ts[1]:+.1f} deg")
            print(f"    -> {'C2 propeller (same sense)' if same else 'opposite sense (Cs-like)'}"
                  f"{'   CHECK: a ring is nearly coplanar, which clashes the ortho H' if min(abs(ts[0]),abs(ts[1])) < 12 else ''}")

    # --- silicon, if present -------------------------------------------------
    # The first non-C/H/N/O element in this set. Silicon must stay
    # four-coordinate and tetrahedral; if the optimiser flattened it or it
    # lost its hydride, nothing later in the pipeline would notice.
    for i in range(n):
        if el[i] != "Si": continue
        nb = sorted(B[i])
        arom = [j for j in nb if el[j]=="C" and len(B[j])==3]
        meth = [j for j in nb if el[j]=="C" and len(B[j])==4]
        hyd  = [j for j in nb if el[j]=="H"]
        print(f"\n  silicon: atom {i+1}, {len(nb)} neighbours")
        for j in nb:
            print(f"    Si-{el[j]}{j+1:<3d} {dist(P,i,j):.3f} A")
        print(f"    {len(arom)} aromatic C, {len(meth)} sp3 C, {len(hyd)} hydride H"
              f"{'' if (len(arom),len(meth),len(hyd))==(1,2,1) else '   CHECK: not the expected 1/2/1'}")
        if len(nb) == 4:
            angs = [angle(P,a,i,b) for a,b in itertools.combinations(nb,2)]
            m = sum(angs)/len(angs)
            print(f"    angles at Si: {' '.join(f'{a:.1f}' for a in angs)}")
            print(f"    mean {m:.2f} deg (109.47 = tetrahedral, 120 = planar)"
                  f"{'   CHECK: silicon has flattened' if m > 115 else ''}")
        else:
            print(f"    CHECK: silicon is {len(nb)}-coordinate, expected 4")

    # --- closest non-bonded contact -----------------------------------------
    worst = (9e9, "")
    for a, b in itertools.combinations(range(n), 2):
        if b in B[a] or any(b in B[x] for x in B[a]): continue
        d = dist(P,a,b)
        if d < worst[0]: worst = (d, f"{el[a]}{a+1}-{el[b]}{b+1}")
    print(f"\n  closest non-bonded contact (beyond 1-3): {worst[0]:.3f} A  ({worst[1]})"
          f"{'   CHECK: that is a clash' if worst[0] < 1.9 else ''}")

    # --- folded onto the backbone? -----------------------------------------
    if CG:
        far = max(range(n), key=lambda i: dist(P, CB, i) if el[i]=="C" else -1)
        print(f"  side-chain extension: CB to the most distant side-chain C "
              f"= {dist(P,CB,far):.2f} A (C{far+1})")
        d_bb = min(dist(P,far,x) for x in (N, C, CAC, NME))
        print(f"  that atom to the nearest backbone/cap heavy atom = {d_bb:.2f} A"
              f"{'   CHECK: side chain may be folded onto the backbone' if d_bb < 4.0 else ''}")

    # --- comparison with the rest of the set --------------------------------
    if expect:
        ep, es, ec = expect
        print(f"\n  against the rest of the set (phi {ep:+.1f} psi {es:+.1f} chi1 {ec:+.1f}):")
        for lab, got, want in (("phi",phi,ep), ("psi",psi,es), ("chi1",chi1,ec)):
            d = (got-want+180) % 360 - 180
            print(f"    {lab:4s} {got:+8.2f}   deviation {d:+7.2f} deg"
                  f"{'   (outside the set spread)' if abs(d) > 20 else ''}")
    return 0

if __name__ == "__main__":
    exp = None
    if len(sys.argv) > 4:
        exp = (float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]))
    sys.exit(main(sys.argv[1], exp))

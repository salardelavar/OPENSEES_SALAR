"""
>> IN THE NAME OF ALLAH, THE MOST GRACIOUS, THE MOST MERCIFUL << 

Example 17.5 (Krishna Raju): prestressed concrete grid floor, 7 m (x) by 12 m (y).
OpenSeesPy 3D grillage + the book's orthotropic-plate (Timoshenko) solution. Units: kN, m.

BOOK: Prestressed Concrete-N. Krishna Raju- Mcgraw Hill - 4th Ed - 2007

THIS PYTHON SCRIPT IS WRITTEN BY SALAR DELAVAR GHASHGHAEI (QASHQAI)
"""
#%% ----------------------------------------------------------
import numpy as np
import openseespy.opensees as ops
import matplotlib.pyplot as plt
#%% ----------------------------------------------------------
ax_, by_ = 7.0, 12.0                  # [m] spans
a1, b1 = 1.75, 1.5                    # [m] y-rib spacing (in x), x-rib spacing (in y)
xr = a1*np.arange(1, 4)               # 3 ribs running in y
yr = b1*np.arange(1, 8)               # 7 ribs running in x
A, I = 0.1572, 92e-5                  # T-section area, inertia (book)
Zt, Zb = 10.8e-3, 4.25e-3             # [m^3] section moduli
Iz = 0.0875*1.25**3/12                # in-plane inertia (flange)
J = 0.196*0.2**3*0.3                  # torsion constant (book: K1 bw^3 h)
fc = 25.0                             # [MPa] Specified concrete cylinder compressive strength, f′c
E = 4700*np.sqrt(fc)*1000             # [kN/m2] Concrete elastic modulus from the ACI 318 formula for normal-weight concrete, converted from MPa to kN/m²
G = E/(2*1.15)
g, q = 3.5, 3.0                       # dead, live [kN/m^2]
P, eta = 396.0, 0.85                  # one 18-5 mm cable per rib, loss ratio
ex, ey = 0.150, 0.070                 # midspan eccentricity of x and y cables
ns = 10                               # elements per bay

xs = np.linspace(0, ax_, 4*ns+1)
ys = np.linspace(0, by_, 8*ns+1)
key = lambda x, y: (round(float(x), 4), round(float(y), 4))
#%% ----------------------------------------------------------
# OpenSeesPy model: one function, run for each load case

def OPENSEES_FUN(w=0.0, cable=0.0):
    # w: area load [kN/m^2], lumped at joints. cable: factor on the prestress.
    # Reset model
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)
    
    # Nodes
    nodes = {}
    lines = [('x', y, [key(x, y) for x in xs]) for y in yr] + \
            [('y', x, [key(x, y) for y in ys]) for x in xr]
    for _, _, pts in lines:
        for p in pts:
            if p not in nodes:
                nodes[p] = len(nodes) + 1
                ops.node(nodes[p], p[0], p[1], 0.0)
                
    # Constrains             
    # Walls on four sides: w = 0 and zero slope along the wall
    for (x, y), tag in nodes.items():
        end_x = np.isclose(x, 0) or np.isclose(x, ax_)
        end_y = np.isclose(y, 0) or np.isclose(y, by_)
        if end_x or end_y:
            fix = [0, 0, 1, int(end_x), int(end_y), 0]
            if np.isclose(y, b1) and end_x:        # remove in-plane rigid motion
                fix[1] = 1
                fix[0] = int(np.isclose(x, 0))
            ops.fix(tag, *fix)
    ops.geomTransf('Linear', 1, 0.0, 0.0, 1.0)
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    ele, members = 0, {}
    for d, c, pts in lines:
        span, ecc = (ax_, ex) if d == 'x' else (by_, ey)
        ids = []
        for i, j in zip(pts[:-1], pts[1:]):
            ele += 1
            ops.element('elasticBeamColumn', ele, nodes[i], nodes[j], A, E, G, J, I, Iz, 1)
            # INFO LINK: https://openseespydoc.readthedocs.io/en/stable/src/elasticBeamColumn.html
            
            if cable:                              # upward load of parabolic cable
                ops.eleLoad('-ele', ele, '-type', '-beamUniform', 0.0, float(cable*8*P*ecc/span**2), 0.0)
                # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/eleload.html
                
            ids.append(ele)
        members[(d, round(float(c), 4))] = ids
        if cable:                                  # anchorage compression
            F = np.array([1.0, 0.0] if d == 'x' else [0.0, 1.0])*cable*P
            ops.load(nodes[pts[0]],  float(F[0]), float(F[1]), 0.0, 0.0, 0.0, 0.0)
            ops.load(nodes[pts[-1]], float(-F[0]), float(-F[1]), 0.0, 0.0, 0.0, 0.0)
    if w:
        for x in xr:
            for y in yr:
                ops.load(nodes[key(x, y)], 0.0, 0.0, -w*a1*b1, 0.0, 0.0, 0.0)
    ops.system('BandGeneral')
    ops.numberer('RCM')
    ops.constraints('Plain')
    ops.integrator('LoadControl', 1.0) # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/loadControl.html
    ops.algorithm('Linear')            # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/linearAlgo.html
    ops.analysis('Static')
    if ops.analyze(1) != 0:
        raise RuntimeError('Analysis failed')

    res = {}
    for k, ids in members.items():
        f = np.array([ops.eleResponse(i, 'localForce') for i in ids])
        M = np.zeros(len(ids)+1); cnt = np.zeros(len(ids)+1)
        M[:-1] += f[:, 4];  cnt[:-1] += 1          # sagging +
        M[1:]  -= f[:, 10]; cnt[1:]  += 1
        res[k] = dict(M=M/cnt, T=np.abs(f[:, 3]).max(),
                      V=np.abs(f[:, [2, 8]]).max(), N=f[0, 0])
    disp = {p: ops.nodeDisp(t, 3)*1000 for p, t in nodes.items()}
    return res, disp
#%% ----------------------------------------------------------
# ---------- 1) Book's plate solution (first Navier term) ----------
Dx, Dy = E*I/b1, E*I/a1
CxCy = G*J/b1 + G*J/a1
wd = g + q
a0 = 16*wd/np.pi**6 / (Dx/ax_**4 + CxCy/(ax_**2*by_**2) + Dy/by_**4)
plate = lambda x, y: (Dx*(np.pi/ax_)**2*a0*np.sin(np.pi*x/ax_)*np.sin(np.pi*y/by_),
                      Dy*(np.pi/by_)**2*a0*np.sin(np.pi*x/ax_)*np.sin(np.pi*y/by_))

# ---------- 2) Grillage ----------
load, d_load = OPENSEES_FUN(w=wd)
dead, _ = OPENSEES_FUN(w=g)
pres, _ = OPENSEES_FUN(cable=1.0)
transfer, d_tr = OPENSEES_FUN(w=g, cable=1.0)
service, d_sv = OPENSEES_FUN(w=wd, cable=eta)

cx, cy = ('x', 6.0), ('y', 3.5)                    # central ribs
ix, iy = len(xs)//2, len(ys)//2

print(f"Central deflection: plate {a0*1000:.1f} mm, grillage {-d_load[(3.5, 6.0)]:.1f} mm, book 10 mm")
print("\nMoments per metre width, kNm/m   (book / plate / grillage)")
for pt, x, y, bx, byy in [(1, 3.5, 6.0, 39.0, 15.1), (2, 3.5, 3.0, 28.0, 10.5),
                          (4, 1.75, 4.5, 25.5, 9.9), (5, 1.75, 1.5, 12.2, 4.1)]:
    mx = load[('x', y)]['M'][int(np.argmin(abs(xs-x)))]/b1
    my = load[('y', x)]['M'][int(np.argmin(abs(ys-y)))]/a1
    px, py = plate(x, y)
    print(f"  Point {pt}: Mx {bx:5.1f} / {px:5.1f} / {mx:5.1f}    My {byy:5.1f} / {py:5.1f} / {my:5.1f}")

print(f"\nMax rib torsion = {max(r['T'] for r in load.values()):.2f} kNm, "
      f"max rib shear = {max(r['V'] for r in load.values()):.1f} kN (service loads)")

# ---------- 3) Design of central ribs (book's expressions) ----------
def design(M):
    Mg = 0.54*M
    f_inf, f_sup = M/(eta*Zb), -Mg/Zt              # kPa
    s = f_inf*Zb + f_sup*Zt
    return A*s/(Zt+Zb), Zt*Zb*(f_inf-f_sup)/(A*s), f_inf

for name, M in [('x (book M = 58.5)', 58.5), ('y (book M = 26.3)', 26.3),
                ('x (grillage M)', load[cx]['M'][ix]), ('y (grillage M)', load[cy]['M'][iy])]:
    Preq, ereq, f_inf = design(M)
    print(f"Rib {name:20s} M = {M:5.1f} kNm: P = {Preq:5.0f} kN, e = {ereq*1000:4.0f} mm")
    if name.startswith('y'):
        print(f"{'':25s}with e = 70 mm: P = {A*f_inf*Zb/(Zb+A*ey):.0f} kN")

# ---------- 4) Central-rib stresses from the grillage ----------
print("\nMidspan stresses, MPa (compression +)      top   bottom")
for label, res in [('Transfer (P + dead)', transfer), ('Service (0.85P + dead + live)', service)]:
    for k, i in [(cx, ix), (cy, iy)]:
        N, M = res[k]['N'], res[k]['M'][i]         # N = compression at the i end
        print(f"  {label:30s} {k[0]}-rib {(N/A + M/Zt)/1000:6.2f} {(N/A - M/Zb)/1000:7.2f}")
print(f"Central deflection (up +): transfer {d_tr[(3.5, 6.0)]:.1f} mm, service {d_sv[(3.5, 6.0)]:.1f} mm")

#%% ----------------------------------------------------------
# ---------- 5) Plots ----------
fig = plt.figure(figsize=(14, 14))
a = fig.add_subplot(3, 2, 1)
for y in yr: a.plot([y, y], [0, ax_], 'b')
for x in xr: a.plot([0, by_], [x, x], 'g')
a.plot([0, by_, by_, 0, 0], [0, 0, ax_, ax_, 0], 'k', lw=3)
a.set(title='Rib layout (blue: x-ribs, green: y-ribs)', xlabel='y (m)', ylabel='x (m)', aspect='equal')
a.invert_yaxis()

a = fig.add_subplot(3, 2, 2, projection='3d')
for y in yr: a.plot(xs, np.full_like(xs, y), [d_load[key(x, y)] for x in xs], 'b')
for x in xr: a.plot(np.full_like(ys, x), ys, [d_load[key(x, y)] for y in ys], 'g')
a.set(title='Deflection, dead + live (mm)', xlabel='x (m)', ylabel='y (m)')

for col, (k, s, span, ecc, name) in enumerate([(cx, xs, ax_, ex, 'x'), (cy, ys, by_, ey, 'y')]):
    a = fig.add_subplot(3, 2, 3+col)
    a.plot(s, (212.5 - 4*ecc*1000*(s/span)*(1-s/span)), 'r')
    a.axhline(212.5, c='0.5', ls='-.')
    a.set(title=f'Cable profile, {name}-ribs', ylabel='height above soffit (mm)', xlabel=f'{name} (m)', ylim=(0, 300))
    a.grid(alpha=0.3)
    a = fig.add_subplot(3, 2, 5+col)
    for label, res in [('dead + live', load), ('cable (initial)', pres),
                       ('transfer', transfer), ('service', service)]:
        a.plot(s, res[k]['M'], label=label)
    a.invert_yaxis()
    a.set(title=f'Central {name}-rib moment (kNm, sagging +)', xlabel=f'{name} (m)')
    a.grid(alpha=0.3); a.legend(fontsize=8)
plt.tight_layout()
plt.savefig('example_17_5_results.png', dpi=130)
plt.show()

###################################################################################################
#                >> IN THE NAME OF ALLAH, THE MOST GRACIOUS, THE MOST MERCIFUL <<                 #
#     HINGE-BY-HINGE AND NONLINEAR FIBER-SECTION ANALYSIS OF A PINNED-BASE STEEL PORTAL FRAME:    #
#                            STIFFNESS METHOD VS. OPENSEESPY VERIFICATION                         #
#-------------------------------------------------------------------------------------------------#
#             THIS PYTHON SCRIPT IS WRITTEN BY SALAR DELAVAR GHASHGHAEI (QASHQAI)                 #
#                               E-mail:salar.d.ghashghaei@gmail.com                               #
###################################################################################################
"""
 This python script revisits the rectangular portal frame of Fig. 6.12 (Plastic Design and
 Second-Order Analysis of Steel Frames - W.F. Chen), a pinned-base frame loaded by a vertical
 load P at midspan and a horizontal load 0.4P at the left eaves, by replacing the book's
 mechanism-combination and dummy-load (virtual work) hand solution with two numerical
 approaches. The first is a hinge-by-hinge elastic-perfectly-plastic analysis built on the
 direct stiffness method, where each plastic hinge is modeled by releasing the corresponding
 member end through static condensation and the proportional load is incremented until the
 next critical section reaches its plastic moment Mp. This reproduces the hinge sequence
 (4, then 3), the collapse load Pc = 2.857Mp/L (2029 kN), the moment M2 = +0.143Mp at the
 left eaves, and the collapse deflections delta_3v = 0.263 and delta_4h = 0.523 (Mp*L^2/EI),
 matching the book's dummy-load results (Eqs. 6.7.12 and 6.7.13, last hinge at 3) of
 0.262 and 0.524. The second approach is a nonlinear OpenSeesPy model using force-based
 beam-column elements with a fiber-discretized 200 x 400 mm rectangular steel section and an
 elastic-perfectly-plastic material, driven by displacement control at point 3 under
 proportional loading to capture the complete load-deflection response. The OpenSees
 collapse load lies within about 0.5% of the theoretical value, and the final moment diagram
 (M2 = +0.142Mp, M3 = +1.003Mp, M4 = -1.005Mp) confirms the two-hinge collapse mechanism.
 The script also plots the load-deflection curves for the vertical deflection of point 3 and
 the horizontal deflection of point 4, together with the collapse moment diagrams of both
 methods, so it can serve as a verification benchmark that links classical plastic theory to
 nonlinear finite element practice, and it is easily adapted by changing the column height,
 span, load ratio, section dimensions, or material strength.
 
Rectangular portal frame of Fig. 6.12 (vertical load P at midspan, 0.4P horizontal
at the left eaves), pinned bases, re-done numerically.
 
  Part 1  Hinge-by-hinge (elastic-perfectly-plastic) analysis with the direct
          stiffness method + end releases (static condensation).
  Part 2  OpenSeesPy nonlinear model: force-based beam-column elements,
          rectangular steel fiber section, elastic-perfectly-plastic steel.
  Part 3  Comparison with the book's mechanism method and dummy-load deflections
          (Eqs. 6.7.7-6.7.13) and plots.
 
Node numbers follow the book: 1 (left base) - 2 (left eaves) - 3 (midspan) - 4 (right eaves) - 5 (right base)
Units: kN, m.
"""
# BOOK: Plastic Design and Second-Order Analysis of Steel Frames - W.F. Chen 
'https://link.springer.com/chapter/10.1007/978-1-4613-8428-1_7'
# YOUTUBE VIDEO: Pushover Analysis of Fixed Support Beam with Hinge by Hinge Method in C programming
'https://www.youtube.com/watch?v=Zd0JRMtRBkk&t=34s'    
# YOUTUBE VIDEO: Pushover Analysis of Steel Frame Structures with Hinge by Hinge Method in EXCEL
'https://www.youtube.com/watch?v=UqZxtnJgWWA'    
#%% ----------------------------------------------------------
import numpy as np
import matplotlib.pyplot as plt
import openseespy.opensees as ops
#%% ----------------------------------------------------------
# INPUTS
L   = 4.0            # [m] Column height = half the beam span
bw  = 0.20           # [m] Rectangular section width
Hd  = 0.40           # [m] Rectangular section depth
E   = 200e6          # [kPa] Modulus of Elasticity
fy  = 355e3          # [kPa] Yield Strength
H_RATIO = 0.4        # horizontal load = 0.4 P

A_  = bw * Hd                        # [m^2] Section Area
I_  = bw * Hd**3 / 12                # [m^4] Section Moment of Inertia
EA  = E * A_                         # Section Elastic Axial Rigidity
EI  = E * I_                         # Section Elastic Flextural Rigidity
Mp  = fy * bw * Hd**2 / 4            # Plastic moment, rectangular section
My  = fy * bw * Hd**2 / 6            # Yield moment

Pc_th = (20.0 / 7.0) * Mp / L        # 2.857 Mp/L (book, combined mechanism)
unit = Mp * L**2 / EI                # Mp L^2 / EI, used by the book formulas
print(f"EI = {EI:,.0f} kN.m2 | Mp = {Mp:.1f} kN.m | Mp*L^2/EI = {unit*1000:.2f} mm")
print(f"Book collapse load  Pc = 2.857 Mp/L = {Pc_th:.1f} kN  (H = {H_RATIO*Pc_th:.1f} kN)")

#%% ----------------------------------------------------------
# PART 1 - hinge-by-hinge, direct stiffness method

xy = np.array([[0, 0], [0, L], [L, L], [2*L, L], [2*L, 0]], float)   # nodes 1..5
conn = [(0, 1), (1, 2), (2, 3), (3, 4)]                              # clockwise loop
ndof = 15

def elem_matrices(i, j):
    # Local stiffness (6x6) and transformation T (global->local) of a 2D frame element.
    """
    elem_matrices():
    Builds the 6×6 local stiffness matrix (axial and bending) of a 2D frame element between nodes i and j, plus the rotation matrix T that links global and local axes.
    It handles columns and beams with the same code, because the element angle comes from the node coordinates.
    """
    d = xy[j] - xy[i]; Le = np.hypot(*d); c, s = d / Le
    EAL, c1 = EA / Le, EI / Le**3
    k = np.array([[ EAL, 0, 0, -EAL, 0, 0],
                  [0, 12*c1,  6*Le*c1, 0, -12*c1,  6*Le*c1],
                  [0, 6*Le*c1, 4*Le**2*c1, 0, -6*Le*c1, 2*Le**2*c1],
                  [-EAL, 0, 0,  EAL, 0, 0],
                  [0, -12*c1, -6*Le*c1, 0, 12*c1, -6*Le*c1],
                  [0, 6*Le*c1, 2*Le**2*c1, 0, -6*Le*c1, 4*Le**2*c1]])
    R = np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
    T = np.zeros((6, 6)); T[:3, :3] = R; T[3:, 3:] = R
    return k, T

def release(k, dof):
    # Static condensation of one local end rotation -> zero end moment.
    """
    release():
    Applies static condensation to remove one end rotation from the element stiffness matrix, so the moment at that end stays constant.
    This is how a plastic hinge is modeled in the incremental analysis: after a section reaches Mp, only the extra load goes through the rest of the frame.
    """
    return k - np.outer(k[:, dof], k[dof, :]) / k[dof, dof]

# potential hinges : (element index, released local dof)  ->  where the section moment is read
#   '2' = beam end at node 2,  '3' = beam at midspan,  '4' = beam end at node 4
hinge_release = {"2": (1, 2), "3": (1, 5), "4": (2, 5)}
def section_M(name, f):
    # Tension-inside (sagging) positive moment of each potential hinge, f = list of local end forces.
    """
    section_M():
    Reads the bending moment at one potential hinge (2, 3 or 4) from the element end forces, using the tension-inside-positive convention.
    The code then compares these moments with ±Mp to find which section yields next.
    """
    if name == "2": return -f[1][2]
    if name == "3": return -f[2][2]          # beam, right of node 3
    if name == "4": return  f[2][5]

fixed = [0, 1, 12, 13]                       # base 1 and 5 pinned (u, v)
free = [d for d in range(ndof) if d not in fixed]
F = np.zeros(ndof); F[3*2 + 1] = -1.0; F[3*1 + 0] = H_RATIO   # unit P at node 3 + 0.4 at node 2

hinges, M_tot = [], {"2": 0.0, "3": 0.0, "4": 0.0}
Pk, u_tot = 0.0, np.zeros(ndof)
path = [(0.0, 0.0, 0.0)]                     # (P, delta_3v, delta_4h)
log = []
while True:
    K = np.zeros((ndof, ndof)); kl = []; Ts = []
    for e, (i, j) in enumerate(conn):
        k, T = elem_matrices(i, j)
        for h in hinges:
            if hinge_release[h][0] == e: k = release(k, hinge_release[h][1])
        kl.append(k); Ts.append(T)
        idx = np.r_[3*i:3*i+3, 3*j:3*j+3]
        K[np.ix_(idx, idx)] += T.T @ k @ T
    Kff = K[np.ix_(free, free)]
    if 1.0 / np.linalg.cond(Kff) < 1e-12:    # mechanism
        break
    u = np.zeros(ndof); u[free] = np.linalg.solve(Kff, F[free])
    f = [kl[e] @ (Ts[e] @ u[np.r_[3*i:3*i+3, 3*j:3*j+3]]) for e, (i, j) in enumerate(conn)]
    dM = {n: section_M(n, f) for n in "234"}
    best, who = np.inf, None
    for n in "234":
        if n in hinges: continue
        tgt = np.sign(dM[n]) * Mp if abs(dM[n]) > 1e-12 else Mp
        dP = (tgt - M_tot[n]) / dM[n]
        if 1e-9 < dP < best: best, who = dP, n
    if who is None: break
    for n in "234": M_tot[n] += best * dM[n]
    Pk += best; u_tot += best * u
    hinges.append(who)
    d3v, d4h = -u_tot[7], u_tot[9]
    path.append((Pk, d3v, d4h)); log.append((who, Pk, d3v, d4h))
    print(f"Hinge {len(hinges)} at {who}: P = {Pk:7.1f} kN (P/Pc = {Pk/Pc_th:.3f}) | "
          f"d3v = {d3v*1000:6.2f} mm = {d3v/unit:.3f} MpL2/EI | d4h = {d4h*1000:6.2f} mm = {d4h/unit:.3f} MpL2/EI")
path = np.array(path)
print(f"M2 at collapse = {M_tot['2']/Mp:+.3f} Mp   (book: +0.143 Mp)")
print("Book: d3v = 0.262 (last hinge 3) / 0.119 (last hinge 4) ; d4h = 0.524 (last hinge 3)  [x MpL2/EI]")
print(f"Last hinge formed here = {hinges[-1]}")

# member-end moments at collapse (tension inside +) for the moment-diagram plot
M_nodes_num = np.array([0.0, M_tot["2"], M_tot["3"], M_tot["4"], 0.0])   # at nodes 1,2,3,4,5 (beam sense)
# column moments: left col top = M2, right col top = M4 (both tension-inside positive)
def frame_moment_polyline(M2, M3, M4):
    """
    frame_moment_polyline():
    Returns the four frame members (left column, two beam halves, right column) as coordinate pairs with the moment value at each end.
    The moments at the bases are zero because they are pinned, and the plotting function uses these pairs to draw the diagram.
    """
    DATA = [(np.array([[0, 0], [0, L]]), np.array([0.0, M2])),
            (np.array([[0, L], [L, L]]), np.array([M2, M3])),
            (np.array([[L, L], [2*L, L]]), np.array([M3, M4])),
            (np.array([[2*L, L], [2*L, 0]]), np.array([M4, 0.0]))]


    return DATA
#%% ----------------------------------------------------------
# PART 2 - OpenSeesPy fiber model

def run_opensees(n_el=10, n_ip=5, nfib=80, vmax=0.12, steps=1500):
    """
    run_opensees():
    Builds the OpenSeesPy frame (nodes, pinned bases, rectangular fiber section with steel, force-based elements) and applies P and 0.4P as proportional loads.
    It pushes point 3 down in displacement control and returns the load–deflection history and the element end moments for the plots.
    """
    # Reset model
    ops.wipe()
    ops.model('basic', '-ndm', 2, '-ndf', 3)
    
    # Nodes
    corner = [(0, 0), (0, L), (L, L), (2*L, L), (2*L, 0)]
    ids, nid = [], 0
    for m in range(4):                                   # 4 members, n_el elements each
        p0, p1 = np.array(corner[m], float), np.array(corner[m+1], float)
        for s in range(n_el + (1 if m == 3 else 0)):
            nid += 1; p = p0 + (p1 - p0) * s / n_el
            ops.node(nid, float(p[0]), float(p[1])); ids.append(nid)
    n1, n2, n3, n4, n5 = (ids[k*n_el] for k in range(5))
    
    # Constrains
    ops.fix(n1, 1, 1, 0); ops.fix(n5, 1, 1, 0)           # pinned bases

    ops.uniaxialMaterial('Steel01', 1, fy, E, 0.0001)    # elastic - perfectly plastic
    # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/steel01.html
    
    ops.section('Fiber', 1)
    ops.patch('rect', 1, nfib, 1, -Hd/2, -bw/2, Hd/2, bw/2)
    ops.beamIntegration('Lobatto', 1, 1, n_ip)
    # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/Lobatto.html
    ops.geomTransf('Linear', 1)
    for e in range(4 * n_el):
        ops.element('forceBeamColumn', e + 1, ids[e], ids[e + 1], 1, 1)
        # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/ForceBeamColumn.html

    ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1)
    ops.load(n3, 0.0, -1.0, 0.0)                         # P at node 3
    ops.load(n2, H_RATIO, 0.0, 0.0)                      # 0.4 P at node 2

    ops.system('BandGeneral')
    ops.numberer('RCM')
    # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/RCM.html
    ops.constraints('Plain')
    ops.test('NormDispIncr', 1e-9, 100)
    ops.algorithm('Newton')
    ops.integrator('DisplacementControl', n3, 2, -vmax / steps)
    ops.analysis('Static')

    res = [(0.0, 0.0, 0.0)]
    for zz in range(steps):
        OK = ops.analyze(1)
        if OK != 0:
            ops.algorithm('ModifiedNewton')
            # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/modifiedNewton.html
            OK = ops.analyze(1)
            ops.algorithm('Newton')
            
            if OK != 0: 
                print("OpenSees stopped (convergence)")
                break
        res.append((ops.getTime(), -ops.nodeDisp(n3, 2), ops.nodeDisp(n4, 1)))
        if OK == 0:
            print(f'Step {zz+1} Done.')
            
    # tension-inside moments at the end of the run, along the loop
    xs, M = [], []
    for e in range(4 * n_el):
        f = ops.eleResponse(e + 1, 'localForce')
        # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/eleResponse.html
        xs.append((e, -f[2], f[5]))
    Mi = np.array([[a, b] for _, a, b in xs])            # [M_i, M_j] per element
    return np.array(res), Mi, n_el

res_os, Mi_os, n_el = run_opensees()
Pmax = res_os[:, 0].max()
print(f"\nOpenSees max load = {Pmax:.1f} kN (book {Pc_th:.1f} kN, {100*(Pmax/Pc_th-1):+.2f} %)")
k99 = np.argmax(res_os[:, 0] >= 0.99 * Pc_th)
print(f"OpenSees at 0.99 Pc: d3v = {res_os[k99,1]/unit:.3f}  d4h = {res_os[k99,2]/unit:.3f}  [x MpL2/EI]")

# moment values at the four corners (OpenSees, last step) -> for plotting
M2_os = Mi_os[n_el - 1, 1]; M3_os = Mi_os[2*n_el - 1, 1]; M4_os = Mi_os[3*n_el - 1, 1]
print(f"OpenSees M2/Mp = {M2_os/Mp:+.3f}, M3/Mp = {M3_os/Mp:+.3f}, M4/Mp = {M4_os/Mp:+.3f}")

#%% ----------------------------------------------------------
# PART 3 - plots

def draw_moment(ax, M2, M3, M4, title, scale=0.9):
    inside = {0: np.array([1.0, 0.0]), 1: np.array([0.0, -1.0]),
              2: np.array([0.0, -1.0]), 3: np.array([-1.0, 0.0])}
    for m, (pts, Mv) in enumerate(frame_moment_polyline(M2, M3, M4)):
        ax.plot(pts[:, 0], pts[:, 1], 'k-', lw=3)
        off = scale * L / 2 * (Mv / Mp)[:, None] * inside[m]
        q = pts + off
        ax.plot(q[:, 0], q[:, 1], 'C0-', lw=1.8)
        ax.fill(np.r_[pts[:, 0], q[::-1, 0]], np.r_[pts[:, 1], q[::-1, 1]], 'C0', alpha=.25)
        for p, v in zip(q, Mv):
            if abs(v) > 0.01 * Mp:
                ax.annotate(f"{v/Mp:+.3f}$M_p$", p, fontsize=8, ha='center',
                            xytext=(0, 5), textcoords='offset points')
    for k, (nm, p) in enumerate(zip("12345", xy)):
        ax.annotate(nm, p, fontsize=9, color='r', xytext=(-10, -12), textcoords='offset points')
    ax.set_aspect('equal')
    ax.set_title(title)
    ax.axis('off')

fig, ax = plt.subplots(2, 2, figsize=(14, 10))
# (a) P - delta_3v
ax[0, 0].plot(res_os[:, 1]*1000, res_os[:, 0], lw=2, label="OpenSeesPy (fiber)")
ax[0, 0].plot(path[:, 1]*1000, path[:, 0], 'o--', c='C3', label="Hinge-by-hinge")
for nm, P, d3, d4 in log:
    ax[0, 0].annotate(f"hinge {nm}", (d3*1000, P), textcoords='offset points', xytext=(6, -14), fontsize=9)
ax[0, 0].axhline(Pc_th, c='k', ls=':', label="$P_c$ = 2.857 $M_p$/L")
ax[0, 0].plot(0.262*unit*1000, Pc_th, 'ks', mfc='none', ms=10, label="Book $\\delta_{3v}$ = 0.262 $M_pL^2/EI$")
ax[0, 0].set_xlim(0, 120); ax[0, 0].set_xlabel("$\\delta_{3v}$ [mm]")
ax[0, 0].set_ylabel("P [kN]")
ax[0, 0].set_title("Vertical deflection of point 3")
ax[0, 0].grid(alpha=.3); ax[0, 0].legend(fontsize=8)
# (b) P - delta_4h
ax[0, 1].plot(res_os[:, 2]*1000, res_os[:, 0], lw=2, label="OpenSeesPy (fiber)")
ax[0, 1].plot(path[:, 2]*1000, path[:, 0], 'o--', c='C3', label="Hinge-by-hinge")
ax[0, 1].axhline(Pc_th, c='k', ls=':')
ax[0, 1].plot(0.524*unit*1000, Pc_th, 'ks', mfc='none', ms=10, label="Book $\\delta_{4h}$ = 0.524 $M_pL^2/EI$")
ax[0, 1].set_xlim(0, 200); ax[0, 1].set_xlabel("$\\delta_{4h}$ [mm]")
ax[0, 1].set_ylabel("P [kN]")
ax[0, 1].set_title("Horizontal deflection of point 4")
ax[0, 1].grid(alpha=.3)
ax[0, 1].legend(fontsize=8)
# (c),(d) moment diagrams
draw_moment(ax[1, 0], M_tot["2"], M_tot["3"], M_tot["4"], "M-diagram at collapse - hinge-by-hinge (book: $M_2$ = +0.143 $M_p$)")
draw_moment(ax[1, 1], M2_os, M3_os, M4_os, f"M-diagram - OpenSeesPy (P = {res_os[-1,0]:.0f} kN)")
plt.tight_layout() 
plt.savefig("frame_example_fig_6_12.png", dpi=140)
print("saved figure")

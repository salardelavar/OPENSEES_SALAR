###################################################################################################
#                >> IN THE NAME OF ALLAH, THE MOST GRACIOUS, THE MOST MERCIFUL <<                 #
#        HINGE-BY-HINGE AND NONLINEAR FIBER-SECTION ANALYSIS OF A FIXED-ENDED STEEL BEAM:         #
#                            STIFFNESS METHOD VS. OPENSEESPY VERIFICATION                         #
#-------------------------------------------------------------------------------------------------#
#             THIS PYTHON SCRIPT IS WRITTEN BY SALAR DELAVAR GHASHGHAEI (QASHQAI)                 #
#                               E-mail:salar.d.ghashghaei@gmail.com                               #
###################################################################################################
"""
 This python script revisits Example 6.3.1 (Plastic Design and Second-Order Analysis of Steel Frames - W.F. Chen ), a fixed-ended beam with a concentrated
 load at one-third span, by replacing the book's hand slope-deflection solution with
 two numerical approaches. The first is a hinge-by-hinge elastic-perfectly-plastic
 analysis built on the direct stiffness method, where each plastic hinge is modeled
 by releasing the corresponding beam end through static condensation and the load is
 incremented until the next section reaches its plastic moment Mp. This reproduces the
 collapse sequence (A, B, then C), the collapse load Pc = 9Mp/L, and the deflection under
 the load at collapse (35.5 mm), matching the closed-form result of Eq. 6.3.9 exactly.
 The second approach is a nonlinear OpenSeesPy model using force-based beam-column
 elements with a fiber-discretized 200 × 400 mm rectangular steel section and an
 elastic-perfectly-plastic material, driven by displacement control to capture the complete
 load-deflection response. The OpenSees collapse load lies within about 2% of the
 theoretical value, and the final moment diagram confirms the three-hinge mechanism.
 The script also plots the load-deflection curves, the collapse moment diagram,
 and the section moment-curvature relation, so it can serve as a verification benchmark
 that links classical plastic theory to nonlinear finite element practice, and it is easily
 adapted by changing the span, load position, section dimensions, or material strength.
 
Example 6.3.1 (fixed-ended beam, point load P at L/3) re-done numerically.

  Part 1  Hinge-by-hinge (elastic-perfectly-plastic) analysis with the direct
          stiffness method + end releases (static condensation).
  Part 2  OpenSeesPy nonlinear model: force-based beam-column elements,
          rectangular steel fiber section, elastic-perfectly-plastic steel.
  Part 3  Comparison with the book's closed-form collapse deflections
          (slope-deflection method) and plots.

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
L   = 6.0            # [m] Span
a   = L / 3          # [m] Load position from A
bw  = 0.20           # [m] Rectangular section width
Hd  = 0.40           # [m] Rectangular section depth
E   = 200e6          # [kPa] Modulus of Elasticity (200 GPa)
fy  = 355e3          # [kPa] Yield Strength (355 MPa)

A_  = bw * Hd                        # [m^2] Section Area
I_  = bw * Hd**3 / 12                # [m^4] Section Moment of Inertia
EI  = E * I_                         # Section Elastic Flextural Rigidity
Mp  = fy * bw * Hd**2 / 4            # Plastic moment, rectangular section
My  = fy * bw * Hd**2 / 6            # Yield moment
Pc_th = 3 * Mp / a                   # Collapse load from mechanism = 9Mp/L
print(f"EI = {EI:,.0f} kN.m2 | My = {My:.1f} | Mp = {Mp:.1f} kN.m | shape factor = {Mp/My:.2f}")
print(f"Theoretical collapse load Pc = 9Mp/L = {Pc_th:.1f} kN")

#%% ----------------------------------------------------------
# PART 1 - hinge-by-hinge, direct stiffness method
def beam_k(Lel):
    # 2D Euler-Bernoulli beam, dofs [v_i, th_i, v_j, th_j].
    """
    beam_k(): Builds the 4×4 elastic stiffness matrix of a 2D Euler-Bernoulli beam element (vertical displacement and rotation at each end) from EI and the element length.
    It is the basic building block used to assemble the global stiffness matrix for segments AB and BC.
    """
    c = EI / Lel**3
    return c * np.array([[ 12,    6*Lel,  -12,    6*Lel],
                         [6*Lel, 4*Lel**2, -6*Lel, 2*Lel**2],
                         [-12,  -6*Lel,   12,   -6*Lel],
                         [6*Lel, 2*Lel**2, -6*Lel, 4*Lel**2]])

def release(k, dof):
    # Static condensation of one end rotation (moment at that end = 0).
    """
    release(): Applies static condensation to remove one end rotation from an element stiffness matrix, so the moment at that end becomes zero.
    This is how a plastic hinge is modeled: once a section reaches Mp, its end is released and only the extra load is carried by the remaining structure.
    """
    k = k.copy()
    r = dof
    kk = k - np.outer(k[:, r], k[r, :]) / k[r, r]
    return kk

# nodes A,B,C -> dofs [vA, thA, vB, thB, vC, thC]; elements AB, BC
Ls = [a, L - a]
# moment sign: element end moments from k*u, sagging at B => positive in M_BA..
# We track the end moments of each element: (M_AB, M_BA, M_BC, M_CB)
# 'hinge location' -> (element, local dof of rotation)
hinge_def = {"A": (0, 1), "B": (0, 3), "C": (1, 3)}
# end-moment index in the 4-vector [M_AB, M_BA, M_BC, M_CB]
end_idx = {"A": 0, "B": 1, "C": 3}
# Moment magnitude check at each section (hogging at A,C ; sagging at B):
# use the beam-end moment of the element on the left of B (M_BA) as the B moment
# with flipped sign. Section moment (sagging +): A:-M_AB , B: +(-M_BA)... see below.

def section_moments(f_end):
    # Sagging-positive section moments at A, B, C from element end forces.
    # f = k u  -> [V_i, M_i, V_j, M_j] with M_i, M_j counter-clockwise (+)
    # Sagging moment at left end i of an element = -M_i ; at right end j = +M_j
    """
    section_moments(): Converts the element end forces (from k·u) into sagging-positive bending moments at sections A, B and C.
    This gives one consistent sign convention, so the code can compare each section's moment with ±Mp to find the next hinge.
    """
    MA = -f_end[0][1]
    MB = f_end[0][3]
    MC = f_end[1][3]
    return np.array([MA, MB, MC])

hinges = []              # sequence of hinge names
Pk = 0.0                 # current load
vB_k = 0.0
M_tot = np.zeros(3)      # sagging-positive moments at A,B,C
path_P, path_v = [0.0], [0.0]
hinge_log = []

free_dofs = [2, 3, 5]    # vB, thB, thC are free for the *intact* structure ... (see below)
free_dofs = [2, 3]       # vB, thB   (A fixed; C fixed -> vC=thC=0)
# when hinge at C releases element-2 rotation, thC is still fixed (support) -> fine.

while len(hinges) < 3:
    # assemble with releases
    K = np.zeros((6, 6))
    ks = [beam_k(l) for l in Ls]
    for h in hinges:
        e, d = hinge_def[h]
        ks[e] = release(ks[e], d)
    for e, kel in enumerate(ks):
        idx = np.arange(4) + 2 * e
        K[np.ix_(idx, idx)] += kel
    # reference load: P = 1 downward at B (dof vB = index 2 -> force -1)
    F = np.zeros(6); F[2] = -1.0
    Kff = K[np.ix_(free_dofs, free_dofs)]
    try:
        u = np.zeros(6)
        u[free_dofs] = np.linalg.solve(Kff, F[free_dofs])
    except np.linalg.LinAlgError:
        break
    # unit-load element end forces (with releases)
    fe = [ks[0] @ u[0:4], ks[1] @ u[2:6]]
    dM = section_moments(fe)               # moments per unit P
    # find load increment that brings a non-hinged section to +-Mp
    best, who = np.inf, None
    for i, name in enumerate("ABC"):
        if name in hinges: continue
        # signs: hogging at A and C, sagging at B (use |.|)
        sgn = np.sign(dM[i]) if dM[i] != 0 else 1
        target = sgn * Mp
        dP = (target - M_tot[i]) / dM[i]
        if 0 < dP < best:
            best, who = dP, name
    if who is None:
        break
    M_tot += best * dM
    Pk += best
    vB_k += best * u[2]
    hinges.append(who)
    hinge_log.append((who, Pk, -vB_k))
    path_P.append(Pk); path_v.append(-vB_k)
    print(f"Hinge {len(hinges)} at {who}:  P = {Pk:8.1f} kN  (P/Pc = {Pk/Pc_th:.3f}),  "
          f"deflection under load = {-vB_k*1000:7.2f} mm")

# Book formulas for the deflection under the load B (collapse load, last hinge at X)
d_book = {"A": Mp*L**2/(54*EI), "B": Mp*L**2/(27*EI), "C": 2*Mp*L**2/(27*EI)}
print("\nBook, Eq.(6.3.4/7/9): delta_B at collapse if the last hinge is at A / B / C [mm]:",
      {k: round(v*1000, 2) for k, v in d_book.items()})
print(f"Last hinge in this beam = {hinges[-1]} -> book gives {d_book[hinges[-1]]*1000:.2f} mm, "
      f"numerical hinge-by-hinge gives {-vB_k*1000:.2f} mm")
last = hinges[-1]
# hinge-by-hinge curve ends at mechanism load: extend a bit for plotting
path_P_hh = np.array(path_P); path_v_hh = np.array(path_v)

#%% ----------------------------------------------------------
# PART 2 - OpenSeesPy fiber model

def run_opensees(nel_per_seg=8, n_ip=5, nfib=80, vmax=0.12, steps=1200):
    """
    run_opensees(): Builds the OpenSeesPy model (nodes, fixed supports, rectangular fiber section with elastic-perfectly-plastic steel,
    force-based beam-column elements) and pushes point B down in displacement control.
    It returns the load-deflection history plus the final moment diagram, which the script uses for the plots.
    """
    # Reset model
    ops.wipe()
    ops.model('basic', '-ndm', 2, '-ndf', 3)

    # Nodes
    xs = list(np.linspace(0, a, nel_per_seg + 1)) + \
         list(np.linspace(a, L, int(nel_per_seg * 2) + 1)[1:])
    for i, x in enumerate(xs):
        ops.node(i + 1, float(x), 0.0)
    nB = nel_per_seg + 1                     # node under the load
    
    # Constrains
    ops.fix(1, 1, 1, 1)
    ops.fix(len(xs), 1, 1, 1)

    # material: elastic-perfectly-plastic steel
    ops.uniaxialMaterial('Steel01', 1, fy, E, 0.0)
    # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/steel01.html
    # rectangular fiber section  (y = depth, z = width)
    ops.section('Fiber', 1)
    ops.patch('rect', 1, nfib, 1, -Hd/2, -bw/2, Hd/2, bw/2)
    ops.beamIntegration('Lobatto', 1, 1, n_ip)
    # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/Lobatto.html
    ops.geomTransf('Linear', 1)
    for i in range(len(xs) - 1):
        ops.element('forceBeamColumn', i + 1, i + 1, i + 2, 1, 1)
        # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/ForceBeamColumn.html

    # load: unit vertical force at B, displacement control on vB
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    ops.load(nB, 0.0, -1.0, 0.0)

    ops.system('BandGeneral')
    ops.numberer('RCM')
    # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/RCM.html
    ops.constraints('Plain')
    ops.test('NormDispIncr', 1e-9, 100)
    ops.algorithm('Newton')
    dU = -vmax / steps
    ops.integrator('DisplacementControl', nB, 2, dU)
    ops.analysis('Static')

    P, v = [0.0], [0.0]
    for _ in range(steps):
        OK = ops.analyze(1)
        if OK != 0:
            ops.algorithm('ModifiedNewton')
            # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/modifiedNewton.html
            OK = ops.analyze(1)
            ops.algorithm('Newton')
            if OK != 0:
                print("OpenSees analysis stopped (convergence)")
                break
        lam = ops.getTime()                      # = applied load factor = P
        P.append(lam)
        v.append(-ops.nodeDisp(nB, 2))
    # moment diagram at final state
    xs_m, M_m = [], []
    for e in range(len(xs) - 1):
        f = ops.eleResponse(e + 1, 'localForce')   # [N_i,V_i,M_i,N_j,V_j,M_j]
        # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/eleResponse.html
        xs_m += [xs[e], xs[e + 1]]
        M_m += [-f[2], f[5]]                       # sagging positive
    
    DATA = np.array(P), np.array(v), np.array(xs_m), np.array(M_m)
    return DATA

P_os, v_os, x_m, M_m = run_opensees()
print(f"\nOpenSees max load = {P_os.max():.1f} kN  "
      f"(theory {Pc_th:.1f} kN, diff {100*(P_os.max()/Pc_th-1):+.2f} %)")

#%% ----------------------------------------------------------
# PART 3 - plots

fig, ax = plt.subplots(1, 3, figsize=(17, 5))

# (1) load-deflection
ax[0].plot(v_os*1000, P_os, lw=2, label="OpenSeesPy (fiber, EPP steel)")
ax[0].plot(path_v_hh*1000, path_P_hh, 'o--', c='C3', lw=1.8, label="Hinge-by-hinge (stiffness method)")
for (nm, P, v) in hinge_log:
    ax[0].annotate(f"hinge {nm}", (v*1000, P), textcoords="offset points", xytext=(6, -14), fontsize=9)
ax[0].axhline(Pc_th, c='k', ls=':', label=f"$P_c = 9M_p/L$ = {Pc_th:.0f} kN")
ax[0].plot(d_book[last]*1000, Pc_th, 'ks', ms=9, mfc='none',
           label=f"Book $\\delta_B$ (last hinge {last}) = {d_book[last]*1000:.1f} mm")
ax[0].set_xlabel("Deflection under load, $\\delta_B$ [mm]")
ax[0].set_ylabel("P [kN]")
ax[0].set_title("Load-deflection")
ax[0].grid(alpha=.3)
ax[0].legend(fontsize=8)
ax[0].set_xlim(0, 60)

# (2) moment diagram near collapse (OpenSees, last step) vs mechanism
ax[1].plot(x_m, M_m, 'C0-', lw=2, label=f"OpenSees at P = {P_os[-1]:.0f} kN")
ax[1].axhline(Mp, c='k', ls=':') 
ax[1].axhline(-Mp, c='k', ls=':')
ax[1].plot([0, a, L], [-Mp, Mp, -Mp], 'rs', label="Plastic hinges (A, B, C)")
ax[1].invert_yaxis()
ax[1].set_xlabel("x [m]")
ax[1].set_ylabel("M [kN·m] (sagging +, axis inverted)")
ax[1].set_title("Bending-moment diagram at collapse") 
ax[1].grid(alpha=.3)
ax[1].legend(fontsize=8)

# (3) moment-curvature of the section (analytical) for context
kap_y = fy / E / (Hd/2)
kap = np.linspace(0, 8*kap_y, 400)
def M_kappa(k):
    """
    M_kappa(): Computes the analytical moment-curvature relation of the rectangular section for a given curvature: linear (EI·κ) before yield and a reduced elastic core after yield.
    It approaches Mp = 1.5·My as curvature grows, and it is used only for the third plot.
    """
    ky = kap_y
    if k <= ky: return EI * k
    c = (Hd/2) * ky / k            # half-depth of elastic core
    return fy * bw * (Hd**2/4 - c**2/3)
Mk = np.array([M_kappa(k) for k in kap])
ax[2].plot(kap/kap_y, Mk, lw=2)
ax[2].axhline(My, c='gray', ls='--', label=f"$M_y$ = {My:.0f} kN·m")
ax[2].axhline(Mp, c='k', ls=':', label=f"$M_p$ = {Mp:.0f} kN·m (1.5 $M_y$)")
ax[2].set_xlabel("$\\kappa/\\kappa_y$") 
ax[2].set_ylabel("M [kN·m]")
ax[2].set_title(f"Rectangular section {bw*1000:.0f}x{Hd*1000:.0f} mm, $f_y$={fy/1e3:.0f} MPa")
ax[2].grid(alpha=.3); ax[2].legend(fontsize=8)

plt.tight_layout()
plt.savefig("beam_example_6_3_1.png", dpi=150)
print("saved figure")

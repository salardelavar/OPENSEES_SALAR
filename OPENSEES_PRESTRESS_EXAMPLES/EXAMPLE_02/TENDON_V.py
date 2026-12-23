#######################################################################################################
#                 >> IN THE NAME OF ALLAH, THE MOST GRACIOUS, THE MOST MERCIFUL <<                    #
#   EXACT-SLOPE EQUIVALENT-LOAD ANALYSIS OF A V-PROFILE PRESTRESSED CONCRETE BEAM USING OPENSEESPY    #
#-----------------------------------------------------------------------------------------------------#
#                 THIS PYTHON SCRIPT IS WRITTEN BY SALAR DELAVAR GHASHGHAEI (QASHQAI)                 #
#                                  E-mail:salar.d.ghashghaei@gmail.com                                #
#######################################################################################################
"""
 This script is a linear-elastic, equivalent-load analysis of a 10 m simply supported
 prestressed beam (500 x 3000 mm, f'c = 25 MPa) with a V-shaped tendon, deviated at
 midspan and carrying a constant 3000 kN. The exact tendon slopes are retained. The
 tendon becomes forces P cos θ and P sin θ with end moments Pe cos θ at the anchorages,
 and at the deviator an upward force of about 1397 kN, a horizontal force of 53 kN
 and the moment caused by its eccentricity. The straight tendon legs have no curvature
 and therefore apply no distributed load. The model uses 200 elastic beam-column
 elements. Self-weight plus 20 kN/m imposed load (57.5 kN/m in total) is applied as
 an element load. Prestress, external load and their combination are run separately,
 giving N, V, M, rotation and deflection, with statics checks on midspan moment and
 UDL deflection.

 Structurally, the prestress is self-equilibrated and produces no support reactions in
 this determinate beam. The primary moment is P y cos θ. Just left of midspan it is
 -2353 kNm, against +719 kNm from the external load, leaving a net hogging moment of
 -1635 kNm and about 0.27 mm of camber. With about 2942 kN of axial compression,
 gross-section theory gives about 0.22 MPa tension at the top and 4.14 MPa compression
 at the bottom. These are conceptual results, not a design: losses, creep, shrinkage,
 cracking and load factors are ignored, and with L/h = 3.3 the member is deep, so shear
 deformation and disturbed regions at the anchorages and deviator matter.

 Assumes constant P (no friction/losses), linear elastic concrete, small deflections.
 Units: kN, m.
"""
# WIKIPEDIA: Prestressed concrete
'https://en.wikipedia.org/wiki/Prestressed_concrete'
# LECTURE NOTES: PRESTRESSED CONCRETE STRUCTURES
'https://rgmcet.edu.in/assets/img/departments/CIVIL/materials/R15/3-2/PSC/PSC%20UNIT%204.pdf'
# BOOK: BRIDGE DECK ANALYSIS - Eugene J. OBrien and Damien L. Keogh - CRC Press - 2th Ed
# BOOK: Prestressed Concrete-N. Krishna Raju- Mcgraw Hill - 4th Ed - 2007
# BOOK: Design of Concrete Structures - Darwin D. - Mcgraw Hill - 17th ed - 2025
# YOUTUBE: Prestressed Concrete Design - 1 - Introduction - David Garber
'https://www.youtube.com/watch?v=BvsgybgzB2w'
# YOUTUBE:; Lec-01_Introduction of Prestressed Concrete | Design of Prestressed concrete Structures |Civil Engg
'https://www.youtube.com/watch?v=PtTXPjCBTRk&list=PLmRuqPJhrsb5bO-AzYd5FXpxanomhYFGD'
# YOUTUBE: Prestressed Concrete (Introduction) PC1 - Rabin Tuladhar
'https://www.youtube.com/watch?v=l9JybDuHcG4&list=PLH_dpfeSyOFp5yP0z7nueXIZf81e95oyY'
#%% ----------------------------------------------------------
import numpy as np
import openseespy.opensees as ops

# Inputs
L = 10.0          # [m] Span of the simply supported beam between supports A and B (m).
eA = 0.20         # [m] Tendon eccentricity at end A, measured from the beam's centroidal axis, positive upwards.
eB = 0.60         # [m] Tendon eccentricity at end B, using the same sign convention.
s = 1.2           # [m] Tendon sag at midspan, measured vertically below the straight chord joining the two anchorages.
P = 3000.0        # [kN] Tendon prestressing force, taken as constant along its length with no losses.
fc = 25.0                     # [MPa] Specified concrete cylinder compressive strength, f′c
Ec = 4700*np.sqrt(fc)*1000    # [kN/m2] Concrete elastic modulus from the ACI 318 formula for normal-weight concrete, converted from MPa to kN/m²
b = 0.5           # [m] Width of the rectangular cross-section
h = 3.0           # [m] Depth of the cross-section
A = b*h           # [m²] Gross cross-sectional area
I = b*h**3/12     # [m⁴] Gross second moment of area about the horizontal centroidal axis
n = 200           # Number of elements
g_sw = 25.0*A     # [kN/m] Self-weight
q_imp = 20.0      # [kN/m] Imposed load (assumed: change as needed)
w_ext = g_sw + q_imp   # [kN/m] downward, unfactored

ELE_TYPE = 'ElasticTimoshenkoBeam' # OR 'elasticBeamColumn'

y   = lambda x: eA + (eB-eA)*x/L - s*(1 - np.abs(2*x/L - 1))
"""
y(x)
Returns the tendon eccentricity at position x, measured from the centroidal axis (positive up).
It is the straight chord from eA to eB minus a V-shaped drop that reaches s at midspan.
"""
dy  = lambda x: (eB-eA)/L + np.where(x < L/2, -2*s/L, 2*s/L)
"""
dy(x)
Returns the tendon slope, which is constant on each side of midspan (−0.20 and +0.28).
The jump at L/2 is why a concentrated deviator force replaces a distributed load.
"""
COS = lambda x: 1/np.sqrt(1 + dy(x)**2)        # exact
"""
COS(x)
Returns the exact cosine of the tendon angle, 1/√(1 + y′²).
It gives the horizontal component of P without the small-slope approximation.
"""
SIN = lambda x: dy(x)*COS(x)                   # exact
"""
SIN(x)
Returns the exact sine of the tendon angle, y′·cos θ.
It gives the vertical component of P at the anchorages and deviator.
"""

thA, thB = np.arctan(dy(0)), np.arctan(dy(L))
anchorA = np.array([ P*COS(0),  P*SIN(0), -eA*P*COS(0)])   # Fx, Fy, Mz
anchorB = np.array([-P*COS(L), -P*SIN(L),  eB*P*COS(L)])

#%% ----------------------------------------------------------
# OpenSeesPy model: one function, run for each load case
X = np.linspace(0, L, n+1)
c1, c2 = COS(0), COS(L)
Fx, Fy = P*(c2-c1), P*(SIN(L)-SIN(0))          # deviator force on beam
deviator = np.array([Fx, Fy, -y(L/2)*Fx])

def OPENSEES_FUN(prestress, external, ELE_TYPE):
    """
    OPENSEES_FUN()
    Builds the beam model, applies the anchorage and deviator loads and/or the UDL, and runs a linear static analysis.
    It returns N, V, M, rotations, vertical displacements and support reactions.
    """
    # Reset model
    ops.wipe()
    ops.model('basic', '-ndm', 2, '-ndf', 3)
    
    # Nodes
    for i, x in enumerate(X):
        ops.node(i+1, float(x), 0.0)
        
    # Constrains    
    ops.fix(1, 1, 1, 0)
    ops.fix(n+1, 0, 1, 0)
    ops.geomTransf('Linear', 1)
    for i in range(n):
        if ELE_TYPE == 'elasticBeamColumn':
            ops.element('elasticBeamColumn', i+1, i+1, i+2, A, float(Ec), I, 1)
            # INFO LINK: https://openseespydoc.readthedocs.io/en/stable/src/elasticBeamColumn.html
    
        if ELE_TYPE == 'ElasticTimoshenkoBeam':
            nu = 0.2              # [-] Poisson's ratio of concrete
            G  = Ec/(2*(1+nu))    # [kN/m2] Shear modulus
            kappa = 5/6           # [-] Shear correction factor, rectangular section
            Avy = kappa*A         # [m2] Effective shear area
            ops.element('ElasticTimoshenkoBeam', i+1, i+1, i+2,
            float(Ec), float(G), A, I, float(Avy), 1)
            # https://openseespydoc.readthedocs.io/en/latest/src/ElasticTimoshenkoBeam.html
            
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    if prestress:
        ops.load(1, *map(float, anchorA))
        ops.load(n+1, *map(float, anchorB))
        ops.load(n//2+1, *map(float, deviator))
        
    if external:
        for i in range(n):
            ops.eleLoad('-ele', i+1, '-type', '-beamUniform', -w_ext)
            # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/eleload.html
    ops.system('BandGeneral')
    ops.numberer('Plain')
    ops.constraints('Plain')
    ops.integrator('LoadControl', 1.0) # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/loadControl.html
    ops.algorithm('Linear')            # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/linearAlgo.html
    ops.analysis('Static')
    OK = ops.analyze(1)
    if OK == 0:
        ops.reactions()
        f = np.array([ops.eleResponse(i+1, 'localForce') for i in range(n)])
    pairs = lambda a, b: np.column_stack([a, b]).ravel()
    """
    pairs()
    Interleaves the i-end and j-end values of all elements into one array.
    This preserves the jumps in the N, V and M diagrams at the deviator.
    """
    
    DATA = dict(
        N=pairs(-f[:, 0], f[:, 3]),        # tension +
        V=pairs(f[:, 1], -f[:, 4]),        # V = dM/dx
        M=pairs(-f[:, 2], f[:, 5]),        # sagging +
        rot=np.array([ops.nodeDisp(i+1, 3) for i in range(n+1)])*1000,   # mrad, CCW +
        v=np.array([ops.nodeDisp(i+1, 2) for i in range(n+1)])*1000,     # mm, up +
        R=(ops.nodeReaction(1, 1), ops.nodeReaction(1, 2), ops.nodeReaction(n+1, 2)))
        
    return DATA

cases = {"Prestress": OPENSEES_FUN(True, False, ELE_TYPE),
         "External UDL": OPENSEES_FUN(False, True, ELE_TYPE),
         "Combined": OPENSEES_FUN(True, True, ELE_TYPE)}
xs = np.column_stack([X[:-1], X[1:]]).ravel()

#%% ----------------------------------------------------------
# Results and checks
for name, r in cases.items():
    Rx, RA, RB = (0.0 if abs(k) < 1e-6 else k for k in r["R"])
    print(f"{name:13s} Rx={Rx:.1f} RA={RA:.1f} RB={RB:.1f} kN | "
          f"N mid={r['N'][n-1]:.0f}/{r['N'][n]:.0f} kN, M mid={r['M'][n-1]:.1f}/{r['M'][n]:.1f} kNm, v mid={r['v'][n//2]:.4f} mm, "
          f"rot A={r['rot'][0]:.4f}, rot B={r['rot'][-1]:.4f} mrad, Vmax={np.abs(r['V']).max():.0f} kN")
print("check M mid combined (left, right):", P*c1*y(L/2) + w_ext*L**2/8, P*c2*y(L/2) + w_ext*L**2/8)
print("check v mid UDL     :", -5*w_ext*L**4/(384*Ec*I)*1000)

#%% ----------------------------------------------------------
# Plot
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

xx = np.linspace(0, L, 400)
R = [ops.nodeReaction(1, 1), ops.nodeReaction(1, 2), ops.nodeReaction(n+1, 2)]
R = [0.0 if abs(r) < 1e-6 else r for r in R]
fig, ax = plt.subplots(3, 1, figsize=(11, 12), sharex=True,
                       gridspec_kw={"height_ratios": [1.3, 1.5, 1]})

def supports(a, yb, d):
    """
    supports()
    Draws the support symbols on axis a, at a distance d below level yb.
    A triangle marks the pin at A and a circle marks the roller at B.
    """
    a.plot(0, yb-d, "^", ms=16, c="k")
    a.plot(L, yb-d, "o", ms=14, c="k")

def arrow(a, tail, head, color="k"):
    """
    arrow()
    Draws an arrow from tail to head on axis a.
    It is used to show the deviator and anchorage forces.
    """
    a.annotate("", xy=head, xytext=tail,
               arrowprops=dict(arrowstyle="-|>", color=color, lw=2))

a = ax[0]
a.add_patch(Rectangle((0, -h/2), L, h, fc="0.93", ec="k"))
a.axhline(0, ls="-.", c="0.5", lw=1)
a.plot(xx, y(xx), "r", lw=2.5); a.plot([0, L], [eA, eB], "k--", lw=1)
supports(a, -h/2, 0.2)
a.text(0.3, eA+0.35, f"θA = {np.degrees(thA):.1f}°")
a.text(L-1.7, eB+0.55, f"θB = {np.degrees(thB):.1f}°")
a.set_ylim(-2.8, 2.5); a.set_title("Beam and tendon profile (m)")

a = ax[1]
a.plot([0, L], [0, 0], "k", lw=4)
arrow(a, (L/2, -1.8), (L/2, 0), "tab:blue")
a.text(L/2, -2.3, f"Deviator: V = {Fy:.0f} kN up\nH = {abs(Fx):.0f} kN towards A\nM = {abs(deviator[2]):.0f} kNm clockwise", ha="center", color="tab:blue")
for x0, F, lab, sg in ((0, anchorA, "A", 1), (L, anchorB, "B", -1)):
    arrow(a, (x0-sg*1.3, 0), (x0, 0), "tab:red")
    arrow(a, (x0, 1.5), (x0, 0), "tab:red")
    a.text(x0, 1.65, f"{lab}: V = {abs(F[1]):.0f} kN ↓\nH = {abs(F[0]):.0f} kN\nM = {abs(F[2]):.0f} kNm",
           ha="center", va="bottom", color="tab:red")
supports(a, 0, 0.18)
a.text(0, -2.55, f"Rx = {R[0]:.0f} kN\nRy = {R[1]:.0f} kN", ha="center")
a.text(L, -2.55, f"Ry = {R[2]:.0f} kN", ha="center")
a.set_ylim(-2.8, 3.1); a.set_yticks([])
a.set_title("Equivalent loads (blue: deviator, red: anchorages) and support reactions")

a = ax[2]
Md = P*np.where(xx < L/2, c1, c2)*y(xx)
a.fill_between(xx, Md, alpha=0.3, color="tab:green") 
a.plot(xx, Md, c="tab:green")
a.axhline(0, c="k", lw=1)
a.invert_yaxis()
a.set_title("Bending moment (kNm, sagging +)")
a.set_xlabel("x (m)")
a.set_xlim(-2, L+2)
plt.tight_layout()
plt.savefig("tendon_v_loads.png", dpi=150)
plt.show()

# ----------------------------------------------------------

fig, ax = plt.subplots(6, 1, figsize=(11, 19), sharex=True)
a = ax[0]
a.plot([0, L], [0, 0], "k", lw=4, label="beam")
a.plot(X, y(X), "r", lw=2, label="tendon")
for x in np.linspace(0, L, 21):
    a.annotate("", xy=(x, 0.05), xytext=(x, 0.8), arrowprops=dict(arrowstyle="-|>"))
a.plot([0, L], [0.8, 0.8], "k")
a.annotate("", xy=(L/2, 0), xytext=(L/2, -1.0), arrowprops=dict(arrowstyle="-|>", color="r", lw=2))
a.text(L/2+0.2, -1.1, f"deviator {Fy:.0f} kN up", color="r")
a.text(L/2, 0.95, f"w = {w_ext:.0f} kN/m", ha="center")
a.plot(0, -0.12, "k^", ms=14); a.plot(L, -0.12, "ko", ms=12)
R = cases["Combined"]["R"]
a.text(0, -0.55, f"RA = {R[1]:.0f} kN", ha="center")
a.text(L, -0.55, f"RB = {R[2]:.0f} kN", ha="center")
a.set_ylim(-1.4, 1.4); a.set_title("Beam, tendon, external load and reactions")
a.legend(loc="lower left", bbox_to_anchor=(0.12, 0))

panels = [("N", "Axial force N (kN, tension +)", xs),
          ("V", "Shear force V (kN)", xs),
          ("M", "Bending moment M (kNm, sagging +, drawn on tension side)", xs),
          ("rot", "Rotation (mrad, CCW +)", X),
          ("v", "Vertical displacement (mm, up +)", X)]
style = {"Prestress": ("tab:red", "--"), "External UDL": ("tab:blue", "--"), "Combined": ("k", "-")}
for a, (key, title, x) in zip(ax[1:], panels):
    for name, r in cases.items():
        col, ls = style[name]
        a.plot(x, r[key], color=col, ls=ls, label=name)
    a.fill_between(x, cases["Combined"][key], color="0.85")
    a.axhline(0, c="k", lw=0.8); a.set_title(title); a.grid(alpha=0.3)
    a.legend(fontsize=8)
ax[3].invert_yaxis()
ax[-1].set_xlabel("x (m)")
plt.tight_layout()
plt.savefig("tendon_v_diagrams.png", dpi=130)   # save BEFORE show
plt.show()

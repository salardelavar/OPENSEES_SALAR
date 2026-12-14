###################################################################################################
#                >> IN THE NAME OF ALLAH, THE MOST GRACIOUS, THE MOST MERCIFUL <<                 #
#               CYCLIC RESPONSE OF A TWO-SPRING SEISMIC ISOLATOR USING OPENSEESPY                 #
#-------------------------------------------------------------------------------------------------#
# Original Tcl: K. Ryan, November 22, 2005                                                        #
# Modified to Python Version : Salar Delavar Ghashghaei (Qashqai) December 14, 2026               #
# SDOF isolator under a rigid mass, pseudo-static sinusoidal lateral force.                       #
# Units: cm; unit mass.                                                                           #
#-------------------------------------------------------------------------------------------------#
#             THIS PYTHON SCRIPT IS WRITTEN BY SALAR DELAVAR GHASHGHAEI (QASHQAI)                 #
#                               E-mail:salar.d.ghashghaei@gmail.com                               #
###################################################################################################
"""
 A single-degree-of-freedom seismic isolator supporting a rigid mass was modelled in
 OpenSeesPy, using a zero-length element with the two-spring isolator section
 (`Isolator2spring`), which accounts for coupling between lateral and vertical response.
 After applying gravity load, the isolator was subjected to 1.5 cycles of pseudo-static
 sinusoidal lateral force, with P/Pcr = 0.001, P/Po = 0.25 and a post-yield period
 of 2.5 s. The analysis converged over all steps and produced a peak lateral displacement
 of about ±20.2 cm at a force-to-weight ratio of 0.152. The hysteresis loop was essentially
 bilinear, indicating negligible P-Δ effects at this low P/Pcr, while the axial-load-dependent
 strength reduced the yield force from a nominal 104.5 to 23.1. Vertical-lateral coupling
 was present but very small, so further analyses at higher P/Pcr are needed to assess the
 isolator's nonlinear behaviour as it approaches its critical load.
"""
# REPORT: EARTHQUAKE ENGINEERING RESEARCH AT BERKELEY - 1988
'https://nehrpsearch.nist.gov/static/files/NSF/PB91210864.pdf'
# OPENSEES USER MANUAL PAGE 197
'https://opensees.berkeley.edu/OpenSees/manuals/usermanual/OpenSeesCommandLanguageManualJune2006.pdf'
#%% -------------------------------------------------
import matplotlib.pyplot as plt
import numpy as np
import openseespy.opensees as ops
import ANALYSIS_FUNCTION as S02
#%% -------------------------------------------------
# Parameters
g = 982.0
Tb = 2.5                     # period associated with second stiffness k2o
PPcr = 0.001                 # P/Pcr
PPo = 0.25                   # P/Po
M = 1.0                      # unit mass
S = 20.0                     # bearing shape factor
uy = 1.0                     # yield displacement
mu = 0.1                     # strength coefficient

MAX_ITERATIONS = 5000        # Convergence iteration for test
MAX_TOLERANCE = 1.0e-6       # Convergence tolerance for test  
ANA_STEP = 1500              # Analysis steps

wb = 2.0 * np.pi / Tb        # Circular frequency of the isolated system for the target period Tb
k2o = wb**2 * M              # Nominal post-yield lateral stiffness, from k = ω²M.
Fyo = mu * M * g + k2o * uy  # Nominal yield force, the characteristic strength μW plus the k₂ force at yield.
k1 = Fyo / uy                # Initial elastic lateral stiffness.
kvo = 6.0 * S**2 * k2o       # Nominal vertical stiffness, estimated from the shape factor S.
Pcr = M * g / PPcr           # Critical buckling load, back-calculated from the chosen P/Pcr
Pe = 50.0 * Pcr              # Euler (flexural) buckling load of the bearing, assumed as 50 Pcr.
Ps = Pcr / 50.0              # Shear rigidity of the bearing, chosen so that Pcr = √(Ps·Pe).
hb = Ps / k2o                # Equivalent height of the two-spring model, from k = Ps/h
Po = M * g / PPo             # Reference axial load controlling strength degradation, Fy = Fyo(1 − e^(−P/Po)).
#%% -------------------------------------------------
# Model

# Reset model
ops.wipe()
ops.model("basic", "-ndm", 2, "-ndf", 3)
# Nodes
ops.node(1, 0.0, 0.0)
ops.node(2, 0.0, 0.0)
# Constrains
ops.fix(1, 1, 1, 1)
ops.fix(2, 0, 0, 1)     # isolator restrained against rotation


ops.section("Isolator2spring", 1, MAX_TOLERANCE, k1, Fyo, k2o, kvo, hb, Pe, Po)
# INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/isolatorsection.html
ops.element("zeroLengthSection", 1, 1, 2, 1)
# INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/zeroLengthSection.html
#%% -------------------------------------------------
# Gravity
P = M * g
ops.timeSeries("Linear", 1)
ops.pattern("Plain", 1, 1)
ops.load(2, 0.0, -P, 0.0)

ops.system("BandSPD")
# INFO LINK: https://opensees.github.io/OpenSeesDocumentation/user/manual/analysis/system/BandSPD.html
ops.constraints("Plain")
ops.numberer("Plain")
ops.test("EnergyIncr", MAX_TOLERANCE, MAX_ITERATIONS)
# INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/energyIncr.html
ops.algorithm("Newton")
ops.integrator("LoadControl", 0.1, 1, 0.1, 0.1)
ops.analysis("Static")
if ops.analyze(10) != 0:
    raise RuntimeError("Gravity analysis failed")
    
ops.loadConst("-time", 0.0)
# INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/loadConst.html
uv_gravity = ops.nodeDisp(2, 2)

#%% -------------------------------------------------
# Cyclic lateral load
k2oest = k2o * (1.0 - PPcr**2)              # degraded post-yield stiffness
Fyoest = Fyo * (1.0 - np.exp(-PPo))         # degraded yield strength
Fu = Fyoest + k2oest * 20.0                 # targets roughly 20 cm

ops.timeSeries("Trig", 2, 0.0, 1.5, 1.0)    # tStart, tEnd, period
# INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/trigTs.html
ops.pattern("Plain", 2, 2)
ops.load(2, Fu, 0.0, 0.0)

ops.wipeAnalysis()
# INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/wipeAnalysis.html
ops.recorder("Node", "-file", "Node2.txt", "-node", 2, "-dof", 1, "disp")
# INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/nodeRecorder.html
ops.recorder("Element", "-file", "Elem1.txt", "-ele", 1, "force")
# INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/elementRecorder.html

ops.system("BandGeneral")
ops.constraints("Plain")
ops.numberer("Plain")
ops.test("EnergyIncr", MAX_TOLERANCE, MAX_ITERATIONS)
ops.algorithm("Newton")
# INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/newton.html
ops.integrator("LoadControl", 0.01, 1, 0.001, 0.1)
ops.analysis("Static")

t, u, uv, V, N = [0.0], [0.0], [uv_gravity], [0.0], [P]
for step in range(ANA_STEP):
    OK = ops.analyze(1)
    if OK != 0:
        S02.ANALYSIS(OK, 1, MAX_TOLERANCE, MAX_ITERATIONS) # CHECK THE ANALYSIS
        print(f"Analysis stopped at step {step + 1}, t = {ops.getTime():.4f}")
    f = ops.eleResponse(1, "force")          # global forces at both nodes
    # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/eleResponse.html
    t.append(ops.getTime())
    u.append(ops.nodeDisp(2, 1))
    uv.append(ops.nodeDisp(2, 2))
    V.append(f[3])
    N.append(-f[4])

ops.printModel("-ele", 1)
# INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/printModel.html
ops.printModel("-node", 2)
ops.wipe()                                   # flush recorder files

t, u, uv, V, N = map(np.array, (t, u, uv, V, N))
print(f"steps={len(t) - 1}  final t={t[-1]:.4f}  Fu={Fu:.2f}")
print(f"u:  {u.min():.3f} to {u.max():.3f} cm")
print(f"V:  {V.min():.2f} to {V.max():.2f}")
print(f"N:  {N.min():.2f} to {N.max():.2f}")
print(f"uv: gravity {uv_gravity:.4f}, range {uv.min():.4f} to {uv.max():.4f} cm")

#%% -------------------------------------------------
# Plots
fig, ax = plt.subplots(2, 2, figsize=(12, 9))
series = [
    (ax[0, 0], u, V / P, "Lateral displacement (cm)", "V / P", "Lateral hysteresis"),
    (ax[0, 1], u, (uv - uv_gravity) * 1e5, "Lateral displacement (cm)",
     "Change in vertical disp. (1e-5 cm)",
     "Vertical-lateral coupling (after gravity)"),
    (ax[1, 0], t, u, "Pseudo-time", "Lateral displacement (cm)", "Displacement history"),
    (ax[1, 1], t, V / P, "Pseudo-time", "V / P", "Lateral force history"),
]
for a, x, y, xl, yl, title in series:
    a.plot(x, y, color='purple', lw=4)
    a.set(xlabel=xl, ylabel=yl, title=title)
    a.grid(alpha=0.3)
fig.suptitle(f"Iso2spring isolator  (P/Pcr = {PPcr}, P/Po = {PPo}, Tb = {Tb} s)")
fig.tight_layout()
fig.savefig("Iso2spring_results.png", dpi=150)
plt.show()

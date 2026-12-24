#######################################################################################################
#                 >> IN THE NAME OF ALLAH, THE MOST GRACIOUS, THE MOST MERCIFUL <<                    #
#           FINDING REQUIRED DEPTH OF A PARABOLICALLY PRESTRESSED BEAM USING OPENSEESPY               #
#-----------------------------------------------------------------------------------------------------#
#                 THIS PYTHON SCRIPT IS WRITTEN BY SALAR DELAVAR GHASHGHAEI (QASHQAI)                 #
#                                  E-mail:salar.d.ghashghaei@gmail.com                                #
#######################################################################################################
"""
OpenSeesPy Analysis and Iterative Sizing Procedure
--------------------------------------------------
This Python script determines the minimum required depth Hd of a simply
supported rectangular concrete beam that carries both self-weight and an
imposed uniform load while being prestressed by a parabolic tendon. The
governing criterion is that the extreme-fiber tensile stress under the
combined (prestress + external) moment must not exceed the modulus of
rupture fr = 0.7*sqrt(f'c). Because the self-weight moment depends on the
unknown depth, an iterative solution is performed: an initial guess of Hd
is supplied, OpenSeesPy builds a Timoshenko beam model, applies the
equivalent distributed forces that arise from the curved prestressing
tendon together with the total gravity load, extracts the peak absolute
moment, and updates the depth from the closed-form expression
Hd = sqrt(6*Mmax/(Bw*fr)) until convergence. Once the depth is known,
three load cases (prestress only, external load only, and the combination)
are re-analysed so that axial force, shear, moment and deflection diagrams
can be compared; a final stress check that includes the beneficial axial
compression from prestress is also reported.

Results Interpretation and Visualisation
----------------------------------------
The script prints the converged depth (rounded up to a practical 50 mm
increment), the residual of the design equation, mid-span camber, minimum
cover to the tendon, and the maximum tensile stress that actually occurs
when the prestressing force is taken into account. Five plots are
generated: a capacity-versus-demand curve that confirms the iterative
solution, the geometry of the beam and the parabolic tendon, and the
bending-moment, shear-force and deflection diagrams for the three load
cases. Together these outputs allow a designer to verify both the
serviceability limit state against cracking and the overall structural
response of the prestressed member.

----------------------------------------
Required depth Hd of a parabolically prestressed beam (OpenSeesPy), units: kN, m.
Criterion:  -fr*(Ie/c) + Mmax = 0,  c = Hd/2,  Ie = Bw*Hd^3/12,  fr = 0.7*sqrt(f'c) [MPa]
so          Hd = sqrt(6*Mmax/(Bw*fr))
Mmax = largest |M| of the combined case; it depends on Hd through self-weight, so iterate.
Note: the criterion ignores the axial compression from prestress (see final check).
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
import matplotlib.pyplot as plt

L = 15.0          # [m] Span of the simply supported beam between supports A and B (m).
eA = 0.20         # [m] Tendon eccentricity at end A, measured from the beam's centroidal axis, positive upwards.
eB = 0.60         # [m] Tendon eccentricity at end B, using the same sign convention.
s = 1.2           # [m] Tendon sag at midspan, measured vertically below the straight chord joining the two anchorages.
P = 3000.0        # [kN] Tendon prestressing force, taken as constant along its length with no losses.
fc = 25.0                     # [MPa] Specified concrete cylinder compressive strength, f′c
Ec = 4700*np.sqrt(fc)*1000    # [kN/m^2] Concrete elastic modulus from the ACI 318 formula for normal-weight concrete, converted from MPa to kN/m²
fr = 0.7*np.sqrt(fc)*1000     # [kN/m^2] Modulus of rupture of concrete: the flexural tensile strength, or the tensile stress at the extreme fibre at which a plain section is expected to crack in bending.

Bw = 0.5          # [m] Width of the rectangular cross-section
q_imp = 20.0      # [kN/m] Imposed load (assumed: change as needed)
gamma = 25.0      # [kN/m] Self-weight
n = 200           # Number of elements

X = np.linspace(0, L, n+1)
gp, gw = np.polynomial.legendre.leggauss(8)

y   = lambda x: eA + (eB-eA)*x/L - 4*s*(x/L - (x/L)**2)
"""
y(x)
Returns the tendon eccentricity at position x, measured from the centroidal axis (positive up).
It is the straight chord from eA to eB minus a parabolic sag s.
"""
dy  = lambda x: (eB-eA)/L - 4*s*(1/L - 2*x/L**2)
"""
dy(x)
Returns the tendon slope at position x.
It sets the tendon inclination used in all the force components.
"""
d2y = 8*s/L**2
COS = lambda x: 1/np.sqrt(1 + dy(x)**2)
"""
COS(x)
Returns the exact cosine of the tendon angle, 1/√(1 + y′²).
It resolves P into components without the small-slope approximation.
"""
wx  = lambda x: -P*dy(x)*d2y*COS(x)**3
"""
wx(x)
Returns the horizontal load from the tendon on the concrete per unit horizontal length.
It equals −P·y′·y″·cos³θ, positive towards B.
"""
wy  = lambda x:  P*d2y*COS(x)**3
"""
wy(x)
Returns the vertical load from the tendon on the concrete per unit horizontal length.
It equals P·y″·cos³θ, positive upward.
"""

def OPENSEESPY_ANALYZE_FUN(Hd, prestress=True, external=True):
    """
    OPENSEESPY_ANALYZE_FUN()
    Builds the beam for depth Hd, applies the selected loads and runs a linear static analysis.
    It returns N, V, M, deflections, area A, section modulus Z and total load w.
    """
    A, I = Bw*Hd, Bw*Hd**3/12
    w = gamma*A + q_imp
    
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
    G = Ec/(2*1.2)
    for i in range(n):
        ops.element('ElasticTimoshenkoBeam', i+1, i+1, i+2,
                    float(Ec), float(G), float(A), float(I), float(5/6*A), 1)
        # https://openseespydoc.readthedocs.io/en/latest/src/ElasticTimoshenkoBeam.html
        
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    if prestress:
        for i, xi in enumerate(X):
            a, c = max(xi - L/n/2, 0), min(xi + L/n/2, L)
            q, W = (a+c)/2 + (c-a)/2*gp, (c-a)/2*gw
            F = np.array([np.sum(W*wx(q)), np.sum(W*wy(q)),
                          np.sum(W*((q-xi)*wy(q) - y(q)*wx(q)))])
            if i == 0: F += P*COS(0)*np.array([1, dy(0), -eA])
            if i == n: F -= P*COS(L)*np.array([1, dy(L), -eB])
            ops.load(i+1, *map(float, F))
    if external:
        for i in range(n):
            ops.eleLoad('-ele', i+1, '-type', '-beamUniform', float(-w))
            # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/eleload.html
            
    ops.system('BandGeneral')
    ops.numberer('Plain');
    ops.constraints('Plain')
    ops.integrator('LoadControl', 1.0) # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/loadControl.html
    ops.algorithm('Linear')            # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/linearAlgo.html
    ops.analysis('Static')
    if ops.analyze(1) != 0:
        raise RuntimeError('Analysis failed')
    f = np.array([ops.eleResponse(i+1, 'localForce') for i in range(n)])
    pair = lambda a, b: np.column_stack([a, b]).ravel()
    """
    pair()
    Interleaves the i-end and j-end values of all elements into one array.
    This gives continuous plotting data for the N, V and M diagrams.
    """
    
    DATA = dict(N=pair(-f[:, 0], f[:, 3]),        # tension +
                V=pair(f[:, 1], -f[:, 4]),        # V = dM/dx
                M=pair(-f[:, 2], f[:, 5]),        # sagging +
                v=np.array([ops.nodeDisp(i+1, 2) for i in range(n+1)])*1000,
                A=A, Z=I/(Hd/2), w=w)
    
    return DATA

#%% ----------------------------------------------------------
# Iterate for Hd
MAX_ITERATIONS = 50
MAX_TOLERNCES = 1e-6

Hd, history = 3.0, [3.0]

for it in range(MAX_ITERATIONS):
    Mmax = np.abs(OPENSEESPY_ANALYZE_FUN(Hd)['M']).max()
    new = np.sqrt(6*Mmax/(Bw*fr))
    history.append(new)
    done = abs(new - Hd) < MAX_TOLERNCES
    Hd = new
    if done:
        break
else:
    raise RuntimeError('Hd did not converge')

cases = {'Prestress': OPENSEESPY_ANALYZE_FUN(Hd, True, False), 'External UDL': OPENSEESPY_ANALYZE_FUN(Hd, False, True),
         'Combined': OPENSEESPY_ANALYZE_FUN(Hd)}
r = cases['Combined']
Mmax = np.abs(r['M']).max()
xs = np.column_stack([X[:-1], X[1:]]).ravel()
stress = (r['N']/r['A'] + np.abs(r['M'])/r['Z'])/1000     # peak tension, MPa
cover = Hd/2 - np.abs(y(X)).max()

print(f"Iterations        : {it+1}")
print(f"Required Hd       : {Hd:.4f} m  (adopt {np.ceil(Hd*20)/20:.2f} m)")
print(f"w total           : {r['w']:.2f} kN/m")
print(f"Mmax |combined|   : {Mmax:.1f} kNm at x = {xs[np.argmax(np.abs(r['M']))]:.2f} m")
print(f"Residual          : {-fr*r['Z'] + Mmax:.2e} kNm")
print(f"v mid combined    : {r['v'][n//2]:.3f} mm (up +)")
print(f"Min tendon-to-face: {cover*1000:.0f} mm (to tendon centroid)")
print(f"Max tension incl. N/A: {stress.max():.2f} MPa vs fr = {fr/1000:.2f} MPa")

#%% ----------------------------------------------------------
# Plots
fig, ax = plt.subplots(5, 1, figsize=(10, 17))
H = np.linspace(1.7, 3.2, 25)
M_H = np.array([np.abs(OPENSEESPY_ANALYZE_FUN(h)['M']).max() for h in H])
ax[0].plot(H, M_H, label='Mmax demand')
ax[0].plot(H, fr*Bw*H**2/6, label='fr Ie / c capacity')
ax[0].axvline(Hd, ls='--', c='k', label=f'Hd = {Hd:.3f} m')
ax[0].set(title='Depth selection', xlabel='Hd (m)', ylabel='kNm')

ax[1].fill_between([0, L], -Hd/2, Hd/2, color='0.92')
ax[1].plot(X, y(X), 'r', label='tendon'); ax[1].axhline(0, c='0.5', ls='-.')
ax[1].set(title=f'Beam (Hd = {Hd:.3f} m) and tendon', xlabel='x (m)', ylabel='m')

for a, key, title, x in zip(ax[2:], ['M', 'V', 'v'],
        ['Bending moment (kNm, sagging +, tension side)', 'Shear (kN)', 'Deflection (mm, up +)'],
        [xs, xs, X]):
    for name, c in cases.items():
        a.plot(x, c[key], label=name)
    a.set(title=title, xlabel='x (m)')
ax[2].invert_yaxis()
for a in ax:
    a.grid(alpha=0.3); a.legend(fontsize=8)
plt.tight_layout()
plt.savefig('tendon_optimum_depth.png', dpi=130)
plt.show()

"""
>> IN THE NAME OF ALLAH, THE MOST GRACIOUS, THE MOST MERCIFUL << 

Example 4.14 (Krishna Raju): load-balancing cable for a single-overhang beam, OpenSeesPy.
Units: kN, m. Cable eccentricity is positive upwards; stresses in MPa, compression positive.


BOOK: Prestressed Concrete-N. Krishna Raju- Mcgraw Hill - 4th Ed - 2007

THIS PYTHON SCRIPT IS WRITTEN BY SALAR DELAVAR GHASHGHAEI (QASHQAI) 
"""
#%% ----------------------------------------------------------
import numpy as np
import openseespy.opensees as ops
import matplotlib.pyplot as plt
#%% ----------------------------------------------------------
L, a = 8.0, 2.0                          # [m] span AB, overhang BC
b, h = 0.30, 0.90                        # [m] section 
g, q = b*h*24.0, 3.52                    # [kN/m] self-weight, live load 
P = 500.0                                # [kN] effective prestressing force 
fc = 25.0                                # [MPa] Specified concrete cylinder compressive strength, f′c
Ec = 4700*np.sqrt(fc)*1000               # [kN/m^2] Concrete elastic modulus from the ACI 318 formula for normal-weight concrete, converted from MPa to kN/m²
A, I = b*h, b*h**3/12
Z = I/(h/2)

dx = 0.05
X = np.linspace(0, L+a, int(round((L+a)/dx))+1)
n = len(X) - 1
iB = int(round(L/dx))                    # node index of support B

#%% ----------------------------------------------------------
# OpenSeesPy model: one function, run for each load case

def OPENSEES_FUN(w=0.0, cable=None):
    """w: downward UDL on ABC. cable: eccentricity at every node, or None."""
    ops.wipe()
    ops.model('basic', '-ndm', 2, '-ndf', 3)
    for i, x in enumerate(X):
        ops.node(i+1, float(x), 0.0)
    ops.fix(1, 1, 1, 0)
    ops.fix(iB+1, 0, 1, 0)
    ops.geomTransf('Linear', 1)
    for i in range(n):
        ops.element('elasticBeamColumn', i+1, i+1, i+2, A, Ec, I, 1)
        # INFO LINK: https://openseespydoc.readthedocs.io/en/stable/src/elasticBeamColumn.html
        
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    udl = np.full(n, -w)
    if cable is not None:
        # Exact slopes for a parabola: curvature = chord-slope change between elements
        s = np.diff(cable)/dx
        kAB = (s[1] - s[0])/dx           # curvature of segment AB
        kBC = (s[-1] - s[-2])/dx         # curvature of segment BC
        udl[:iB] += P*kAB                # upward equivalent load
        udl[iB:] += P*kBC
        sA  = s[0] - kAB*dx/2            # tangent slope at A
        sBl = s[iB-1] + kAB*dx/2         # tangent slope left of B
        sBr = s[iB] - kBC*dx/2           # tangent slope right of B
        sC  = s[-1] + kBC*dx/2           # tangent slope at C
        ops.load(1,     P, P*sA, -P*float(cable[0]))
        ops.load(iB+1, 0.0, P*(sBr - sBl), 0.0)
        ops.load(n+1,  -P, -P*sC, P*float(cable[-1]))
        
    for i in range(n):
        ops.eleLoad('-ele', i+1, '-type', '-beamUniform', float(udl[i]))
        # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/eleload.html
        
    ops.system('BandGeneral')
    ops.numberer('Plain')
    ops.constraints('Plain')
    ops.integrator('LoadControl', 1.0) # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/loadControl.html
    ops.algorithm('Linear')            # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/linearAlgo.html
    ops.analysis('Static')
    if ops.analyze(1) != 0:
        raise RuntimeError('Analysis failed')
    ops.reactions()
    f = np.array([ops.eleResponse(i+1, 'localForce') for i in range(n)])
    
    DATA = dict(N=np.append(-f[:, 0], f[-1, 3]),
                M=np.append(-f[:, 2], f[-1, 5]),
                v=np.array([ops.nodeDisp(i+1, 2) for i in range(n+1)])*1000,
                R=(ops.nodeReaction(1, 2), ops.nodeReaction(iB+1, 2)))
    
    return DATA

#%% ----------------------------------------------------------
# Results and checks
# 1) Loads only, then 2) cable profile that balances them: e(x) = -M(x)/P
load = OPENSEES_FUN(w=g+q)
e = -load['M']/P
e[np.abs(e) < 1e-9] = 0.0
cable = OPENSEES_FUN(cable=e)
comb = OPENSEES_FUN(w=g+q, cable=e)

iD = int(np.argmax(load['M']))
top = (-comb['N']/A + comb['M']/Z)/1000
bot = (-comb['N']/A - comb['M']/Z)/1000

print(f"w = {g+q:.2f} kN/m, RA = {load['R'][0]:.2f} kN, RB = {load['R'][1]:.2f} kN")
print(f"Mmax = {load['M'][iD]:.2f} kNm at x = {X[iD]:.2f} m, MB = {load['M'][iB]:.2f} kNm")
print(f"e at D = {e[iD]*1000:.1f} mm, e at B = {e[iB]*1000:.1f} mm, e at A, C = {e[0]*1000:.1f}, {e[-1]*1000:.1f} mm")
print(f"Stress range (top & bottom): {min(top.min(), bot.min()):.3f} to {max(top.max(), bot.max()):.3f} MPa")
print(f"Max |M| combined = {np.abs(comb['M']).max():.2e} kNm, max |v| = {np.abs(comb['v']).max():.2e} mm")
#%% ----------------------------------------------------------
# Plot
fig, ax = plt.subplots(4, 1, figsize=(12, 13), sharex=True)
ax[0].fill_between(X, -h/2*1000, h/2*1000, color='0.92')
ax[0].plot(X, e*1000, 'r', lw=2, label='cable')
ax[0].axhline(0, c='0.5', ls='-.', label='centroid')
for i, name in ((iD, 'D'), (iB, 'B')):
    ax[0].plot(X[i], e[i]*1000, 'ko')
    ax[0].annotate(f'{name}: {e[i]*1000:.1f} mm', (X[i], e[i]*1000),
                   textcoords='offset points', xytext=(0, 12), ha='center')
ax[0].set(title='Cable profile', ylabel='mm')
for name, r in (('Dead + live', load), ('Cable only', cable), ('Combined', comb)):
    ax[1].plot(X, r['M'], label=name)
    ax[2].plot(X, r['v'], label=name)
ax[1].invert_yaxis()
ax[1].set(title='Bending moment (sagging +, tension side)', ylabel='kNm')
ax[2].set(title='Deflection (up +, assumed E = 35 GPa)', ylabel='mm')
ax[3].plot(X, top, label='top')
ax[3].plot(X, bot, '--', label='bottom')
ax[3].set(title='Combined fibre stresses (compression +)', ylabel='MPa', xlabel='x (m)', ylim=(0, 3))
for axis in ax:
    axis.axvline(L, c='k', lw=0.6, ls=':')
    axis.grid(alpha=0.3); axis.legend(fontsize=8)
plt.tight_layout()
plt.savefig('example_4_14_results.png', dpi=130)
plt.show()

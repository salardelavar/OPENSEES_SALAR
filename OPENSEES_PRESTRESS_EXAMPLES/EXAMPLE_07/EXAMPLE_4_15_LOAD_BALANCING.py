"""
>> IN THE NAME OF ALLAH, THE MOST GRACIOUS, THE MOST MERCIFUL << 

Example 4.15 (Krishna Raju): load balancing of a symmetrical I-beam with a parabolic cable.
Units: kN, m. Plotted stresses in MPa, compression positive.

BOOK: Prestressed Concrete-N. Krishna Raju- Mcgraw Hill - 4th Ed - 2007

THIS PYTHON SCRIPT IS WRITTEN BY SALAR DELAVAR GHASHGHAEI (QASHQAI) 
"""
#%% ----------------------------------------------------------
import numpy as np
import openseespy.opensees as ops
import matplotlib.pyplot as plt
#%% ----------------------------------------------------------
L, h = 8.0, 0.45                        # [m] span, overall depth 
bf, tf, tw = 0.25, 0.08, 0.08           # [m] flange width, flange thickness, web thickness
e = 0.15                                # [m] midspan eccentricity (zero at supports)
g, q = 1.57, 2.50                       # [kN/m] self-weight (book value), live load
fc = 25.0                               # [MPa] Specified concrete cylinder compressive strength, f′c
Ec = 4700*np.sqrt(fc)*1000              # [kN/m^2] Concrete elastic modulus from the ACI 318 formula for normal-weight concrete, converted from MPa to kN/m²

A = 2*bf*tf + tw*(h - 2*tf)
I = (bf*h**3 - (bf - tw)*(h - 2*tf)**3)/12
Z = I/(h/2)

# (a) Effective cable force that balances g + q
M_load = (g + q)*L**2/8
P = M_load/e
wp = 8*P*e/L**2                         # upward equivalent load of the parabola [kN/m]

n = 80
X = np.linspace(0, L, n+1)
y = -4*e*(X/L)*(1 - X/L)                # cable profile (up +)

ELE_TYPE = 'ElasticTimoshenkoBeam' # OR 'elasticBeamColumn'
#%% ----------------------------------------------------------
# OpenSeesPy model: one function, run for each load case

def OPENSEES_FUN(prestress=False, w=0.0, ELE_TYPE='elasticBeamColumn'):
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
    w_net = -w
    if prestress:                       # small-slope equivalent loads
        V_anchor = 4*P*e/L
        ops.load(1,    P, -V_anchor, 0.0)
        ops.load(n+1, -P, -V_anchor, 0.0)
        w_net += wp
    for i in range(n):
        ops.eleLoad('-ele', i+1, '-type', '-beamUniform', w_net)
        # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/eleload.html
        
    ops.system('BandGeneral')
    ops.numberer('Plain')
    ops.integrator('LoadControl', 1.0) # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/loadControl.html
    ops.algorithm('Linear')            # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/linearAlgo.html
    ops.analysis('Static')
    if ops.analyze(1) != 0:
        raise RuntimeError('Analysis failed')
    f = np.array([ops.eleResponse(i+1, 'localForce') for i in range(n)])
    
    DATA = dict(N=np.append(-f[:, 0], f[-1, 3]),
                M=np.append(-f[:, 2], f[-1, 5]),
                v=np.array([ops.nodeDisp(i+1, 2) for i in range(n+1)])*1000)
                
    return DATA

cases = {'Cable only': OPENSEES_FUN(prestress=True, ELE_TYPE='elasticBeamColumn'),
         'Dead + live': OPENSEES_FUN(w=g+q, ELE_TYPE='elasticBeamColumn'),
         'Combined': OPENSEES_FUN(True, g+q, ELE_TYPE='elasticBeamColumn')}

def stresses(r):
    # Top and bottom fibre stresses [MPa], compression +.
    return (-r['N']/A + r['M']/Z)/1000, (-r['N']/A - r['M']/Z)/1000

mid = n//2
shift = cases['Dead + live']['M']/P     # (c) pressure line shift from the cable [m]
pressure = y + shift                    # pressure line measured from the centroid

#%% ----------------------------------------------------------
# Results and checks
print(f"A = {A:.4f} m2, I = {I*1e12:.4e} mm4, Z = {Z*1e9:.3e} mm3")
print(f"(a) Effective cable force P = {P:.1f} kN")
t, b = stresses(cases['Combined'])
print(f"(b) Midspan stress: top = {t[mid]:.2f} MPa, bottom = {b[mid]:.2f} MPa")
print(f"(c) Shift of pressure line at midspan = {shift[mid]*1000:.1f} mm")
print(f"    Max |pressure line - centroid|   = {np.abs(pressure).max()*1000:.4f} mm")
print(f"    Midspan deflection (combined)    = {cases['Combined']['v'][mid]:.4f} mm")
#%% ----------------------------------------------------------
# Plot
fig = plt.figure(figsize=(14, 13))
gs = fig.add_gridspec(4, 3, height_ratios=[1.2, 1, 1, 1])
z = np.array([-h/2, h/2])*1000
for k, (name, r) in enumerate(cases.items()):
    t, b = stresses(r)
    a = fig.add_subplot(gs[0, k])
    s = [b[mid], t[mid]]
    a.fill_betweenx(z, 0, s, alpha=0.3)
    a.plot(s, z, 'k'); a.axvline(0, c='k', lw=0.8)
    for val, zz in zip(s, z):
        a.annotate(f'{val:.2f}', (val, zz), ha='center', va='center',
                   bbox=dict(fc='white', ec='none', pad=1))
    a.set(title=name + ' (midspan)', xlim=(-4, 10), ylim=(-260, 260), xlabel='MPa')

a1, a2, a3 = (fig.add_subplot(gs[i, :]) for i in (1, 2, 3))
a1.plot(X, y*1000, 'r', label='cable')
a1.plot(X, pressure*1000, 'b', label='pressure line')
a1.axhline(0, c='0.5', ls='-.', label='centroid')
a1.set(title='Cable and pressure line', ylabel='mm')
for name, r in cases.items():
    a2.plot(X, r['M'], label=name)
    a3.plot(X, r['v'], label=name)
a2.invert_yaxis()
a2.set(title='Bending moment (sagging +, tension side)', ylabel='kNm')
a3.set(title=f'Deflection (up +, Ec = {Ec:.3e} kN/m^2)', ylabel='mm', xlabel='x (m)')
for a in (a1, a2, a3):
    a.grid(alpha=0.3); a.legend(fontsize=8)
plt.tight_layout()
plt.savefig('example_4_15_results.png', dpi=130)
plt.show()

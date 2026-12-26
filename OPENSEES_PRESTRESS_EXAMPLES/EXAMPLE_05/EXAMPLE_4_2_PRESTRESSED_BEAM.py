"""
>> IN THE NAME OF ALLAH, THE MOST GRACIOUS, THE MOST MERCIFUL << 

Example 4.2 (Krishna Raju): straight-tendon pretensioned rectangular beam, OpenSeesPy.
Units: kN, m. Plotted stresses in MPa, compression positive.


BOOK: Prestressed Concrete-N. Krishna Raju- Mcgraw Hill - 4th Ed - 2007

THIS PYTHON SCRIPT IS WRITTEN BY SALAR DELAVAR GHASHGHAEI (QASHQAI) 
"""
import numpy as np
import openseespy.opensees as ops
import matplotlib.pyplot as plt
#%% ----------------------------------------------------------
L, b, h = 6.0, 0.20, 0.30            # [m] span, width, depth
gamma, q = 24.0, 6.0                 # [kN/m] Concrete density [kN/m^3], live load 
fc = 25.0                            # [MPa] Specified concrete cylinder compressive strength, f′c
E = 4700*np.sqrt(fc)*1000            # [kN/m2] Concrete elastic modulus from the ACI 318 formula for normal-weight concrete, converted from MPa to kN/m²
A, I = b*h, b*h**3/12
Z = I/(h/2)
g = gamma*A                          # [kN/m] Self-weight

# Tendon: 15 wires at 65 mm and 3 wires at 275 mm from the soffit
y_p = (15*65 + 3*275)/18/1000        # [m] Resultant height
e = h/2 - y_p                        # [m] Eccentricity below centroid
P = 300.0                            # book's rounded value of 840*18*19.7 N = 297.9 kN
n = 60                               # elements (even, so there is a midspan node)
X = np.linspace(0, L, n+1)

ELE_TYPE =  'elasticBeamColumn' # OR 'ElasticTimoshenkoBeam'
#%% ----------------------------------------------------------
# OPENSEESPY FUNCTION
def OPENSEESPY_ANALYZE_FUN(prestress=False, w=0.0, ELE_TYPE='elasticBeamColumn'):
    # Linear static analysis; returns N (tension +), M (sagging +), deflection [mm].
    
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
            ops.element('elasticBeamColumn', i+1, i+1, i+2, A, float(E), I, 1)
            # INFO LINK: https://openseespydoc.readthedocs.io/en/stable/src/elasticBeamColumn.html
            
        if ELE_TYPE == 'ElasticTimoshenkoBeam':
            nu = 0.2              # [-] Poisson's ratio of concrete
            G  = E/(2*(1+nu))     # [kN/m2] Shear modulus
            kappa = 5/6           # [-] Shear correction factor, rectangular section
            Avy = kappa*A         # [m2] Effective shear area
            ops.element('ElasticTimoshenkoBeam', i+1, i+1, i+2,
            float(E), float(G), A, I, float(Avy), 1)
            # https://openseespydoc.readthedocs.io/en/latest/src/ElasticTimoshenkoBeam.html
            
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    if prestress:                    # anchorage forces and end moments
        ops.load(1,   P, 0.0,  P*e)
        ops.load(n+1, -P, 0.0, -P*e)
    if w:
        for i in range(n):
            ops.eleLoad('-ele', i+1, '-type', '-beamUniform', -w)
            # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/eleload.html
            
    ops.system('BandGeneral')
    ops.numberer('Plain')
    ops.constraints('Plain')
    ops.integrator('LoadControl', 1.0) # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/loadControl.html
    ops.algorithm('Linear')            # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/linearAlgo.html
    ops.analysis('Static')
    if ops.analyze(1) != 0:
        raise RuntimeError('Analysis failed')
    f = np.array([ops.eleResponse(i+1, 'localForce') for i in range(n)])
    N = np.append(-f[:, 0], f[-1, 3])
    M = np.append(-f[:, 2], f[-1, 5])
    v = np.array([ops.nodeDisp(i+1, 2) for i in range(n+1)])*1000
    
    DATA = dict(N=N, M=M, v=v)
    
    return DATA

def stresses(r):
    # Top and bottom fibre stresses [MPa], compression +.
    axial, bend = -r['N']/A, r['M']/Z
    
    DATA = (axial + bend)/1000, (axial - bend)/1000
    return DATA

parts = {'Prestress': OPENSEESPY_ANALYZE_FUN(prestress=True, ELE_TYPE='elasticBeamColumn'),
         'Self-weight': OPENSEESPY_ANALYZE_FUN(w=g, ELE_TYPE='elasticBeamColumn'),
         'Live load': OPENSEESPY_ANALYZE_FUN(w=q, ELE_TYPE='elasticBeamColumn')}
service = {'Transfer: P + self-weight': OPENSEESPY_ANALYZE_FUN(True, g, ELE_TYPE='elasticBeamColumn'),
           'Service: P + self-weight + live': OPENSEESPY_ANALYZE_FUN(True, g+q, ELE_TYPE='elasticBeamColumn')}
allc = {**parts, **service}
mid = n//2

print(f"e = {e*1000:.0f} mm, P = {P:.0f} kN, self-weight = {g:.2f} kN/m")
print(f"{'Midspan case':34s}{'M (kNm)':>9s}{'Top':>8s}{'Bottom':>8s}{'v (mm)':>9s}")
for name, r in allc.items():
    t, bt = stresses(r)
    print(f"{name:34s}{r['M'][mid]:9.2f}{t[mid]:8.2f}{bt[mid]:8.2f}{r['v'][mid]:9.3f}")
#%% ----------------------------------------------------------
# PLOT
fig = plt.figure(figsize=(15, 13))
gs = fig.add_gridspec(4, 5, height_ratios=[1.2, 1, 1, 1])
z = np.array([-h/2, h/2])*1000
panels = list(parts.items()) + list(service.items())
for k, (name, r) in enumerate(panels):
    t, bt = stresses(r)
    a = fig.add_subplot(gs[0, k])
    s = [bt[mid], t[mid]]
    a.fill_betweenx(z, 0, s, alpha=0.3)
    a.plot(s, z, 'k'); a.axvline(0, c='k', lw=0.8)
    for val, zz in zip(s, z):
        a.annotate(f'{val:.2f}', (val, zz), ha='center', va='center',
                   bbox=dict(fc='white', ec='none', pad=1))
    a.set(title=name.replace(': ', ':\n'), xlim=(-13, 15), ylim=(-185, 185), xlabel='MPa')
    if k == 0:
        a.set_ylabel('height from centroid (mm)')

a1, a2, a3 = (fig.add_subplot(gs[i, :]) for i in (1, 2, 3))
for name, r in allc.items():
    a1.plot(X, r['M'], label=name)
    a3.plot(X, r['v'], label=name)
for name, r in service.items():
    t, bt = stresses(r)
    a2.plot(X, t, label=name + ' (top)')
    a2.plot(X, bt, '--', label=name + ' (bottom)')
a1.invert_yaxis()
a1.set(title='Bending moment (sagging +, tension side)', ylabel='kNm')
a2.axhline(0, c='k', lw=0.8)
a2.set(title='Extreme-fibre stresses (compression +)', ylabel='MPa')
a3.set(title=f'Deflection (up +, assumed E = {E:.3e} kN/m^2)', ylabel='mm', xlabel='x (m)')
for a in (a1, a2, a3):
    a.grid(alpha=0.3); a.legend(fontsize=8)
plt.tight_layout()
plt.savefig('example_4_2_results.png', dpi=130)
plt.show()

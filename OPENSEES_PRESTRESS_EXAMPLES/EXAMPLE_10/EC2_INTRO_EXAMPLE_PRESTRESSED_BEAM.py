"""
>> IN THE NAME OF ALLAH, THE MOST GRACIOUS, THE MOST MERCIFUL << 

Design of Prestressed Concrete to Eurocode 2, introductory example 1.4.4, OpenSeesPy.
Simply supported post-tensioned beam with a parabolic tendon. Units: kN, m.
Sign convention as in the book: tension +, compression -.

BOOK: Design of Prestressed Concrete to Eurocode - Raymond Ian Gilbert - CRC Press - 2th Ed - 2017

THIS PYTHON SCRIPT IS WRITTEN BY SALAR DELAVAR GHASHGHAEI (QASHQAI)
"""
#%% ----------------------------------------------------------
import numpy as np
import openseespy.opensees as ops
import matplotlib.pyplot as plt
#%% ----------------------------------------------------------
L, w = 12.0, 30.0                   # [m] span, [kN/m] gravity load incl. self-weight 
P, e = 1760.0, 0.25                 # [kN] Prestress, midspan eccentricity [m]
A, I = 0.22, 20000e-6               # [m^2], [m^4]
yt, yb = 0.485, 0.415               # [m] centroid to top / bottom fibre
fc = 25.0                           # ASSUMED (not given) - [MPa] Specified concrete cylinder compressive strength, f′c
E = 4700*np.sqrt(fc)*1000           # ASSUMED (not given) - [kN/m2] Concrete elastic modulus from the ACI 318 formula for normal-weight concrete, converted from MPa to kN/m² 
wp = 8*P*e/L**2                     # upward tendon load [kN/m]

n = 120
X = np.linspace(0, L, n+1)
tendon = -4*e*(X/L)*(1 - X/L)       # tendon height from centroid (up +)
#%% ----------------------------------------------------------
# OpenSeesPy model: one function, run for each load case

def OPENSEES_FUN(axial=False, end_moment=0.0, udl=0.0, anchors=False):
    # udl is positive upwards. end_moment: constant hogging moment. anchors: tendon end shears.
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
        ops.element('elasticBeamColumn', i+1, i+1, i+2, A, E, I, 1)
        # INFO LINK: https://openseespydoc.readthedocs.io/en/stable/src/elasticBeamColumn.html
        
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    H = P if axial else 0.0
    V = wp*L/2 if anchors else 0.0
    ops.load(1,    H, -V,  end_moment)
    ops.load(n+1, -H, -V, -end_moment)
    for i in range(n):
        ops.eleLoad('-ele', i+1, '-type', '-beamUniform', float(udl))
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
    
    DATA = dict(N=np.append(-f[:, 0], f[-1, 3]),           # tension +
                M=np.append(-f[:, 2], f[-1, 5]),           # sagging +
                V=np.append(f[:, 1], -f[-1, 4]),           # dM/dx
                v=np.array([ops.nodeDisp(i+1, 2) for i in range(n+1)])*1000)
    
    return DATA

def stress(r, i=n//2):
    # (top, bottom) stress at node i [MPa], tension +.
    
    DATA = ((r['N'][i]/A - r['M'][i]*yt/I)/1000,
            (r['N'][i]/A + r['M'][i]*yb/I)/1000)
    
    return DATA

gravity = OPENSEES_FUN(udl=-w)
cable = OPENSEES_FUN(axial=True, udl=wp, anchors=True)
total = OPENSEES_FUN(axial=True, udl=wp - w, anchors=True)
mid = n//2

# Method 1: combined load approach (P, Pe and M separately)
sP  = stress(OPENSEES_FUN(axial=True))
sPe = stress(OPENSEES_FUN(end_moment=P*e))     # equivalent to Pe at midspan
sM  = stress(gravity)
s1  = np.add(np.add(sP, sPe), sM)
# Method 2: internal couple
zp = gravity['M'][mid]/P
M_unbal = P*(zp - e)
s2 = (-P/A - M_unbal*yt/I)/1000, (-P/A + M_unbal*yb/I)/1000
# Method 3: load balancing (full OpenSees model)
s3 = stress(total)

print(f"wp = {wp:.2f} kN/m, unbalanced load = {w-wp:.2f} kN/m, M = {gravity['M'][mid]:.1f} kNm")
print(f"zp = {zp*1000:.1f} mm, M_unbal = {M_unbal:.1f} kNm")
for name, s in (('Combined load', s1), ('Internal couple', s2), ('Load balancing', s3)):
    print(f"{name:16s}: top = {s[0]:7.2f} MPa, bottom = {s[1]:7.2f} MPa")
print(f"Midspan deflection (up +): gravity {gravity['v'][mid]:.2f}, prestress {cable['v'][mid]:.2f}, "
      f"total {total['v'][mid]:.2f} mm")

#%% ----------------------------------------------------------
# Plots
fig = plt.figure(figsize=(15, 16))
gs = fig.add_gridspec(5, 5, height_ratios=[1.3, 1, 1, 1, 1])
z = np.array([-yb, yt])*1000
blocks = [('P', sP), ('Pe', sPe), ('P + Pe', np.add(sP, sPe)), ('M', sM), ('P + Pe + M', s1)]
for k, (name, (st, sb)) in enumerate(blocks):
    a = fig.add_subplot(gs[0, k])
    a.fill_betweenx(z, 0, [sb, st], alpha=0.3)
    a.plot([sb, st], z, 'k'); a.axvline(0, c='k', lw=0.8)
    for val, zz in ((sb, z[0]), (st, z[1])):
        a.annotate(f'{val:.2f}', (val, zz), ha='center', va='center',
                   bbox=dict(fc='white', ec='none', pad=1))
    a.set(title=f'Due to {name}', xlim=(-22, 16), ylim=(-480, 550), xlabel='MPa')

a1, a2, a3, a4 = (fig.add_subplot(gs[i, :]) for i in range(1, 5))
a1.fill_between(X, -yb*1000, yt*1000, color='0.92')
a1.plot(X, tendon*1000, 'r', label='tendon')
a1.plot(X, (tendon + gravity['M']/P)*1000, 'b', label='line of concrete compression')
a1.axhline(0, c='0.5', ls='-.', label='centroid')
a1.set(title='Tendon and pressure line', ylabel='mm')
for name, r in (('Gravity w', gravity), ('Prestress', cable), ('Total', total)):
    a2.plot(X, r['M'], label=name)
    a3.plot(X, r['V'], label=name)
    a4.plot(X, r['v'], label=name)
a2.invert_yaxis()
a2.set(title='Bending moment (sagging +, tension side)', ylabel='kNm')
a3.set(title='Shear force', ylabel='kN')
a4.set(title=f'Deflection (up +, assumed E = {E/1e6:.0f} GPa)', ylabel='mm', xlabel='x (m)')
for a in (a1, a2, a3, a4):
    a.grid(alpha=0.3); a.legend(fontsize=8)
plt.tight_layout()
plt.savefig('ec2_intro_example_results.png', dpi=130)
plt.show()

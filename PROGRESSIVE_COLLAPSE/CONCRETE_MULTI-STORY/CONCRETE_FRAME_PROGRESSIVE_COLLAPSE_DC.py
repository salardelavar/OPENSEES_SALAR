################################################################################################################
#                          >> IN THE NAME OF ALLAH, THE MOST GRACIOUS, THE MOST MERCIFUL <<                    #
#                            PROGRESSIVE COLLAPSE ANALYSIS OF CONCRETE FRAME USING OPENSEES                    #
#--------------------------------------------------------------------------------------------------------------#
#                                                  DISPLACEMET CONTROL                                         #
#--------------------------------------------------------------------------------------------------------------#
#                          THIS PROGRAM IS WRITTEN BY SALAR DELAVAR GHASHGHAEI (QASHQAI)                       #
#                                        EMAIL: salar.d.ghashghaei@gmail.com                                   #
################################################################################################################
""" 
 Progressive collapse of reinforced concrete frames occurs when a local failure—due to accidental
  actions such as impact, explosion or fire—triggers a chain reaction of element removals, leading
  to partial or total structural loss. Advanced assessment hinges on capturing nonlinear material
  behavior, geometric effects, and load‐redistribution mechanisms that dictate whether alternative
  load paths can sustain the imposed demands.

 [1] Modeling Philosophy:
 - Fiber based sections discretize concrete and steel across the cross-section, enabling accurate
  stress–strain representation under combined axial, bending and shear demands. Cover, core concrete,
  and rebar layouts are modeled with uniaxial constitutive laws that include confinement, cracking,
  strain hardening and ultimate strain limits.
 - Nonlinear beam–column elements employ Gauss integration points along member length, paired with
  corotational kinematics to account for large displacements and P-Δ effects in a fully consistent 2D formulation.

 [2] Analysis Strategy:
 - Alternate load‐path method: deliberately remove one or more columns (or beams) after applying
  gravity loads, then trace the static response under incremental displacement control at a critical
  location. The structural response captures bending yielding, shear failure, catenary action and
  eventual loss of load‐bearing capacity.
 - Pushover framework: displacement control at a predefined “attack” node (e.g., mid-height of a key column)
  simulates the increasing drift demands after element removal. Reaction forces at the base yield
  a capacity curve relating force vs. displacement, from which reserve strength and ductility can be assessed.

 [3] Key Response Mechanisms:
 - Flexural yielding and plastic hinge formation in adjacent beams and columns allow moment redistribution.
  Hinge rotation capacity depends on reinforcement ratio, concrete confinement and strain‐hardening characteristics of steel.
 - P-Δ instability magnifies demands when large drifts develop; corotational transforms ensure equilibrium
  accounts for geometric nonlinearity.
 - Catenary action engages once flexural capacity is exhausted and members deform significantly, mobilizing
  tensile forces in reinforcement. Accurate modeling of ultimate tendon strain (eult) is critical to predict post-peak response.
 - Shear failure remains brittle; its prevention through detailing (stirrups, confinement) is vital to allow
  ductile mechanisms to develop.

 [4] Collapse Criteria and Robustness:
 - Vertical and lateral drift limits define collapse thresholds. Exceeding the ultimate drift at a control
  node triggers element deletion, simulating fracture or buckling.
 - Progressive removal tests on different locations probe system robustness, verifying that the structure
  retains sufficient redundancy and alternative load paths.

 [5] Practical Implications:
 - Design against progressive collapse requires enforcing continuity (tie forces), detailing for ductility
  (strong-column–weak-beam hierarchy), and redundancy (multiple load paths).
 - Nonlinear analyses—both static pushover and dynamic removal simulations—inform code provisions
  (e.g., UFC 4-023-03, GSA Guidelines) by quantifying reserve strength margins and post-failure behavior.

 In workflow, the combination of fiber section definitions, corotational beam–column elements,
  displacement-controlled pushover and element removal routines captures the critical phases of
  progressive collapse: initial yielding, redistribution, catenary action and final instability.
  Interpreting capacity curves and post-peak degradation provides insights on member detailing and
  overall frame robustness under accidental collapse scenarios.
"""
#%%-----------------------------------------------------------------------------------
# wikipedia: Progressive collapse
'https://en.wikipedia.org/wiki/Progressive_collapse'
# BOOK: Progressive Collapse Resilience of Concrete Structures: Mechanisms, Simulations and Experiments
'https://link.springer.com/book/10.1007/978-981-99-0772-4'
# REPORT: Computational Modeling of Progressive Collapse in Reinforced Concrete Frame Structures
'https://peer.berkeley.edu/sites/default/files/webpeer710_mohamed_m._talaat_khalid_m._mosalam.pdf'
# PAPER: The Performance of Resistance Progressive Collapse Analysis for High-Rise Frame-Shear Structure Based on OpenSees
'https://onlinelibrary.wiley.com/doi/10.1155/2017/3518232'
# PAPER: Benchmark Numerical Model for Progressive Collapse Analysis of RC Beam-Column Sub-Assemblages
'https://www.mdpi.com/2075-5309/12/2/122?type=check_update&version=1'
# PAPER: A computationally efficient numerical model for progressive collapse analysis of reinforced concrete structures
'https://journals.sagepub.com/doi/10.1177/2041419619854768?icid=int.sj-full-text.similar-articles.2'
# PAPER: The Performance of Resistance Progressive Collapse Analysis for High-Rise Frame-Shear Structure Based on OpenSees
'https://onlinelibrary.wiley.com/doi/10.1155/2017/3518232'
# PAPER: Refined dynamic progressive collapse analysis of RC structures
'https://www.researchgate.net/publication/321948788_Refined_dynamic_progressive_collapse_analysis_of_RC_structures'
#%%-----------------------------------------------------------------------------------
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
import openseespy.opensees as ops
import ANALYSIS_FUNCTION as S02
import CONCRETE_SECTION_FUN as S03
import PLOT_2D as S04
import BILINEAR_CURVE as BC
#%%-----------------------------------------------------------------------------------
#%% PARAMETERS 
# geometry
nBay, nStory = 2, 2                       # Number of Bay and Story
L_BAY, H_STORY = 6000.0, 3000.0           # [mm] Beam Length, Column Height
N_SEG_BEAM = 2                            # elements per beam   (>=2 helps the corotational large-displacement response)
REMOVED_LINE, REMOVED_STORY = nBay // 2, 1  # column on grid line i, in story j (1 = ground story)

# materials  (N/mm^2)
fcC, ec0C, fcUC, ecuC = -27.6, -0.0045, -21.0, -0.015     # Concrete confined core
fcU, ec0U, fcUU, ecuU = -18.0, -0.0025, -2.0, -0.008      # Concrete unconfined cover
fy, Es = 400.0, 2.0e5                                     # Steel rebar Yield Strength and Modulus of elasticity
ey = fy / Es                                              # Yield strain
fu = 1.1818 * fy                                          # Ultimate strength
esu = 0.15                                                # rebar fracture strain
b_hard = ((fu - fy) / (esu - ey)) / Es                    # strain-hardening ratio for Steel02
Ec = 4700.0 * np.sqrt(abs(fcC))

# sections
Bc, Hc, coverC, DIAc = 500.0, 500.0, 50.0, 25.0            # column  width, depth
Bb, Hb, coverB, DIAb = 300.0, 500.0, 40.0, 20.0            # beam    width, depth  (b x h)
AsC, AsB = np.pi * DIAc**2 / 4, np.pi * DIAb**2 / 4
COL_BARS = dict(n_top=3, n_bot=3, n_mid_rows=1)
BM_BARS = dict(n_top=4, n_bot=4, n_mid_rows=0)

# gravity (collapse combination, e.g. 1.2D+0.5L or 1.0D+0.25L - choose per your code)
W_GRAVITY = 25.0                                           # [N/mm] = kN/m on every beam (includes self weight)

# static pushdown
D_MAX, D_INCR = 1200.0, 1.0                                # [mm] max vertical displacement, step
CHORD_LIMIT = 0.20                                         # [rad] chord rotation limit  = disp / (2*L_BAY)  (set per your criterion)
STOP_AT_FRACTURE = True

# dynamic removal
RUN_DYNAMIC = True
DAMPING_RATIO = 0.02
T_TOTAL = 1.5                                              # [s]
G_ACC = 9810.0                                             # [mm/s2]

# analysis
MAX_ITER, TOL = 200, 1.0e-5
NIP = 5
ELE_ITER = ('-iter', 50, 1.0e-6)     # element-level Newton: default tol 1e-12 is below round-off for N-mm units

#%%-----------------------------------------------------------------------------------
#%%  MODEL
def BUILD_FRAME():
    # Builds the intact frame. Returns dict with tags.
    
    # Initialize the model
    ops.wipe()
    ops.model('basic', '-ndm', 2, '-ndf', 3)
    
    coreTag, coverTag, rebarTag, steelRaw = 1, 2, 3, 4
    # concrete: Concrete01 (no tension). NOTE: Concrete02 (tension softening) made the force-based beam-column
    # iteration diverge right after the column removal - Concrete01 is the robust choice for collapse analysis.
    ops.uniaxialMaterial('Concrete01', coreTag,  fcC, ec0C, fcUC, ecuC)
    ops.uniaxialMaterial('Concrete01', coverTag, fcU, ec0U, fcUU, ecuU)
    
    # rebar: Steel02 (hardening) wrapped by MinMax -> stress drops to zero at +-esu (fracture)
    ops.uniaxialMaterial('Steel02', steelRaw, fy, Es, b_hard, 18.5, 0.925, 0.15)
    ops.uniaxialMaterial('MinMax', rebarTag, steelRaw, '-min', -esu, '-max', esu)

    S03.CONFINED_CONCRETE_SECTION(10, Hc, Bc, coverC, AsC, coreTag=coreTag, coverTag=coverTag, steelTag=rebarTag, **COL_BARS)
    S03.CONFINED_CONCRETE_SECTION(20, Hb, Bb, coverB, AsB, coreTag=coreTag, coverTag=coverTag, steelTag=rebarTag, **BM_BARS)
    ops.geomTransf('Corotational', 1)
    ops.beamIntegration('Lobatto', 10, 10, NIP)
    ops.beamIntegration('Lobatto', 20, 20, NIP)

    M = dict(node={}, col={}, beam={}, bmnodes=[])
    tag = 0
    for j in range(nStory + 1):                               # grid nodes
        for i in range(nBay + 1):
            tag += 1; M['node'][(i, j)] = tag
            ops.node(tag, i * L_BAY, j * H_STORY)
            if j == 0: ops.fix(tag, 1, 1, 1)
    et = 0
    for j in range(1, nStory + 1):                            # columns
        for i in range(nBay + 1):
            et += 1; M['col'][(i, j)] = et
            ops.element('forceBeamColumn', et, M['node'][(i, j - 1)], M['node'][(i, j)], 1, 10, *ELE_ITER)
    for j in range(1, nStory + 1):                            # beams (N_SEG_BEAM elements each)
        for i in range(nBay):
            ids, prev = [], M['node'][(i, j)]
            for s in range(1, N_SEG_BEAM + 1):
                if s < N_SEG_BEAM:
                    tag += 1; ops.node(tag, i * L_BAY + s * L_BAY / N_SEG_BEAM, j * H_STORY); nxt = tag
                    M['bmnodes'].append(tag)
                else:
                    nxt = M['node'][(i + 1, j)]
                et += 1; ids.append(et)
                ops.element('forceBeamColumn', et, prev, nxt, 1, 20, *ELE_ITER); prev = nxt
            M['beam'][(i, j)] = ids
    M['push'] = M['node'][(REMOVED_LINE, REMOVED_STORY)]
    M['removed_col'] = M['col'][(REMOVED_LINE, REMOVED_STORY)]
    M['base'] = M['node'][(REMOVED_LINE, REMOVED_STORY - 1)]
    M['all_beams'] = [e for ids in M['beam'].values() for e in ids]
    M['span'] = 2 * L_BAY
    return M

def GRAVITY(M):
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    ops.eleLoad('-ele', *M['all_beams'], '-type', '-beamUniform', -W_GRAVITY)
    ops.constraints('Plain'); ops.numberer('RCM') 
    ops.system('BandGeneral')
    S02.SET_DEFAULTS(TOL, MAX_ITER); ops.integrator('LoadControl', 0.1); ops.analysis('Static')
    for _ in range(10):
        if S02.ANALYSIS(TOL, MAX_ITER) != 0: raise RuntimeError('Gravity analysis failed')
    ops.loadConst('-time', 0.0)
    print(f"Gravity applied: w = {W_GRAVITY} N/mm | removed-column axial force = "
          f"{-ops.eleResponse(M['removed_col'], 'force')[4]/1e3:.1f} kN")

def REMOVE_COLUMN(M):
    # Equivalent-load column removal. Returns the force the column exerted on the joint (global Fx,Fy,Mz).
    ef = np.array(ops.eleResponse(M['removed_col'], 'force'))      # end forces ON the element (global)
    F = -ef[3:6]                                                   # force the column applies ON the joint
    ops.remove('element', M['removed_col'])
    for dof in (1, 2, 3): ops.remove('sp', M['base'], dof)
    ops.remove('node', M['base'])
    ops.timeSeries('Constant', 3); ops.pattern('Plain', 3, 3)
    ops.load(M['push'], *F)                                        # keeps equilibrium after removal
    return F
    
#%%-----------------------------------------------------------------------------------
#%% Response helpers 
def MAX_REBAR_STRAIN(M):
    # Largest tensile rebar strain in all beam/column sections (eps = eps0 - y*kappa in OpenSees).
    worst = 0.0
    for e in ops.getEleTags():
        is_beam = e in M['all_beams']
        yb = (Hb / 2 - coverB) if is_beam else (Hc / 2 - coverC)
        for ip in range(1, NIP + 1):
            e0, k = ops.eleResponse(e, 'section', ip, 'deformation')[:2]
            worst = max(worst, e0 - yb * k, e0 + yb * k)
    return worst

def BEAM_AXIAL_TENSION(M):
    # Axial force in the two beam elements attached to the joint (+ = tension, catenary action).
    left = M['beam'][(REMOVED_LINE - 1, REMOVED_STORY)][-1]
    right = M['beam'][(REMOVED_LINE, REMOVED_STORY)][0]
    
    DATA = ops.eleResponse(left, 'force')[3], -ops.eleResponse(right, 'force')[0]
    return DATA

#%%-----------------------------------------------------------------------------------
#%% [4a] STATIC PUSHDOWN
def RUN_STATIC_PUSHDOWN():
    M = BUILD_FRAME()
    GRAVITY(M)
    F = REMOVE_COLUMN(M)
    ops.timeSeries('Linear', 2)
    ops.pattern('Plain', 2, 2)
    ops.load(M['push'], *(-F))                                     # release pattern: lambda = 0 -> 1 removes the column force
    ops.integrator('DisplacementControl', M['push'], 2, -D_INCR)
    S02.SET_DEFAULTS(TOL, MAX_ITER); ops.analysis('Static')

    R = {k: [] for k in ('disp', 'lam', 'T_left', 'T_right', 'eps_max', 'rx_out')}
    status = 'D_MAX reached'
    for step in range(int(D_MAX / D_INCR)):
        ok = S02.ANALYSIS(TOL, MAX_ITER)
        if ok != 0:                                                # retry with 10 sub-steps
            ops.integrator('DisplacementControl', M['push'], 2, -D_INCR / 10)
            ok = 0
            for _ in range(10):
                ok = S02.ANALYSIS(TOL, MAX_ITER)
                if ok != 0: break
            ops.integrator('DisplacementControl', M['push'], 2, -D_INCR)
        if ok != 0:
            status = f'NON-CONVERGENCE at step {step + 1}'; break
        ops.reactions()
        d = -ops.nodeDisp(M['push'], 2)
        TL, TR = BEAM_AXIAL_TENSION(M); eps = MAX_REBAR_STRAIN(M)
        R['disp'].append(d); R['lam'].append(ops.getTime()); R['T_left'].append(TL); R['T_right'].append(TR)
        R['eps_max'].append(eps)
        R['rx_out'].append(ops.nodeReaction(M['node'][(0, 0)], 1) + ops.nodeReaction(M['node'][(nBay, 0)], 1))
        if STOP_AT_FRACTURE and eps >= esu:
            status = f'FIRST REBAR FRACTURE at disp = {d:.1f} mm'; break
        if d / M['span'] >= CHORD_LIMIT:
            status = f'CHORD ROTATION LIMIT at disp = {d:.1f} mm'; break
        if step % 100 == 0:
            print(f'  step {step + 1:5d}  disp {d:8.2f} mm  lambda {ops.getTime():6.3f}  eps_max {eps:.4f}')
    print('STATIC:', status)
    
    DATA = M, {k: np.array(v) for k, v in R.items()}, status
    return DATA

#%%-----------------------------------------------------------------------------------
#%% [4b] DYNAMIC REMOVAL
def RUN_DYNAMIC_REMOVAL():
    M = BUILD_FRAME()
    # lumped masses from the gravity load tributary to each node (N -> tonne)
    for ids in M['beam'].values():
        for e in ids:
            n1, n2 = ops.eleNodes(e)
            Le = abs(ops.nodeCoord(n2)[0] - ops.nodeCoord(n1)[0])
            for n in (n1, n2):
                m = W_GRAVITY * Le / 2 / G_ACC
                try:  mx, my = ops.nodeMass(n)[:2]
                except Exception: mx = my = 0.0
                ops.mass(n, mx + m, my + m, 0.0)
    GRAVITY(M); F = REMOVE_COLUMN(M)

    # period of the vertical mode of the damaged frame -> ramp time <= T/10
    nm = 6; lam = ops.eigen(nm)
    best = max(range(1, nm + 1), key=lambda k: abs(ops.nodeEigenvector(M['push'], k, 2)))
    w = np.sqrt(lam[best - 1]); T = 2 * np.pi / w
    t_ramp, dt = T / 10.0, T / 100.0
    print(f'Damaged-frame vertical period T = {T:.3f} s | ramp = {t_ramp:.4f} s | dt = {dt:.5f} s')
    a0, a1 = 2 * DAMPING_RATIO * w, 0.0
    ops.rayleigh(a0, 0.0, 0.0, 0.0)                                # mass-proportional damping at the vertical mode

    ops.remove('loadPattern', 3)                                   # replace constant force by a ramp-down
    ops.timeSeries('Path', 4, '-time', 0.0, t_ramp, t_ramp + 1.0, 1e9, '-values', 1.0, 0.0, 0.0, 0.0, '-factor', 1.0)
    ops.pattern('Plain', 4, 4); ops.load(M['push'], *F)
    ops.constraints('Plain'); ops.numberer('RCM'); ops.system('BandGeneral')
    S02.SET_DEFAULTS(TOL, MAX_ITER); ops.analysis('Transient'); ops.integrator('Newmark', 0.5, 0.25)

    t, r = [], {k: [] for k in ('t', 'disp', 'eps_max', 'T_left')}
    status = f'completed {T_TOTAL} s (frame stable)'
    while ops.getTime() < T_TOTAL:
        if S02.ANALYSIS(TOL, MAX_ITER, dt=dt) != 0:
            status = f'NON-CONVERGENCE at t = {ops.getTime():.3f} s (dynamic collapse likely)'; break
        d = -ops.nodeDisp(M['push'], 2); eps = MAX_REBAR_STRAIN(M)
        r['t'].append(ops.getTime()); r['disp'].append(d); r['eps_max'].append(eps); r['T_left'].append(BEAM_AXIAL_TENSION(M)[0])
        if eps >= esu: status = f'REBAR FRACTURE at t = {ops.getTime():.3f} s'; break
        if d / M['span'] >= CHORD_LIMIT: status = f'CHORD ROTATION LIMIT at t = {ops.getTime():.3f} s'; break
    print('DYNAMIC:', status, f"| peak disp = {max(r['disp']):.1f} mm")
    
    DATA = M, {k: np.array(v) for k, v in r.items()}, status
    return DATA
    
#%%-----------------------------------------------------------------------------------
#%% RUN
if __name__ == '__main__':
    print(f'fy={fy} MPa  ey={ey:.5f}  esu={esu}  b_hard={b_hard:.5f}  Ec={Ec:.0f}')
    M, R, status = RUN_STATIC_PUSHDOWN()
    S04.PLOT_2D_FRAME(deformed_scale=1.0, title=f'Static pushdown - {status}', save='frame_static.png')
    i_peak = int(np.argmax(R['lam']))
    print(f"\nlambda_max = {R['lam'].max():.3f} at disp = {R['disp'][i_peak]:.1f} mm  (lambda>=1: damaged frame carries gravity statically)")

    S04.PLOT_CURVES([(R['disp'], R['lam'], '', 'b-')], 'Vertical displacement of removed-column joint [mm]',
                    'Load factor lambda [-]', 'Static pushdown capacity curve', save='pushdown_curve.png')
    S04.PLOT_CURVES([(R['disp'], R['T_left'] / 1e3, 'Left beam', 'b-'), (R['disp'], R['T_right'] / 1e3, 'Right beam', 'r--')],
                    'Vertical displacement [mm]', 'Beam axial force [kN] (+ tension)', 'Catenary action', save='catenary.png')
    S04.PLOT_CURVES([(R['disp'], R['eps_max'], 'max rebar strain', 'k-'), (R['disp'], np.full_like(R['disp'], esu), 'esu', 'r--')],
                    'Vertical displacement [mm]', 'Strain [-]', 'Rebar strain demand', save='rebar_strain.png')
    try:
        X, Y, res = BC.BILINEAR_FIT(R['disp'], R['lam'], slope_idx=min(10, len(R['disp']) - 1), end_idx=i_peak)
        S04.PLOT_CURVES([(R['disp'], R['lam'], 'Pushdown', 'b-'), (X, Y, 'Bilinear (equal energy)', 'r--')],
                        'Displacement [mm]', 'Load factor lambda', 'Bilinear idealisation (up to peak)', save='bilinear.png')
    except ValueError as err:
        print('Bilinear fit skipped:', err)

    pd.DataFrame(R).to_excel('PUSHDOWN_RESULTS.xlsx', index=False)

    if RUN_DYNAMIC:
        Md, Rd, statusd = RUN_DYNAMIC_REMOVAL()
        S04.PLOT_CURVES([(Rd['t'], Rd['disp'], 'Dynamic removal', 'b-')], 'Time [s]', 'Vertical displacement [mm]',
                        f'Sudden column removal - {statusd}', save='dynamic_removal.png')
        pd.DataFrame(Rd).to_excel('DYNAMIC_REMOVAL_RESULTS.xlsx', index=False)
    if matplotlib.get_backend().lower() != 'agg': plt.show()

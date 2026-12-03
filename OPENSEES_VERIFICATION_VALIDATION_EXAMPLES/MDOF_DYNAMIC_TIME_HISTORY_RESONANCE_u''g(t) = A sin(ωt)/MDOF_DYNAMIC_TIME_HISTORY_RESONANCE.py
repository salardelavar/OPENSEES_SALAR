###################################################################################################
#                >> IN THE NAME OF ALLAH, THE MOST GRACIOUS, THE MOST MERCIFUL <<                 #
#                  RESONANCE OF A MULTI-STORY SHEAR BUILDING SUBJECTED TO                         #
#             BASE EXCITATION u''g(t)= A sin(ωt): ELASTIC vs. INELASTIC (HYSTERETIC)              # 
#-------------------------------------------------------------------------------------------------#
#                  FINITE ELEMENT METHOD IN PYTHON AND OPENSEESPY VERIFICATIONS                   #
#   NEWMARK-BETA + NEWTON-RAPHSON  vs.  OPENSEESPY (HystereticSM, Transient analysis)             #
#-------------------------------------------------------------------------------------------------#
#             THIS PYTHON SCRIPT IS WRITTEN BY SALAR DELAVAR GHASHGHAEI (QASHQAI)                 #
#                               E-mail:salar.d.ghashghaei@gmail.com                               #
###################################################################################################
"""
 This Python script performs nonlinear time-history analysis of an N-story shear building
 under resonant harmonic ground motion, comparing purely elastic story springs against
 peak-oriented hysteretic (inelastic) springs. It assembles the initial elastic stiffness
 and mass matrices, extracts modal properties (including the fundamental frequency used to
 set the excitation frequency for resonance), applies Rayleigh damping, and integrates the
 equations of motion with the average-acceleration Newmark-β method plus Newton–Raphson
 iteration at each step; an equivalent OpenSeesPy model (zero-length elements with Elastic
 or HystereticSM materials, UniformExcitation, and the same Newmark integrator) is run for
 verification. The script also supplies a closed-form elastic mode-1 resonance envelope,
 generates frequency-response (sweep) curves of peak roof displacement versus
 excitation-to-natural-frequency ratio, and produces diagnostic plots of ground acceleration, 
 roof displacement histories, hysteresis loops, peak-drift profiles, and the resonance curves,
 thereby illustrating how yielding elongates the period, detunes the structure from the
 forcing frequency, and limits the response relative to the continuously growing elastic
 resonant amplitude.
 
 N-story shear building, floor DOF u_i relative to the ground, story i = spring on drift d_i = u_i - u_(i-1).

        M*u'' + C*u' + f_int(u, history) = -M*r*ag(t)            ag(t) = A * sin(w_exc * t)

1. Imports and header: Loads NumPy/Matplotlib and documents the goal: compare elastic vs inelastic hysteretic multi-story 
    shear-building response under resonant base excitation.
2. `HARMONIC_GROUND_MOTION`: Creates exact-`dt` ground acceleration `ag(t)=A sin(ωt)` or cosine over a specified duration.
3. `MAKE_HYSTERESIS`: Defines each story spring; `ELASTIC` gives `F=k0 u`, while `INELASTIC` uses a peak-oriented multilinear
    hysteretic backbone with unloading/reloading rules.
4. `ASSEMBLE_K`: Builds the tridiagonal shear-building stiffness matrix from story stiffnesses.
5. `MODAL_PROPERTIES`: Forms initial elastic `K0` and mass `M`, solves the eigenproblem, and returns natural frequencies and mode shapes.
6. `RAYLEIGH_COEFFICIENTS`: Computes Rayleigh damping coefficients `a0,a1` so modes 1 and 2 have the target damping ratio `xi`.
7. `SCALE_MASS_TO_PERIOD`: Scales floor masses proportionally so the first-mode period equals the chosen target `T1`.
8. `MODAL_PARTICIPATION` / `ELASTIC_RESONANCE_ENVELOPE`: Computes modal participation and the closed-form mode-1
    elastic resonant roof-displacement envelope.
9. `MDOF_NUMERICAL_DYNAMIC_NEWMARK`: Runs the main time-history analysis using average-acceleration Newmark-β plus
    Newton–Raphson iteration at each time step.
10. Inside Newmark solver: Assembles story forces/tangent stiffness, forms effective stiffness, updates acceleration/velocity,
    checks residual convergence, and stores displacement, drift, story shear, and base reaction.
11. `MDOF_OPENSEES_DYNAMIC`: Builds the equivalent OpenSeesPy model with zero-length elements, `Elastic` or `HystereticSM` materials,
    lumped masses, Rayleigh damping, and `UniformExcitation`.
12. OpenSees analysis: Applies the same ground motion with `Path` time series, uses `Newmark` transient analysis, and records
    floor displacement, drift, story force, and base reaction.
13. `FREQUENCY_SWEEP`: Repeats the numerical analysis for many excitation-frequency ratios `ω_exc/ω1` and records peak roof
    displacement to form resonance curves.
14. Main setup: Defines the story backbone (`FY,DY,FU,DU,...`), builds a 10-story building, scales masses to `T1=1.0 s`, sets `xi=0.05`,
    and selects resonant excitation `ω_exc=ω1`.
15. Main execution and plots: Runs elastic and inelastic cases, verifies against OpenSeesPy, computes the elastic theoretical envelope,
    optionally runs the frequency sweep, and plots ground motion, roof histories, hysteresis, drift profiles, and resonance curves.

Units: N, m, kg, s. Record is in g, GM_UNIT_G converts it to m/s^2.
"""
# WIKIPEDIA: Resonance
'https://en.wikipedia.org/wiki/Resonance'
# YOUTUBE: Building Resonance & Earthquake Stability | How Buildings React to Seismic Waves
'https://www.youtube.com/watch?v=xeBP_bDOy2w'
# BOOK: Dynamics of Structures in SI Units - Anil Kumar Chopra
# BOOK: Differential Equations for Engineers - Wei-Chau Xie - CAMBRIDGE - 2010
import numpy as np
import matplotlib.pyplot as plt

#%% ---------------------------------------------------------------
# HARMONIC GROUND MOTION (exact dt spacing)
def HARMONIC_GROUND_MOTION(Amplitude, omega_exc, dt, duration, kind='sin'):
    """
    HARMONIC_GROUND_MOTION: returns ag(t) = A*sin(w t) (or cos) sampled at t = 0, dt, 2dt, ...
    Amplitude is in g. Time step is exactly dt.
    """
    n = int(round(duration / dt)) + 1
    t = np.arange(n) * dt
    f = np.sin if kind == 'sin' else np.cos
    return t, Amplitude * f(omega_exc * t)

#%% ---------------------------------------------------------------
# ONE STORY SPRING: ELASTIC or peak-oriented hysteresis
def MAKE_HYSTERESIS(MAT_TYPE, Displacement, Force):
    """
    MAKE_HYSTERESIS: returns SPRING, INITIAL_STATE and the initial stiffness k0 for one story.
    MAT_TYPE = 'ELASTIC'   -> F = k0*u, k0 = Force[0]/Displacement[0] (no history)
    MAT_TYPE = 'INELASTIC' -> peak-oriented hysteretic rule on the multilinear backbone
    """
    D = np.concatenate(([0.0], Displacement))
    F = np.concatenate(([0.0], Force))
    slopes = np.diff(F) / np.diff(D)
    k0 = slopes[0]                                # initial (unloading) stiffness

    if MAT_TYPE == 'ELASTIC':
        def INITIAL_STATE():
            return dict(u=0.0, f=0.0)

        def SPRING(u, st):
            return k0 * u, k0, dict(u=u, f=k0 * u)

        return SPRING, INITIAL_STATE, k0

    def BACKBONE(x):                              # x >= 0, flat after last point
        if x >= D[-1]:
            return F[-1], 0.0
        seg = np.searchsorted(D, x, side='right') - 1
        return np.interp(x, D, F), slopes[seg]

    def INITIAL_STATE():
        # initial peaks = yield point, as in OpenSees Hysteretic
        DATA = dict(u=0.0, f=0.0, d=1, u_rev=0.0, f_rev=0.0, u_a=0.0, f_a=0.0,
                    umax=D[1], fmax=F[1], umin=-D[1], fmin=-F[1])
        
        return DATA

    def SPRING(u, st):
        # Pure function: committed state + trial drift u -> (force, tangent, trial state)
        st = dict(st)
        du = u - st['u']
        if du != 0 and np.sign(du) != st['d']:    # reversal
            st['u_a'], st['f_a'] = st['u_rev'], st['f_rev']
            st['u_rev'], st['f_rev'], st['d'] = st['u'], st['f'], int(np.sign(du))

        d = st['d']                               # mirror so we always move toward +x
        x, xr, gr = d * u, d * st['u_rev'], d * st['f_rev']
        xt, gt = (st['umax'], st['fmax']) if d == 1 else (-st['umin'], -st['fmin'])
        xz = xr - gr / k0                         # where the unloading line hits F = 0

        if x >= xt:                               # backbone
            g, k = BACKBONE(x)
        elif x <= xz:                             # unloading on k0
            g, k = gr + k0 * (x - xr), k0
        elif gr > 0:                              # reversal during partial unloading
            xa, ga = d * st['u_a'], d * st['f_a']
            if ga > gr and x <= xa:
                g, k = gr + k0 * (x - xr), k0
            elif ga > gr:
                k = (gt - ga) / (xt - xa)
                g = ga + k * (x - xa)
            else:
                k = (gt - gr) / (xt - xr)
                g = gr + k * (x - xr)
        else:                                     # reloading from F = 0 crossing toward previous peak
            k = gt / (xt - xz)
            g = k * (x - xz)

        f = d * g
        st['u'], st['f'] = u, f
        if u > st['umax']: st['umax'], st['fmax'] = u, f
        if u < st['umin']: st['umin'], st['fmin'] = u, f
        return f, k, st
    
    DATA = SPRING, INITIAL_STATE, k0
    return DATA

#%% ---------------------------------------------------------------
# STRUCTURAL MATRICES AND DYNAMIC PROPERTIES
def ASSEMBLE_K(k_story):
    # ASSEMBLE_K: tridiagonal shear-building stiffness matrix from the story stiffnesses.
    N = len(k_story)
    K = np.zeros((N, N))
    for i in range(N):
        K[i, i] += k_story[i]
        if i + 1 < N:
            K[i, i] += k_story[i + 1]
            K[i, i + 1] -= k_story[i + 1]
            K[i + 1, i] -= k_story[i + 1]
    return K

def MODAL_PROPERTIES(Displacement, Force, STORY_COFF, MASS):
    # MODAL_PROPERTIES: omega, mode shapes, K0, M of the INITIAL elastic structure.
    k0 = Force[0] / Displacement[0]
    K0 = ASSEMBLE_K(np.asarray(STORY_COFF, float) * k0)
    M = np.diag(MASS)
    Mih = np.diag(1.0 / np.sqrt(MASS))
    w2, phi = np.linalg.eigh(Mih @ K0 @ Mih)
    DATA = np.sqrt(w2), Mih @ phi, K0, M
    return DATA

def RAYLEIGH_COEFFICIENTS(omega, xi, modes=(1, 2)):
    # RAYLEIGH_COEFFICIENTS: a0, a1 so that C = a0*M + a1*K0 gives xi in the two chosen modes.
    wi, wj = omega[modes[0] - 1], omega[modes[1] - 1]
    DATA = 2.0 * xi * wi * wj / (wi + wj), 2.0 * xi / (wi + wj)
    return DATA

def SCALE_MASS_TO_PERIOD(Displacement, Force, STORY_COFF, MASS_SHAPE, T1_target):
    # SCALE_MASS_TO_PERIOD: scales floor masses (keeping ratios) so that T1 = T1_target.
    shape = np.asarray(MASS_SHAPE, float)
    omega, _, _, _ = MODAL_PROPERTIES(Displacement, Force, STORY_COFF, shape)
    DATA = shape * (omega[0] * T1_target / (2 * np.pi)) ** 2
    return DATA

def MODAL_PARTICIPATION(phi, MASS):
    # MODAL_PARTICIPATION: Gamma_n = phi_n^T M r / (phi_n^T M phi_n)  (r = 1).
    DATA = np.array([(phi[:, n] @ MASS) / (phi[:, n] @ (MASS * phi[:, n])) for n in range(phi.shape[1])])
    return DATA

def ELASTIC_RESONANCE_ENVELOPE(t, A_ms2, omega, phi, MASS, xi):
    """
    ELASTIC_RESONANCE_ENVELOPE: mode-1 resonance envelope of the ROOF displacement (elastic structure)
        u_roof,env(t) = Gamma1 * phi1_roof * A/w1^2 * (1 - exp(-xi w1 t)) / (2 xi)
    Valid for w_exc = w1 (the other modes are neglected).
    """
    G1 = MODAL_PARTICIPATION(phi, MASS)[0]
    DATA = abs(G1 * phi[-1, 0]) * A_ms2 / omega[0] ** 2 * (1.0 - np.exp(-xi * omega[0] * t)) / (2.0 * xi)
    return DATA

#%% ---------------------------------------------------------------
# NUMERICAL: Newmark-beta + Newton-Raphson, N-story shear building (ELASTIC or INELASTIC)
def MDOF_NUMERICAL_DYNAMIC_NEWMARK(MAT_TYPE, Displacement, Force, STORY_COFF, MASS, ag, dt, xi,
                                   MAX_ITERATIONS, MAX_TOLERANCE, MODES=(1, 2), VERBOSE=True):
    """
    MDOF_NUMERICAL_DYNAMIC_NEWMARK: nonlinear (or linear) time-history analysis with Newmark-beta
    (average acceleration) and full Newton-Raphson iteration at each step.
    MAT_TYPE = 'ELASTIC' | 'INELASTIC'
    """
    # Newmark-beta method parameters
    gamma, beta = 0.5, 0.25

    scale = np.asarray(STORY_COFF, float)
    MASS = np.asarray(MASS, float)
    N = len(scale)
    SPRING, INITIAL_STATE, k0 = MAKE_HYSTERESIS(MAT_TYPE, Displacement, Force)
    F_ref = scale.max() * np.max(Force)                 # normalisation of the residual norm
    k_floor = 1.0e-8 * k0 * scale.min()                 # keeps K_t non-singular on flat branches

    omega, phi, K0, M = MODAL_PROPERTIES(Displacement, Force, STORY_COFF, MASS)
    a0, a1 = RAYLEIGH_COEFFICIENTS(omega, xi, MODES)
    C = a0 * M + a1 * K0                                # constant Rayleigh damping matrix
    r = np.ones(N)

    def ASSEMBLE(k_story):
        k_story = np.where(np.abs(k_story) < k_floor, k_floor, k_story)
        return ASSEMBLE_K(k_story)

    def EVALUATE(u_vec, states):
        drift = np.diff(np.concatenate(([0.0], u_vec)))
        V, k, trial = np.zeros(N), np.zeros(N), []
        for i in range(N):
            f, ki, ti = SPRING(drift[i], states[i])
            V[i], k[i] = scale[i] * f, scale[i] * ki
            trial.append(ti)
        f_int = V - np.concatenate((V[1:], [0.0]))
        return V, k, f_int, trial

    states = [INITIAL_STATE() for _ in range(N)]
    u, v, a = np.zeros(N), np.zeros(N), np.zeros(N)

    n = len(ag)
    U, VEL, ACC = np.zeros((n, N)), np.zeros((n, N)), np.zeros((n, N))
    VS = np.zeros((n, N))
    ITER, R_final = np.zeros(n, dtype=int), np.zeros(n)

    for i in range(1, n):
        p_new = -MASS * r * ag[i]
        u_new = u.copy()

        it = 0
        while True:
            a_new = (u_new - u) / (beta * dt**2) - v / (beta * dt) - (1.0 / (2 * beta) - 1.0) * a
            v_new = v + dt * ((1 - gamma) * a + gamma * a_new)

            V, k, f_int, trial = EVALUATE(u_new, states)
            R = M @ a_new + C @ v_new + f_int - p_new
            DX = np.linalg.norm(R) / F_ref
            if DX <= MAX_TOLERANCE or it >= MAX_ITERATIONS:
                break
            K_eff = ASSEMBLE(k) + gamma / (beta * dt) * C + M / (beta * dt**2)
            u_new = u_new - np.linalg.solve(K_eff, R)
            it += 1

        R_final[i], ITER[i] = DX, it

        if DX > MAX_TOLERANCE:
            if VERBOSE:
                print(f'(-) [{MAT_TYPE}] Step {i}: NOT converged, |R|/Fref = {DX:.3e}')
            n = i
            break

        states, u, v, a = trial, u_new, v_new, a_new
        U[i], VEL[i], ACC[i], VS[i] = u, v, a, V

    U, VEL, ACC, VS = U[:n], VEL[:n], ACC[:n], VS[:n]
    drift = np.diff(np.hstack((np.zeros((n, 1)), U)), axis=1)

    DATA = dict(t=np.arange(n) * dt, U_floor=U, V_floor=VEL, A_floor=ACC, drift=drift,
                V_story=VS, base_reaction=-VS[:, 0], ITER=ITER[:n], R_final=R_final[:n],
                omega=omega, phi=phi, a0=a0, a1=a1)
    
    return DATA

#%% ---------------------------------------------------------------
# OPENSEES: transient analysis with uniform base excitation (ELASTIC or INELASTIC)
def MDOF_OPENSEES_DYNAMIC(MAT_TYPE, Displacement, Force, STORY_COFF, MASS, ag_raw, dt, xi,
                          GM_FACTOR, MAX_ITERATIONS, MAX_TOLERANCE, MODES=(1, 2)):
    """
    MDOF_OPENSEES_DYNAMIC: same building in OpenSeesPy (zeroLength + Elastic / HystereticSM springs,
    lumped masses, Rayleigh on the initial stiffness, UniformExcitation, Newmark, Transient).
    """
    import openseespy.opensees as ops
    import ANALYSIS_FUNCTION as S02

    # Newmark-beta method parameters
    gamma, beta = 0.5, 0.25
    N = len(STORY_COFF)
    
    # Reset model
    ops.wipe()
    ops.model('basic', '-ndm', 1, '-ndf', 1)
    
    # Nodes: 0 = ground, 1..N = floors
    for n_ in range(N + 1):
        ops.node(n_, 0.0)
        
    # Constrains    
    ops.fix(0, 1)
    
    # Masses
    for i in range(1, N + 1):
        ops.mass(i, float(MASS[i - 1]))

    for i in range(1, N + 1):
        s = STORY_COFF[i - 1]
        if MAT_TYPE == 'ELASTIC':
            ops.uniaxialMaterial('Elastic', i, s * Force[0] / Displacement[0])
        else:
            pos, neg = [], []
            for f, d in zip(Force, Displacement):
                pos.extend([s * f, d]); neg.extend([-s * f, -d])
            ops.uniaxialMaterial('HystereticSM', i, *pos, *neg, 1.0, 1.0, 0.0, 0.0, 0.0)
            # INFO LINK: https://opensees.github.io/OpenSeesDocumentation/user/manual/material/uniaxialMaterials/HystereticSM.html

        # '-doRayleigh', 1 is REQUIRED: zeroLength ignores the stiffness-proportional term by default
        ops.element('zeroLength', i, i - 1, i, '-mat', i, '-dir', 1, '-doRayleigh', 1)
        # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/ZeroLength.html


    omega, _, _, _ = MODAL_PROPERTIES(Displacement, Force, STORY_COFF, np.asarray(MASS, float))
    a0, a1 = RAYLEIGH_COEFFICIENTS(omega, xi, MODES)
    ops.rayleigh(a0, 0.0, a1, 0.0)                       # a1 on INITIAL stiffness -> same C as numerical
    # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/reyleigh.html
    
    # ground motion
    ops.timeSeries('Path', 1, '-dt', dt, '-values', *ag_raw, '-factor', GM_FACTOR)
    # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/pathTs.html
    ops.pattern('UniformExcitation', 1, 1, '-accel', 1)
    # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/uniformExcitation.html

    ops.system('BandGeneral')
    ops.numberer('Plain')
    ops.constraints('Plain')
    ops.test('NormDispIncr', MAX_TOLERANCE, MAX_ITERATIONS) 
    # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/normDispIncr.html
    
    if MAT_TYPE == 'INELASTIC':
        ops.algorithm('Newton')  # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/algorithm.html
    if MAT_TYPE == 'ELASTIC':
        ops.algorithm('Linear')
        
    ops.integrator('Newmark', gamma, beta) # INFO LINK: https://opensees.github.io/OpenSeesDocumentation/user/manual/analysis/integrator/Newmark.html
    ops.analysis('Transient')              # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/analysis.html

    t_os, U_os, F_os, V_os = [0.0], [np.zeros(N)], [0.0], [np.zeros(N)]
    for i in range(1, len(ag_raw)):
        OK = ops.analyze(1, dt)
        if OK != 0 and S02 is not None:
            S02.ANALYSIS(OK, 1, MAX_TOLERANCE, MAX_ITERATIONS)
        ops.reactions()
        t_os.append(ops.getTime())
        U_os.append([ops.nodeDisp(n_, 1) for n_ in range(1, N + 1)])
        F_os.append(ops.nodeReaction(0, 1))
        V_os.append([-ops.eleResponse(j, 'force')[0] for j in range(1, N + 1)])

    U_floor = np.array(U_os)
    drift = np.diff(np.hstack((np.zeros((len(U_floor), 1)), U_floor)), axis=1)
    
    DATA = dict(t=np.array(t_os), U_floor=U_floor, drift=drift,
                base_reaction=np.array(F_os), V_story=np.array(V_os))
    
    return DATA

#%% ---------------------------------------------------------------
# FREQUENCY SWEEP (resonance curve): peak roof displacement vs. w_exc/w1
def FREQUENCY_SWEEP(MAT_TYPE, Displacement, Force, STORY_COFF, MASS, omega1, ratios, A_g, GM_FACTOR,
                    dt, duration, xi, MAX_ITERATIONS, MAX_TOLERANCE, MODES):
    """
    FREQUENCY_SWEEP: repeats the numerical time-history for several excitation frequencies and returns
    the peak roof displacement of each run (the resonance / frequency-response curve).
    """
    peaks = []
    for rt in ratios:
        _, ag_raw = HARMONIC_GROUND_MOTION(A_g, rt * omega1, dt, duration)
        R = MDOF_NUMERICAL_DYNAMIC_NEWMARK(MAT_TYPE, Displacement, Force, STORY_COFF, MASS, ag_raw * GM_FACTOR,
                                           dt, xi, MAX_ITERATIONS, MAX_TOLERANCE, MODES, VERBOSE=False)
        peaks.append(np.abs(R['U_floor'][:, -1]).max())
    return np.array(peaks)

#%% ---------------------------------------------------------------
# MAIN
if __name__ == '__main__':
    #%% BACKBONE (per unit story; units: N, m, kg, s)
    FY, DY = 2000.0, 0.01                 # Yield force & drift
    FU, DU = 1.2 * FY, DY * 10            # Ultimate (peak) force & drift
    FR1, DR1 = FY / 4,  DY * 12           # 1st residual / post-peak point
    FR2, DR2 = FY / 10, DY * 15           # 2nd residual / post-peak point
    Force = np.array([FY, FU, FR1, FR2])
    Displacement = np.array([DY, DU, DR1, DR2])

    #%% BUILDING
    N_STORY = 10
    STORY_COFF = np.ones(N_STORY)
    MASS_SHAPE = np.ones(N_STORY)
    T1 = 1.0                              # target first-mode period (s)
    XI = 0.05
    MODES = (1, 2)
    MASS = SCALE_MASS_TO_PERIOD(Displacement, Force, STORY_COFF, MASS_SHAPE, T1)

    omega, phi, _, _ = MODAL_PROPERTIES(Displacement, Force, STORY_COFF, MASS)
    print('Periods of the first 3 modes [s]:', np.round(2 * np.pi / omega[:3], 4))
    print(f'Floor mass = {MASS[0]:.3f},  w1 = {omega[0]:.4f} rad/s')

    #%% RESONANCE EXCITATION
    DT = 0.01                             # [s] time step
    DURATION = 20.0                       # [s] long enough for the elastic response to reach ~steady state
    FREQ_RATIO = 1.0                      # w_exc / w1  (1.0 = RESONANCE)
    A_G = 0.05                            # [g] harmonic ground-acceleration amplitude
    GM_UNIT_G = 9.81                      # g -> m/s^2
    GM_FACTOR = GM_UNIT_G
    OMEGA_EXC = FREQ_RATIO * omega[0]     # <-- taken from the structure, not typed by hand
    print(f'Excitation: w_exc = {OMEGA_EXC:.4f} rad/s  (ratio {FREQ_RATIO}),  A = {A_G} g')

    t_g, ag_raw = HARMONIC_GROUND_MOTION(A_G, OMEGA_EXC, DT, DURATION)
    ag = ag_raw * GM_FACTOR

    MAX_ITERATIONS = 50
    MAX_TOLERANCE = 1.0e-6
    RUN_OPENSEES = True                   # set False if OpenSeesPy is not installed
    RUN_SWEEP = True                      # frequency-response curve (extra runs)

    #%% RUN ELASTIC AND INELASTIC
    NUM, OS = {}, {}
    for MAT in ('ELASTIC', 'INELASTIC'):
        NUM[MAT] = MDOF_NUMERICAL_DYNAMIC_NEWMARK(MAT, Displacement, Force, STORY_COFF, MASS, ag, DT, XI,
                                                  MAX_ITERATIONS, MAX_TOLERANCE, MODES)
        print(f'\n=== {MAT} ===')
        print(f'Rayleigh: a0 = {NUM[MAT]["a0"]:.5f},  a1 = {NUM[MAT]["a1"]:.5f}')
        print(f'max |roof U| = {np.abs(NUM[MAT]["U_floor"][:, -1]).max():.4e} m   '
              f'max |base shear| = {np.abs(NUM[MAT]["base_reaction"]).max():.4e} N   '
              f'max Newton its = {NUM[MAT]["ITER"].max()}')
        print('Peak drift / yield drift per story:', np.round(np.abs(NUM[MAT]['drift']).max(axis=0) / DY, 2))

        if RUN_OPENSEES:
            OS[MAT] = MDOF_OPENSEES_DYNAMIC(MAT, Displacement, Force, STORY_COFF, MASS, ag_raw, DT, XI,
                                            GM_FACTOR, MAX_ITERATIONS, MAX_TOLERANCE, MODES)
            n = min(len(NUM[MAT]['t']), len(OS[MAT]['t']))
            errU = np.abs(OS[MAT]['U_floor'][:n] - NUM[MAT]['U_floor'][:n]).max()
            errF = np.abs(OS[MAT]['base_reaction'][:n] - NUM[MAT]['base_reaction'][:n]).max()
            print(f'vs OpenSees: floor disp max abs err = {errU:.3e} '
                  f'(rel {errU / np.abs(NUM[MAT]["U_floor"]).max():.3e}),  base shear max abs err = {errF:.3e}')

    #%% Elastic closed-form envelope
    t_e = NUM['ELASTIC']['t']
    env = ELASTIC_RESONANCE_ENVELOPE(t_e, A_G * GM_FACTOR, omega, phi, MASS, XI)
    print(f'\nElastic mode-1 steady-state roof amplitude (theory) = {env[-1]:.4e} m')
    print(f'Elastic numerical peak roof displacement           = {np.abs(NUM["ELASTIC"]["U_floor"][:, -1]).max():.4e} m')

    #%% Frequency sweep
    if RUN_SWEEP:
        ratios = np.linspace(0.1, 1.5, 61)
        SWEEP = {m: FREQUENCY_SWEEP(m, Displacement, Force, STORY_COFF, MASS, omega[0], ratios, A_G, GM_FACTOR,
                                    DT, DURATION, XI, MAX_ITERATIONS, MAX_TOLERANCE, MODES)
                 for m in ('ELASTIC', 'INELASTIC')}

    #%% PLOTS
    fig, ax = plt.subplots(2, 3, figsize=(19, 10))
    colors = {'ELASTIC': 'tab:blue', 'INELASTIC': 'tab:red'}

    ax[0, 0].plot(t_g, ag, 'g')
    ax[0, 0].set_title(f'Resonant ground acceleration  (w_exc = {FREQ_RATIO:.2f} w1 = {OMEGA_EXC:.3f} rad/s)')
    ax[0, 0].set_xlabel('Time [s]'); ax[0, 0].set_ylabel('ag [m/s^2]')

    for j, MAT in enumerate(('ELASTIC', 'INELASTIC')):
        a_ = ax[0, 1 + j]
        a_.plot(NUM[MAT]['t'], NUM[MAT]['U_floor'][:, -1], 'k', lw=3, label='Numerical')
        if MAT in OS:
            a_.plot(OS[MAT]['t'], OS[MAT]['U_floor'][:, -1], 'r--', lw=2, label='OpenSeesPy')
        if MAT == 'ELASTIC' and FREQ_RATIO == 1.0:
            a_.plot(t_e, env, 'b:', lw=2, label='Theory envelope (mode 1)')
            a_.plot(t_e, -env, 'b:', lw=2)
        a_.set_title(f'{MAT}: roof displacement'); a_.set_xlabel('Time [s]')
        a_.set_ylabel('Displacement [m]'); a_.legend()

    for MAT in ('ELASTIC', 'INELASTIC'):
        ax[1, 0].plot(NUM[MAT]['drift'][:, 0], NUM[MAT]['V_story'][:, 0], color=colors[MAT], lw=2, label=MAT)
    ax[1, 0].set_title('Story-1 hysteresis'); ax[1, 0].set_xlabel('Story drift [m]')
    ax[1, 0].set_ylabel('Story shear [N]'); ax[1, 0].legend()

    for MAT in ('ELASTIC', 'INELASTIC'):
        ax[1, 1].plot(np.abs(NUM[MAT]['drift']).max(axis=0) / DY, np.arange(1, N_STORY + 1), 'o-',
                      color=colors[MAT], lw=2, label=MAT)
    ax[1, 1].axvline(1.0, color='gray', ls='--', label='Yield drift')
    ax[1, 1].set_title('Peak story drift profile'); ax[1, 1].set_xlabel('Peak drift / yield drift')
    ax[1, 1].set_ylabel('Story'); ax[1, 1].legend()

    if RUN_SWEEP:
        for MAT in ('ELASTIC', 'INELASTIC'):
            ax[1, 2].plot(ratios, SWEEP[MAT], 'o-', color=colors[MAT], lw=2, label=MAT)
        ax[1, 2].axvline(1.0, color='gray', ls='--')
        ax[1, 2].set_title(f'Resonance curve (peak roof disp., {DURATION:.0f} s of excitation)')
        ax[1, 2].set_xlabel('w_exc / w1'); ax[1, 2].set_ylabel('Peak roof displacement [m]'); ax[1, 2].legend()

    for a_ in ax.ravel(): a_.grid(True)
    plt.tight_layout()
    plt.savefig('MDOF_DYNAMIC_TIME_HISTORY_RESONANCE.png', dpi=150)
    plt.show()

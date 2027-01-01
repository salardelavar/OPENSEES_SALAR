###################################################################################################
#                >> IN THE NAME OF ALLAH, THE MOST GRACIOUS, THE MOST MERCIFUL <<                 #
#   ELASTIC vs. INELASTIC RESPONSE SPECTRA (BASE REACTION, DISPLACEMENT, VELOCITY, ACCELERATION)  #
#            OF A NONLINEAR HYSTERETIC MDOF SHEAR BUILDING UNDER GROUND MOTION                    #
#-------------------------------------------------------------------------------------------------#
#                  FINITE ELEMENT METHOD IN PYTHON AND OPENSEESPY VERIFICATIONS                   #
#   NEWMARK-BETA + NEWTON-RAPHSON  vs.  OPENSEESPY (HystereticSM, Transient analysis)             #
#-------------------------------------------------------------------------------------------------#
#             THIS PYTHON SCRIPT IS WRITTEN BY SALAR DELAVAR GHASHGHAEI (QASHQAI)                 #
#                               E-mail:salar.d.ghashghaei@gmail.com                               #
###################################################################################################
"""
 This Python script implements a verification framework for the elastic and inelastic
 seismic response of an N-story shear building (one lateral degree of freedom per floor) 
 under recorded ground motion, comparing a custom pure-Python Newmark-average-acceleration +
 Newton-Raphson solver against OpenSeesPy (zeroLength elements with Elastic or HystereticSM 
 materials, UniformExcitation, and Newmark integrator). It first builds the structural model
 by assembling the initial stiffness matrix from story stiffnesses (auto-scaled so the
 fundamental period equals a prescribed T1 when stiffnesses are not supplied), assigns story
 yield shears proportional to the mass above each story via a constant yield coefficient Cy,
 constructs identical multi-linear peak-oriented hysteretic backbones for every story, and
 forms Rayleigh damping matched to the first two modes; the custom integrator then solves 
 the residual force equilibrium at each time step with a consistent tangent, while the
 OpenSees counterpart recovers failed steps by trying alternative convergence tests and
 algorithms. From the resulting time histories the script extracts peak absolute accelerations (PGA),
 relative velocities (PGV) and displacements (PGD), story shears (base reaction = story-1 shear)
 and inter-story drifts, computes both elastic and inelastic ground-motion response
 spectra (base-shear coefficient, Sd, Sv, Sa) with the same backbone rule, and evaluates
 linear floor spectra driven by the absolute accelerations of every floor of the inelastic
 building; finally it generates multi-panel comparison plots of story profiles, time
 histories, hysteresis loops, ground spectra and floor spectra, together with quantitative
 relative-error statistics between the two solvers, thereby demonstrating that the
 independent numerical implementation reproduces OpenSeesPy results to high accuracy for
 both elastic and inelastic regimes.

MODEL: N-story shear building, one lateral DOF per floor (floor i = node i, ground = node 0).
       Each story is a nonlinear spring between floor i-1 and floor i (drift d_i = u_i - u_(i-1)).

    M u'' + C u' + f_int(u, history) = -M r ag(t)           r = {1,...,1}
    f_int[i] = Fs_i - Fs_(i+1)                                (Fs_i = story-i shear, Fs_(N+1) = 0)

DAMPING: Rayleigh  C = a0 M + a1 K0  (K0 = INITIAL stiffness, so OpenSees `betaKinit` is identical),
         fitted to xi at modes 1 and 2.

STRENGTH RULE (same idea as the SDOF script): story yield shear Vy_i = CY * g * (mass above story i),
         i.e. the same yield-acceleration coefficient for the building, and story stiffness
         k_i proportional to Vy_i (uniform yield drift, no built-in soft story). The stiffness is then
         scaled so the first-mode period equals T1. Backbone of every story:
             D = DY_i*[1, 10, 12, 15],   F = Vy_i*[1, 1.2, 0.25, 0.1]
         (Override STORY_MASS / STORY_K in the MAIN block for any other building.)

OUTPUTS (per floor, four cases: NUMERICAL / OPENSEES x ELASTIC / INELASTIC):
    PGA : max |u'' + ag|       absolute acceleration          [m/s^2]  (ground level = max|ag|)
    PGV : max |u'|             velocity relative to ground    [m/s]
    PGD : max |u|              displacement relative to ground[m]
    Reaction : max |Fs_i|      story shear (= restoring force of story spring) [N]
               story 1 = BASE REACTION
RESPONSE SPECTRA (5 % damped SDOF oscillators, periods PERIODS):
    GROUND-MOTION spectra : elastic and inelastic (same backbone rule as the SDOF script) SDOF oscillators under ag:
                            base-shear coefficient Fs/(m g), Sd, Sv, Sa. The building periods T1, T2, ... are marked.
    FLOOR spectra         : elastic SDOF oscillators attached to every floor, driven by that floor's ABSOLUTE
                            acceleration history (inelastic building): Sa, Sv, Sd of ground + all floors.
"""
# BOOK: Dynamics of Structures in SI Units -  Anil Kumar Chopra
'https://share.google/TDN5O4eWmw5pH8zUH'
# BOOK: Differential Equations for Engineers-Wei-Chau Xie-CAMBRIDGE-2010

import numpy as np
import matplotlib.pyplot as plt
import PLOT_FORCE_DISP_FUN as S01          # backbone plot (your function)

# Units: N, m, kg, s.
#%% ---------------------------------------------------------------
# BUILDING DEFINITION
def ASSEMBLE_K(k):
    # Shear-building stiffness matrix from story stiffnesses k[0..N-1] (story i connects floor i-1 and i)
    N = len(k)
    K = np.zeros((N, N))
    for i in range(N):
        K[i, i] += k[i]
        if i > 0:
            K[i - 1, i - 1] += k[i]
            K[i, i - 1] -= k[i]
            K[i - 1, i] -= k[i]
    return K

def MODES(m, k):
    # Natural circular frequencies (ascending) and mode shapes of M u'' + K u = 0.
    K = ASSEMBLE_K(k)
    Mh = np.diag(1.0 / np.sqrt(m))
    lam, phi = np.linalg.eigh(Mh @ K @ Mh)
    return np.sqrt(lam), Mh @ phi

def BUILD_BUILDING(m, k, CY, g, D_MULT, F_MULT, T1, xi):
    """
    BUILD_BUILDING() : Builds story backbones, mass vector, Rayleigh damping matrix for the shear building.
    If k is None the stiffness is proportional to the story yield shear and scaled to give period T1.
    """
    m = np.asarray(m, float)
    N = len(m)
    mass_above = np.cumsum(m[::-1])[::-1]                 # mass carried by each story
    VY = CY * g * mass_above                              # story yield shear
    if k is None:
        k = VY / VY[0]                                    # arbitrary scale, fixed below
        w1 = MODES(m, k)[0][0]
        k = k * ((2 * np.pi / T1) / w1) ** 2              # scale so that T1 is matched exactly (w ~ sqrt(k))
    k = np.asarray(k, float)
    w, phi = MODES(m, k)
    DY = VY / k
    D = DY[:, None] * np.asarray(D_MULT, float)[None, :]  # (N,4) story drift backbone
    F = VY[:, None] * np.asarray(F_MULT, float)[None, :]  # (N,4) story shear backbone
    # Rayleigh C = a0 M + a1 K0 (modes 1 and 2)
    if N > 1:
        a0 = 2 * xi * w[0] * w[1] / (w[0] + w[1])
        a1 = 2 * xi / (w[0] + w[1])
    else:
        a0, a1 = 2 * xi * w[0], 0.0
    C = a0 * np.diag(m) + a1 * ASSEMBLE_K(k)
    return dict(m=m, k=k, D=D, F=F, VY=VY, DY=DY, w=w, phi=phi, a0=a0, a1=a1, C=C, N=N)

#%% ---------------------------------------------------------------
# SPRINGS (pure functions of committed state + trial displacement) - SAME RULES AS THE SDOF SCRIPT
def MAKE_HYSTERESIS(Displacement, Force):
    """
    MAKE_HYSTERESIS() : Creates a pure peak-oriented hysteretic spring function (plus its initial state and k_0)
    from the backbone points.
    """
    D = np.concatenate(([0.0], Displacement))
    F = np.concatenate(([0.0], Force))
    slopes = np.diff(F) / np.diff(D)
    k0 = slopes[0]

    def BACKBONE(x):
        if x >= D[-1]:
            return F[-1], 0.0
        seg = np.searchsorted(D, x, side='right') - 1
        return np.interp(x, D, F), slopes[seg]

    def INITIAL_STATE():
        return dict(u=0.0, f=0.0, d=1, u_rev=0.0, f_rev=0.0, u_a=0.0, f_a=0.0,
                    umax=D[1], fmax=F[1], umin=-D[1], fmin=-F[1])

    def SPRING(u, st):
        st = dict(st)
        du = u - st['u']
        if du != 0 and np.sign(du) != st['d']:
            st['u_a'], st['f_a'] = st['u_rev'], st['f_rev']
            st['u_rev'], st['f_rev'], st['d'] = st['u'], st['f'], int(np.sign(du))
        d = st['d']
        x, xr, gr = d * u, d * st['u_rev'], d * st['f_rev']
        xt, gt = (st['umax'], st['fmax']) if d == 1 else (-st['umin'], -st['fmin'])
        xz = xr - gr / k0
        if x >= xt:
            g_, k = BACKBONE(x)
        elif x <= xz:
            g_, k = gr + k0 * (x - xr), k0
        elif gr > 0:
            xa, ga = d * st['u_a'], d * st['f_a']
            if ga > gr and x <= xa:
                g_, k = gr + k0 * (x - xr), k0
            elif ga > gr:
                k = (gt - ga) / (xt - xa)
                g_ = ga + k * (x - xa)
            else:
                k = (gt - gr) / (xt - xr)
                g_ = gr + k * (x - xr)
        else:
            k = gt / (xt - xz)
            g_ = k * (x - xz)
        f = d * g_
        st['u'], st['f'] = u, f
        if u > st['umax']: st['umax'], st['fmax'] = u, f
        if u < st['umin']: st['umin'], st['fmin'] = u, f
        return f, k, st
    
    DATA = SPRING, INITIAL_STATE, k0
    return DATA

def MAKE_ELASTIC(k0):
    """
    MAKE_ELASTIC() : Creates a pure linear-elastic spring function that has the same call signature
    as the hysteretic spring.
    """
    def SPRING(u, st):
        return k0 * u, k0, st
    
    DATA = SPRING, (lambda: dict()), k0
    return DATA

#%% ---------------------------------------------------------------
# NUMERICAL: Newmark-beta + Newton-Raphson for the MDOF shear building
def MDOF_NUMERICAL(MAT_TYPE, B, ag, dt, MAX_ITERATIONS, MAX_TOLERANCE):
    """
    MDOF_NUMERICAL() : Integrates the N-DOF building with Newmark average-acceleration + Newton-Raphson on
    the residual vector R = M a + C v + f_int - p, with the consistent tangent K_t + g/(b dt) C + M/(b dt^2).
    """
    gamma, beta = 0.5, 0.25
    N, m, C, D, F = B['N'], B['m'], B['C'], B['D'], B['F']
    Md = np.diag(m)
    SPR, ST = [], []
    for s in range(N):
        if MAT_TYPE == 'INELASTIC':
            sp, ini, _ = MAKE_HYSTERESIS(D[s], F[s])
        else:
            sp, ini, _ = MAKE_ELASTIC(F[s, 0] / D[s, 0])
        SPR.append(sp); ST.append(ini())
    F_ref = np.max(F)
    k_floor = 1.0e-8 * B['k'].min()

    u, v, a = np.zeros(N), np.zeros(N), np.zeros(N)
    n = len(ag)
    U, V, A, SH, DR = (np.zeros((n, N)) for _ in range(5))
    for i in range(1, n):
        p_new = -m * ag[i]
        u_new, it = u.copy(), 0
        while True:
            a_new = (u_new - u) / (beta * dt**2) - v / (beta * dt) - (1 / (2 * beta) - 1) * a
            v_new = v + dt * ((1 - gamma) * a + gamma * a_new)
            drift = np.diff(np.concatenate(([0.0], u_new)))
            fs, ks, trial = np.zeros(N), np.zeros(N), []
            for s in range(N):
                fs[s], ks[s], tr = SPR[s](drift[s], ST[s])
                trial.append(tr)
            f_int = fs - np.append(fs[1:], 0.0)
            R = m * a_new + C @ v_new + f_int - p_new
            err = np.linalg.norm(R) / F_ref
            if err <= MAX_TOLERANCE or it >= MAX_ITERATIONS:
                break
            ks = np.where(np.abs(ks) > k_floor, ks, k_floor)
            K_eff = ASSEMBLE_K(ks) + gamma / (beta * dt) * C + Md / (beta * dt**2)
            u_new = u_new - np.linalg.solve(K_eff, R)
            it += 1
        if err > MAX_TOLERANCE:
            print(f'   (-) numerical step {i} NOT converged ({MAT_TYPE}), |R|/Fref = {err:.2e}')
            n = i
            break
        ST, u, v, a = trial, u_new, v_new, a_new
        U[i], V[i], A[i], SH[i], DR[i] = u, v, a, fs, drift
    
    DATA = dict(t=np.arange(n) * dt, u=U[:n], v=V[:n], a_abs=A[:n] + ag[:n, None],
                shear=SH[:n], drift=DR[:n], reaction=SH[:n, 0])
                
    return DATA

#%% ---------------------------------------------------------------
# OPENSEES: MDOF shear building
def OS_RECOVER(ops, dt, TOL, MAXIT):
    # Retry ONE failed transient step with other tests/algorithms; restore the defaults on success.
    for test in ['NormDispIncr', 'RelativeEnergyIncr', 'NormUnbalance']:
        for alg in [('KrylovNewton',), ('KrylovNewton', '-initial'), ('NewtonLineSearch',), ('ModifiedNewton', '-initial'), ('BFGS',)]:
            ops.test(test, TOL, MAXIT * 4)
            ops.algorithm(*alg)
            if ops.analyze(1, dt) == 0:
                ops.test('NormDispIncr', TOL, MAXIT)
                ops.algorithm('Newton')
                return 0
    return -1

def MDOF_OPENSEES(MAT_TYPE, B, ag_raw, dt, GM_FACTOR, MAX_ITERATIONS, MAX_TOLERANCE):
    """
    MDOF_OPENSEES() : Builds and analyzes the identical building in OpenSeesPy
    (one zeroLength + Elastic/HystereticSM per story + UniformExcitation + Newmark).
    """
    import openseespy.opensees as ops
    # Newmark-beta method parameters
    gamma, beta = 0.5, 0.25
    
    N, m, D, F = B['N'], B['m'], B['D'], B['F']

    # Reset model
    ops.wipe()
    ops.model('basic', '-ndm', 1, '-ndf', 1)
    
    # Nodes
    for i in range(N + 1):
        ops.node(i, 0.0)
        
    # Constrains    
    ops.fix(0, 1)
    
    # Mass
    for i in range(1, N + 1):
        ops.mass(i, float(m[i - 1]))

    for s in range(1, N + 1):                                    # material tag = element tag = story number
        if MAT_TYPE == 'ELASTIC':
            ops.uniaxialMaterial('Elastic', s, float(F[s - 1, 0] / D[s - 1, 0]))
        else:
            pos, neg = [], []
            for f, d in zip(F[s - 1], D[s - 1]):
                pos.extend([float(f), float(d)]); neg.extend([-float(f), -float(d)])
            ops.uniaxialMaterial('HystereticSM', s, *pos, *neg, 1.0, 1.0, 0.0, 0.0, 0.0)
            # INFO LINK: https://opensees.github.io/OpenSeesDocumentation/user/manual/material/uniaxialMaterials/HystereticSM.html

        ops.element('zeroLength', s, s - 1, s, '-mat', s, '-dir', 1, '-doRayleigh', 1)   # -doRayleigh: REQUIRED for betaKinit damping
        # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/ZeroLength.html

    ops.rayleigh(float(B['a0']), 0.0, float(B['a1']), 0.0)       # C = a0*M + a1*K_initial (betaKinit)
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
    ops.algorithm('Linear' if MAT_TYPE == 'ELASTIC' else 'Newton') # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/algorithm.html
    ops.integrator('Newmark', gamma, beta) # INFO LINK: https://opensees.github.io/OpenSeesDocumentation/user/manual/analysis/integrator/Newmark.html
    ops.analysis('Transient')              # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/analysis.html

    n = len(ag_raw)
    ag = ag_raw * GM_FACTOR
    U, V, A, SH, DR = (np.zeros((n, N)) for _ in range(5))
    A[0, :] = ag[0]                                              # at rest: relative acc. = 0 -> absolute = ag(0)
    for i in range(1, n):
        OK = ops.analyze(1, dt)
        if OK != 0:
            OK = OS_RECOVER(ops, dt, MAX_TOLERANCE, MAX_ITERATIONS)
        if OK != 0:
            print(f'   (-) OpenSees step {i} NOT converged ({MAT_TYPE})')
            n = i
            break
        for fl in range(1, N + 1):
            U[i, fl - 1] = ops.nodeDisp(fl, 1)
            V[i, fl - 1] = ops.nodeVel(fl, 1)
            A[i, fl - 1] = ops.nodeAccel(fl, 1) + ag[i]          # nodeAccel is RELATIVE -> add ground acc.
            SH[i, fl - 1] = -ops.eleResponse(fl, 'force')[0]     # story spring force (+ for positive drift)
        DR[i] = np.diff(np.concatenate(([0.0], U[i])))
    
    DATA = dict(t=np.arange(n) * dt, u=U[:n], v=V[:n], a_abs=A[:n], shear=SH[:n], drift=DR[:n], reaction=SH[:n, 0])    
    return DATA

#%% ---------------------------------------------------------------
# PEAKS PER STORY
def PEAKS(R, ag):
    """
    PEAKS() : Peak values per floor/story: PGA (absolute), PGV, PGD (relative), story shear (reaction),
    peak story drift. Row 0 of each profile is the ground (PGA = max|ag|, PGV = PGD = 0 relative).
    """
    pga = np.concatenate(([np.abs(ag).max()], np.abs(R['a_abs'][1:]).max(axis=0)))   # t=0 sample excluded
    pgv = np.concatenate(([0.0], np.abs(R['v']).max(axis=0)))
    pgd = np.concatenate(([0.0], np.abs(R['u']).max(axis=0)))
    rea = np.abs(R['shear']).max(axis=0)                                              # story 1 = base reaction
    dft = np.abs(R['drift']).max(axis=0)
    
    DATA = dict(PGA=pga, PGV=pgv, PGD=pgd, REA=rea, DRIFT=dft)
    return DATA

#%% ---------------------------------------------------------------
# RESPONSE SPECTRA
def BUILD_BACKBONE(m, T, CY, g, D_MULT, F_MULT):
    """
    BUILD_BACKBONE() : Backbone and initial stiffness of ONE SDOF oscillator of period T with the same
    yield acceleration CY*g for every T (same rule as the SDOF script).
    """
    w = 2 * np.pi / T
    k0 = m * w**2
    FY = CY * m * g
    DY = FY / k0
    
    DATA = DY * np.asarray(D_MULT, float), FY * np.asarray(F_MULT, float), k0, w
    return DATA

def SDOF_NUMERICAL(MAT_TYPE, Displacement, Force, m, w, ag, dt, xi, MAX_ITERATIONS, MAX_TOLERANCE):
    """
    SDOF_NUMERICAL() : One SDOF oscillator, Newmark average-acceleration + Newton-Raphson
    (identical to SDOF_RESPONSE_SPECTRUM.py). Returns peak |reaction|, |u|, |v|, |a_abs|.
    """
    gamma, beta = 0.5, 0.25
    if MAT_TYPE == 'INELASTIC':
        SPRING, INITIAL_STATE, k0 = MAKE_HYSTERESIS(Displacement, Force)
    else:
        SPRING, INITIAL_STATE, k0 = MAKE_ELASTIC(Force[0] / Displacement[0])
    c = 2.0 * xi * w * m
    F_ref = np.max(Force)
    k_floor = 1.0e-8 * k0
    st = INITIAL_STATE()
    u = v = a = 0.0
    pk = np.zeros(4)
    for i in range(1, len(ag)):
        p_new = -m * ag[i]
        u_new, it = u, 0
        while True:
            a_new = (u_new - u) / (beta * dt**2) - v / (beta * dt) - (1 / (2 * beta) - 1) * a
            v_new = v + dt * ((1 - gamma) * a + gamma * a_new)
            f, k, trial = SPRING(u_new, st)
            R = m * a_new + c * v_new + f - p_new
            if abs(R) / F_ref <= MAX_TOLERANCE or it >= MAX_ITERATIONS:
                break
            k = k if abs(k) > k_floor else k_floor
            u_new -= R / (k + gamma / (beta * dt) * c + m / (beta * dt**2))
            it += 1
        if abs(R) / F_ref > MAX_TOLERANCE:
            break                                            # not converged: keep peaks of the shorter record
        st, u, v, a = trial, u_new, v_new, a_new
        pk = np.maximum(pk, [abs(f), abs(u), abs(v), abs(a + ag[i])])
    return pk

def GROUND_SPECTRA(periods, MASS, CY, g, D_MULT, F_MULT, ag, dt, xi, MAX_ITERATIONS, MAX_TOLERANCE):
    """
    GROUND_SPECTRA() : Elastic and inelastic spectra of the ground motion.
    Columns: Fs/(m g), Sd, Sv, Sa.
    """
    SP = {'EL': np.zeros((len(periods), 4)), 'INEL': np.zeros((len(periods), 4))}
    for j, T in enumerate(periods):
        D, F, k0, w = BUILD_BACKBONE(MASS, T, CY, g, D_MULT, F_MULT)
        for tag in SP:
            SP[tag][j] = SDOF_NUMERICAL('ELASTIC' if tag == 'EL' else 'INELASTIC', D, F, MASS, w, ag, dt, xi,
                                        MAX_ITERATIONS, MAX_TOLERANCE)
        SP['EL'][j, 0] /= MASS * g; SP['INEL'][j, 0] /= MASS * g
    return SP

def FLOOR_SPECTRUM(acc, dt, periods, xi):
    """
    FLOOR_SPECTRUM() : Linear SDOF spectrum (Sd, Sv, Sa) for a base/floor ABSOLUTE acceleration history `acc`.
    Newmark average-acceleration (exact for linear systems), vectorized over all periods.
    """
    gamma, beta = 0.5, 0.25
    w = 2 * np.pi / np.asarray(periods, float)
    c = 2 * xi * w
    khat = w**2 + gamma / (beta * dt) * c + 1 / (beta * dt**2)
    u = np.zeros_like(w); v = np.zeros_like(w); a = np.zeros_like(w)
    Sd, Sv, Sa = (np.zeros_like(w) for _ in range(3))
    for i in range(1, len(acc)):
        p = (-acc[i] + (1 / (beta * dt**2) * u + 1 / (beta * dt) * v + (1 / (2 * beta) - 1) * a)
             + c * (gamma / (beta * dt) * u + (gamma / beta - 1) * v + dt * (gamma / (2 * beta) - 1) * a))
        u_new = p / khat
        a_new = (u_new - u) / (beta * dt**2) - v / (beta * dt) - (1 / (2 * beta) - 1) * a
        v_new = v + dt * ((1 - gamma) * a + gamma * a_new)
        u, v, a = u_new, v_new, a_new
        Sd = np.maximum(Sd, np.abs(u)); Sv = np.maximum(Sv, np.abs(v)); Sa = np.maximum(Sa, np.abs(a + acc[i]))
    
    DATA = np.column_stack([Sd, Sv, Sa])
    return DATA

#%% ---------------------------------------------------------------
# MAIN
if __name__ == '__main__':
    # ---- BUILDING ----
    NUM_STORY = 10
    STORY_MASS = [50000.0] * NUM_STORY     # [kg] floor masses, bottom -> top (any length N)
    STORY_K = None                         # None = auto (k ~ Vy, scaled to T1). Or give N values [N/m]
    T1 = 0.6                               # [s] first-mode period (used when STORY_K is None)
    CY = 0.20                              # Yield coefficient: Vy_i = CY * g * (mass above story i)
    G = 9.81
    D_MULT = [1, 10, 12, 15]               # Backbone displacement points / DY
    F_MULT = [1, 1.2, 0.25, 0.1]           # Backbone force points / VY
    XI = 0.05
    PERIODS = np.linspace(0.1, 3.0, 60)    # [s] Spectrum periods
    SDOF_MASS = 5000.0                     # [kg] mass of the spectrum oscillators (results are normalized by m*g)

    # ---- GROUND MOTION ----
    GM_FILE = 'Ground_Acceleration_X.txt'
    DT = 0.01
    GM_UNIT_G = 9.81
    GM_SCALE = 30.0
    ag_raw = np.loadtxt(GM_FILE)
    GM_FACTOR = GM_UNIT_G * GM_SCALE
    ag = ag_raw * GM_FACTOR

    #%% DEFINE ANALYSIS PROPERTIES
    MAX_ITERATIONS = 50      # Convergence iteration for test
    MAX_TOLERANCE = 1.0e-6   # Convergence tolerance for test

    B = BUILD_BUILDING(STORY_MASS, STORY_K, CY, G, D_MULT, F_MULT, T1, XI)
    N = B['N']
    T_modes = 2 * np.pi / B['w']
    print(f'Stories = {N},  periods [s] = ' + ', '.join(f'{t:.3f}' for t in T_modes[:min(N, 5)]))
    print(f'Rayleigh a0 = {B["a0"]:.4f},  a1 = {B["a1"]:.5f}')

    #%% Backbone plot (story 1)
    S01.PLOT_FORCE_DISP_FUN(B['D'][0], B['F'][0])

    #%% ANALYSES
    CASES = ['NUM_EL', 'OS_EL', 'NUM_INEL', 'OS_INEL']
    out = {
        'NUM_EL':   MDOF_NUMERICAL('ELASTIC',   B, ag, DT, MAX_ITERATIONS, MAX_TOLERANCE),
        'OS_EL':    MDOF_OPENSEES ('ELASTIC',   B, ag_raw, DT, GM_FACTOR, MAX_ITERATIONS, MAX_TOLERANCE),
        'NUM_INEL': MDOF_NUMERICAL('INELASTIC', B, ag, DT, MAX_ITERATIONS, MAX_TOLERANCE),
        'OS_INEL':  MDOF_OPENSEES ('INELASTIC', B, ag_raw, DT, GM_FACTOR, MAX_ITERATIONS, MAX_TOLERANCE),
    }
    PK = {c: PEAKS(out[c], ag) for c in CASES}

    #%% REPORT
    for c in CASES:
        print(f'\n{c}:  story |   PGA [m/s2]   PGV [m/s]   PGD [m]   Reaction [N]   max drift/DY')
        for s in range(1, N + 1):
            print(f'        {s:5d} | {PK[c]["PGA"][s]:11.4f} {PK[c]["PGV"][s]:11.4f} {PK[c]["PGD"][s]:10.5f} '
                  f'{PK[c]["REA"][s-1]:13.1f} {PK[c]["DRIFT"][s-1]/B["DY"][s-1]:10.2f}')
    print()
    for tag in ['EL', 'INEL']:
        for q, nme in [('PGA', 'PGA'), ('PGV', 'PGV'), ('PGD', 'PGD'), ('REA', 'Reaction')]:
            ref, os_ = PK['NUM_' + tag][q], PK['OS_' + tag][q]
            err = np.abs(os_ - ref) / np.maximum(ref, 1e-12)
            print(f'{tag:5s} {nme:9s}: max rel. diff (OpenSees vs numerical) = {100 * err[ref > 1e-9].max():.4f} %')

    #%% PLOT 1: story profiles (PGA, PGV, PGD, reaction, drift, ductility)
    floors, stories = np.arange(0, N + 1), np.arange(1, N + 1)
    sty = [('NUM_EL', 'k', '-', 3, 'Numerical - Elastic'), ('OS_EL', 'r', '--', 1.8, 'OpenSeesPy - Elastic'),
           ('NUM_INEL', 'b', '-', 3, 'Numerical - Inelastic'), ('OS_INEL', 'c', '--', 1.8, 'OpenSeesPy - Inelastic')]
    panels = [('PGA', floors, 'PGA (absolute) [m/s$^2$]', 'Floor PGA'),
              ('PGV', floors, 'PGV (relative) [m/s]', 'Floor PGV'),
              ('PGD', floors, 'PGD (relative) [m]', 'Floor PGD'),
              ('REA', stories, 'Story shear [N]', 'Story reaction (story 1 = base reaction)'),
              ('DRIFT', stories, 'Peak story drift [m]', 'Peak inter-story drift')]
    fig, ax = plt.subplots(2, 3, figsize=(18, 10))
    for a_, (key, lev, xl, ttl) in zip(ax.ravel(), panels):
        for c, col, ls, lw, lab in sty:
            a_.plot(PK[c][key], lev, color=col, ls=ls, lw=lw, marker='o', ms=5, label=lab)
        a_.set_xlabel(xl); a_.set_ylabel('Floor level' if key in ('PGA', 'PGV', 'PGD') else 'Story'); a_.set_title(ttl)
        a_.set_yticks(lev); a_.grid(True, alpha=0.4); a_.legend(fontsize=8)
    a_ = ax.ravel()[5]
    w_ = 0.38
    a_.barh(stories - w_ / 2, PK['NUM_INEL']['DRIFT'] / B['DY'], height=w_, color='b', label='Numerical - Inelastic')
    a_.barh(stories + w_ / 2, PK['OS_INEL']['DRIFT'] / B['DY'], height=w_, color='c', label='OpenSeesPy - Inelastic')
    a_.axvline(1, color='gray', ls=':'); a_.set_yticks(stories)
    a_.set_xlabel('Drift ductility demand  max|drift| / DY')
    a_.set_ylabel('Story')
    a_.set_title('Story ductility demand')
    a_.grid(True, alpha=0.4); a_.legend(fontsize=8)
    plt.suptitle(f'MDOF response: N = {N} stories, T1 = {T_modes[0]:.2f} s, xi = {XI*100:.0f} %, Cy = {CY} g', fontsize=14)
    plt.tight_layout()
    plt.savefig('MDOF_STORY_PROFILES.png', dpi=150)
    plt.show()
    
    #%% Compare the Spectrums
    re_el = PK['OS_EL']['REA']
    re_inel = PK['OS_INEL']['REA']
    
    disp_el = PK['OS_EL']['PGD'][1:]
    disp_inel = PK['OS_INEL']['PGD'][1:]
    
    velo_el = PK['OS_EL']['PGV'][1:]
    velo_inel = PK['OS_INEL']['PGV'][1:]
    
    acce_el = PK['OS_EL']['PGA'][1:]
    acce_inel = PK['OS_INEL']['PGA'][1:]
    
    plt.figure(1, figsize=(12, 8))
    plt.plot(disp_el, velo_el, color='black')
    plt.plot(disp_inel, velo_inel, color='purple')
    plt.xlabel('Displacement spectrum [m]')
    plt.ylabel('Velocity spectrum [m/s]')
    plt.title('Displacement & Velocity Spectrum During the Analysis')
    plt.legend(['ELASTIC', 'INELASTIC'])
    plt.grid(True, alpha=0.4)
    plt.show()
    
    plt.figure(2, figsize=(12, 8))
    plt.plot(disp_el, acce_el, color='black')
    plt.plot(disp_inel, acce_inel, color='purple')
    plt.xlabel('Displacement spectrum [m]')
    plt.ylabel('Acceleration spectrum [m/s^2]')
    plt.title('Displacement & Acceleration Spectrum During the Analysis')
    plt.legend(['ELASTIC', 'INELASTIC'])
    plt.grid(True, alpha=0.4)
    plt.show()
    
    plt.figure(3, figsize=(12, 8))
    plt.plot(disp_el, re_el, color='black')
    plt.plot(disp_inel, re_inel, color='purple')
    plt.ylabel('Base Reaction spectrum [N]')
    plt.xlabel('Velocity spectrum [m/s]')
    plt.title('Base Reaction & Acceleration Spectrum During the Analysis')
    plt.legend(['ELASTIC', 'INELASTIC'])
    plt.grid(True, alpha=0.4)
    plt.show()
    
    plt.figure(4, figsize=(12, 8))
    plt.plot(acce_el, re_el, color='black')
    plt.plot(acce_inel, re_inel, color='purple')
    plt.ylabel('Base Reaction spectrum [N]')
    plt.xlabel('Acceleration spectrum [m/s^2]')
    plt.title('Base Reaction & Acceleration Spectrum During the Analysis')
    plt.legend(['ELASTIC', 'INELASTIC'])
    plt.grid(True, alpha=0.4)
    plt.show()

    #%% PLOT 2: time histories of ALL floors (inelastic: numerical solid, OpenSees dashed) + base reaction
    cols = plt.cm.viridis(np.linspace(0, 0.9, N))
    NI, OI = out['NUM_INEL'], out['OS_INEL']
    fig, ax = plt.subplots(2, 3, figsize=(19, 9))
    keys = [('u', 'Displacement [m]', ax[0, 0]), ('v', 'Velocity [m/s]', ax[0, 1]),
            ('a_abs', 'Abs. acceleration [m/s$^2$]', ax[0, 2]), ('shear', 'Story shear (reaction) [N]', ax[1, 0])]
    for k_, lab, a_ in keys:
        for s in range(N):
            a_.plot(NI['t'], NI[k_][:, s], color=cols[s], lw=2.2, label=f'Floor/Story {s+1}')
            a_.plot(OI['t'], OI[k_][:, s], color='k', lw=0.8, ls='--', label='OpenSeesPy' if s == 0 else None)
        a_.set_title(lab + ' - Inelastic')
        a_.set_xlabel('Time [s]')
        a_.legend(fontsize=7, ncol=2)
    ax[1, 1].plot(NI['t'], NI['reaction'], 'b', lw=3, label='Numerical - Inelastic')
    ax[1, 1].plot(OI['t'], OI['reaction'], 'c--', lw=1.5, label='OpenSeesPy - Inelastic')
    ax[1, 1].plot(out['NUM_EL']['t'], out['NUM_EL']['reaction'], 'k', lw=1, alpha=0.6, label='Numerical - Elastic')
    ax[1, 1].set_title('Base reaction time history')
    ax[1, 1].set_xlabel('Time [s]')
    ax[1, 1].legend(fontsize=8)
    ax[1, 2].plot(np.arange(len(ag)) * DT, ag, 'g')
    ax[1, 2].set_title('Ground acceleration [m/s$^2$]')
    ax[1, 2].set_xlabel('Time [s]')
    for a_ in ax.ravel(): a_.grid(True, alpha=0.4)
    plt.tight_layout()
    plt.savefig('MDOF_TIME_HISTORIES.png', dpi=150)
    plt.show()

    #%% PLOT 3: hysteresis (story shear vs story drift) for every story
    ncol = min(N, 5); nrow = int(np.ceil(N / ncol))
    fig, ax = plt.subplots(nrow, ncol, figsize=(4.6 * ncol, 4.2 * nrow), squeeze=False)
    for s in range(N):
        a_ = ax.ravel()[s]
        a_.plot(out['NUM_EL']['drift'][:, s], out['NUM_EL']['shear'][:, s], 'k', lw=2.5, label='Numerical - Elastic')
        a_.plot(NI['drift'][:, s], NI['shear'][:, s], 'b', lw=2.5, label='Numerical - Inelastic')
        a_.plot(OI['drift'][:, s], OI['shear'][:, s], 'c--', lw=1.3, label='OpenSeesPy - Inelastic')
        a_.set_title(f'Story {s+1}')
        a_.set_xlabel('Story drift [m]')
        a_.set_ylabel('Story shear [N]')
        a_.grid(True, alpha=0.4)
        if s == 0: a_.legend(fontsize=7)
    for a_ in ax.ravel()[N:]: a_.axis('off')
    plt.tight_layout()
    plt.savefig('MDOF_HYSTERESIS.png', dpi=150)
    plt.show()

    #%% PLOT 4: GROUND-MOTION response spectra (elastic vs inelastic SDOF), building periods marked
    GS = GROUND_SPECTRA(PERIODS, SDOF_MASS, CY, G, D_MULT, F_MULT, ag, DT, XI, MAX_ITERATIONS, MAX_TOLERANCE)
    labs = ['Base-shear coefficient  Fs / (m g)', 'Sd  [m]', 'Sv  [m/s]', 'Sa  [m/s$^2$]']
    ttls = ['Reaction spectrum', 'Displacement spectrum', 'Velocity spectrum', 'Acceleration spectrum']
    fig, ax = plt.subplots(2, 2, figsize=(15, 10))
    for q, a_ in enumerate(ax.ravel()):
        a_.plot(PERIODS, GS['EL'][:, q], 'k', lw=3, label='Elastic')
        a_.plot(PERIODS, GS['INEL'][:, q], 'b', lw=3, label=f'Inelastic (Cy = {CY} g)')
        for mode in range(min(3, N)):
            a_.axvline(T_modes[mode], color='r', ls=':', lw=1.5, label='Building periods T1, T2, T3' if mode == 0 else None)
        a_.set_title(ttls[q])
        a_.set_xlabel('Period T [s]')
        a_.set_ylabel(labs[q])
        a_.grid(True, alpha=0.4); a_.legend(fontsize=8)
    plt.suptitle(f'Ground-motion response spectra, xi = {XI*100:.0f} %, Cy = {CY} g', fontsize=14)
    plt.tight_layout(); plt.savefig('MDOF_GROUND_SPECTRA.png', dpi=150)
    plt.show()

    #%% PLOT 5: FLOOR response spectra (elastic SDOF on every floor, inelastic building, absolute acceleration input)
    FS = {'Ground': FLOOR_SPECTRUM(ag, DT, PERIODS, XI)}
    for fl in range(N):
        FS[f'Floor {fl+1}'] = FLOOR_SPECTRUM(NI['a_abs'][:, fl], DT, PERIODS, XI)
    fcols = plt.cm.viridis(np.linspace(0, 0.9, N))
    fig, ax = plt.subplots(1, 3, figsize=(19, 6))
    for q, (lab, ttl) in enumerate([('Sd  [m]', 'Floor displacement spectrum'), ('Sv  [m/s]', 'Floor velocity spectrum'),
                                    ('Sa  [m/s$^2$]', 'Floor acceleration spectrum')]):
        ax[q].plot(PERIODS, FS['Ground'][:, q], 'k', lw=3, label='Ground')
        for fl in range(N):
            ax[q].plot(PERIODS, FS[f'Floor {fl+1}'][:, q], color=fcols[fl], lw=1.8, label=f'Floor {fl+1}')
        for mode in range(min(3, N)):
            ax[q].axvline(T_modes[mode], color='r', ls=':', lw=1.2)
        ax[q].set_title(ttl)
        ax[q].set_xlabel('Period T [s]')
        ax[q].set_ylabel(lab)
        ax[q].grid(True, alpha=0.4); ax[q].legend(fontsize=7, ncol=2)
    plt.suptitle(f'Floor response spectra of the inelastic building (xi = {XI*100:.0f} %, dotted red = building periods)', fontsize=14)
    plt.tight_layout(); plt.savefig('MDOF_FLOOR_SPECTRA.png', dpi=150)
    plt.show()

###################################################################################################
#                >> IN THE NAME OF ALLAH, THE MOST GRACIOUS, THE MOST MERCIFUL <<                 #
#   ELASTIC vs. INELASTIC RESPONSE SPECTRA (BASE REACTION, DISPLACEMENT, VELOCITY, ACCELERATION)  #
#                   OF A NONLINEAR HYSTERETIC SDOF SYSTEM UNDER GROUND MOTION                     #
#-------------------------------------------------------------------------------------------------#
#                  FINITE ELEMENT METHOD IN PYTHON AND OPENSEESPY VERIFICATIONS                   #
#   NEWMARK-BETA + NEWTON-RAPHSON  vs.  OPENSEESPY (HystereticSM, Transient analysis)             #
#-------------------------------------------------------------------------------------------------#
#             THIS PYTHON SCRIPT IS WRITTEN BY SALAR DELAVAR GHASHGHAEI (QASHQAI)                 #
#                               E-mail:salar.d.ghashghaei@gmail.com                               #
###################################################################################################
"""
This script builds a response spectrum for a nonlinear single-degree-of-freedom oscillator
 and checks your own solver against OpenSeesPy. For each period from 0.1 to 3.0 s,
 `BUILD_BACKBONE` sets the initial stiffness k0 = m(2π/T)² and the yield force Fy = CY·m·g,
 so every oscillator has the same yield acceleration. It then scales a multilinear backbone
 (yield, peak, two post-peak residual points) from Fy and the yield displacement.
 The record is scaled by `GM_SCALE` (now 30, roughly 1 g peak, so the oscillators are driven deep
 into the inelastic range) and applied to four versions of the oscillator: elastic and inelastic,
 each solved numerically and in OpenSees. The numerical solver (`SDOF_NUMERICAL`) uses Newmark
 average acceleration with a Newton-Raphson loop on the dynamic residual R = m·a + c·v + f − p,
 with mass-proportional damping c = 2ξωm. The inelastic spring is your peak-oriented hysteresis rule,
 written as a pure function of the committed state and the trial displacement, so it can be re-evaluated
 during iterations without corrupting the history. The elastic spring is just k0·u.
 The OpenSees model (`SDOF_OPENSEES`) uses a fixed node, a mass node, a zeroLength element with
 `Elastic` or `HystereticSM`, the same Rayleigh damping, a `UniformExcitation` with a Path time series,
 a Newmark integrator and Transient analysis. It falls back to other tests and algorithms if a step fails.
 From each time history, `PEAKS` extracts the maximum base reaction, relative displacement (Sd),
 relative velocity (Sv) and absolute acceleration (Sa, taken as relative acceleration plus ground acceleration),
 and the loop over periods turns these into spectra. The script then prints the maximum relative
 difference between OpenSees and the numerical solver and draws three figures: the four spectra overlaid for all
 four cases, the solver difference with the inelastic/elastic ratio and ductility demand, and a time-history
 and hysteresis comparison at T = 1 s. One thing to note in your edit: you changed `FS[i] = -f`, which together
 with `reaction=-FS` makes the numerical reaction +f. The OpenSees reaction is still −(element force), so the two
 now have opposite signs in the hysteresis and reaction time-history plots, although the spectra are unaffected
 because they use absolute peaks.

For every period T in a range, one SDOF oscillator is built (mass m, initial stiffness k0 = m*(2*pi/T)^2,
Rayleigh/mass-proportional damping xi) and subjected to the ground motion. The peak responses give:

    Reaction spectrum     : max |base reaction (spring restoring force)|        [N]
    Displacement spectrum : Sd = max |u|            (relative displacement)    [m]
    Velocity spectrum     : Sv = max |u'|           (relative velocity)        [m/s]
    Acceleration spectrum : Sa = max |u'' + ag|     (absolute acceleration)    [m/s^2]

Four cases are computed for each T:  NUMERICAL / OPENSEES  x  ELASTIC / INELASTIC.

STRENGTH RULE: the yield force is Fy = CY*m*g, so every oscillator has the SAME yield acceleration
(constant strength ratio). The backbone keeps the shape of your original one in ductility terms:
    D = DY*[1, 10, 12, 15],   F = Fy*[1, 1.2, 0.25, 0.1]
The ELASTIC case is the same oscillator with the initial stiffness k0 and no yielding.
"""
# WIKIPEDIA: Response spectrum
'https://en.wikipedia.org/wiki/Response_spectrum'    
# BOOK: Dynamics of Structures in SI Units -  Anil Kumar Chopra
'https://share.google/TDN5O4eWmw5pH8zUH'

import numpy as np
import matplotlib.pyplot as plt
import PLOT_FORCE_DISP_FUN as S01          # backbone plot (your function)

# Units: N, m, kg, s.
#%% ---------------------------------------------------------------
# BACKBONE FOR ONE OSCILLATOR
def BUILD_BACKBONE(m, T, CY, g, D_MULT, F_MULT):
    # Returns Displacement, Force arrays of the backbone and the initial stiffness k0 for period T.
    """
    BUILD_BACKBONE() : Builds the multilinear force–displacement backbone and initial stiffness k_0 for
    a given period so that every oscillator has the same yield acceleration C_Y g.
    """
    w = 2 * np.pi / T
    k0 = m * w**2
    FY = CY * m * g
    DY = FY / k0
    return DY * np.asarray(D_MULT, float), FY * np.asarray(F_MULT, float), k0, w

#%% ---------------------------------------------------------------
# SPRINGS (pure functions of committed state + trial displacement)
def MAKE_HYSTERESIS(Displacement, Force):
    # Peak-oriented hysteretic spring (same rule as the MDOF script). Returns SPRING, INITIAL_STATE, k0.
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
        
        DATA = np.interp(x, D, F), slopes[seg]
        
        return DATA

    def INITIAL_STATE():
        
        DATA = dict(u=0.0, f=0.0, d=1, u_rev=0.0, f_rev=0.0, u_a=0.0, f_a=0.0,
                    umax=D[1], fmax=F[1], umin=-D[1], fmin=-F[1])
        
        return DATA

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

    return SPRING, INITIAL_STATE, k0

def MAKE_ELASTIC(k0):
    # Linear spring with the same call signature as the hysteretic one.
    """
    MAKE_ELASTIC() : Creates a pure linear-elastic spring function that has the same call signature
    as the hysteretic spring.
    """
    def SPRING(u, st):
        return k0 * u, k0, st
    
    DATA = SPRING, (lambda: dict()), k0
    return DATA

#%% ---------------------------------------------------------------
# NUMERICAL: Newmark-beta + Newton-Raphson for ONE SDOF
def SDOF_NUMERICAL(MAT_TYPE, Displacement, Force, m, w, ag, dt, xi, MAX_ITERATIONS, MAX_TOLERANCE):
    """
    SDOF_NUMERICAL() : Integrates one SDOF oscillator with Newmark average-acceleration + Newton–Raphson on
    the residual R = m a + c v + f - p.
    """
    # Newmark-beta method parameters
    gamma, beta= 0.5, 0.25

    if MAT_TYPE == 'INELASTIC':
        SPRING, INITIAL_STATE, k0 = MAKE_HYSTERESIS(Displacement, Force)
    else:
        SPRING, INITIAL_STATE, k0 = MAKE_ELASTIC(Force[0] / Displacement[0])
    c = 2.0 * xi * w * m                                # constant damping coefficient
    F_ref = np.max(Force)
    k_floor = 1.0e-8 * k0

    st = INITIAL_STATE()
    u = v = a = 0.0
    n = len(ag)
    U, V, A, FS = np.zeros(n), np.zeros(n), np.zeros(n), np.zeros(n)
    for i in range(1, n):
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
            print(f'   (-) numerical step {i} NOT converged ({MAT_TYPE}), |R|/Fref = {abs(R)/F_ref:.2e}')
            n = i
            break
        st, u, v, a = trial, u_new, v_new, a_new
        U[i], V[i], A[i], FS[i] = u, v, a, -f
    
    DATA = dict(t=np.arange(n) * dt, u=U[:n], v=V[:n], a_abs=A[:n] + ag[:n], reaction=-FS[:n])    
    return DATA

#%% ---------------------------------------------------------------
# OPENSEES: ONE SDOF
def SDOF_OPENSEES(MAT_TYPE, Displacement, Force, m, w, ag_raw, dt, xi, GM_FACTOR, MAX_ITERATIONS, MAX_TOLERANCE):
    """
    SDOF_OPENSEES() : Builds and analyzes the identical SDOF in OpenSeesPy
    (zeroLength + Elastic or HystereticSM + UniformExcitation + Newmark).
    """
    import openseespy.opensees as ops
    import ANALYSIS_FUNCTION as S02
    
    # Newmark-beta method parameters
    gamma, beta= 0.5, 0.25
    
    # Reset model
    ops.wipe()
    ops.model('basic', '-ndm', 1, '-ndf', 1)
    
    # Nodes
    ops.node(0, 0.0)
    ops.node(1, 0.0)
    
    # Constrains
    ops.fix(0, 1)
    
    # Mass
    ops.mass(1, float(m))
    
    if MAT_TYPE == 'ELASTIC':
        ops.uniaxialMaterial('Elastic', 1, Force[0] / Displacement[0])
    else:
        pos, neg = [], []
        for f, d in zip(Force, Displacement):
            pos.extend([f, d]); neg.extend([-f, -d])
        ops.uniaxialMaterial('HystereticSM', 1, *pos, *neg, 1.0, 1.0, 0.0, 0.0, 0.0)
        # INFO LINK: https://opensees.github.io/OpenSeesDocumentation/user/manual/material/uniaxialMaterials/HystereticSM.html
    ops.element('zeroLength', 1, 0, 1, '-mat', 1, '-dir', 1)
    # INFO LINK: https://openseespydoc.readthedocs.io/en/latest/src/ZeroLength.html

    ops.rayleigh(2.0 * xi * w, 0.0, 0.0, 0.0)           # C = a0*M = 2*xi*w*m  (same as numerical)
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
    U, V, A, R = np.zeros(n), np.zeros(n), np.zeros(n), np.zeros(n)
    A[0] = ag[0]                                         # at rest: relative acc. = 0 -> absolute = ag(0)
    for i in range(1, n):
        OK = ops.analyze(1, dt)
        if OK != 0:
            S02.ANALYSIS(OK, 1, MAX_TOLERANCE, MAX_ITERATIONS)
            print(f'   (-) OpenSees step {i} NOT converged ({MAT_TYPE})')
            n = i
            break
        U[i] = ops.nodeDisp(1, 1)                        # Displacement
        V[i] = ops.nodeVel(1, 1)                         # Velocity
        A[i] = ops.nodeAccel(1, 1) + ag[i]               # nodeAccel is RELATIVE -> add ground acc.
        R[i] = -ops.eleResponse(1, 'force')[0]           # spring restoring force (base reaction)
    
    DATA = dict(t=np.arange(n) * dt, u=U[:n], v=V[:n], a_abs=A[:n], reaction=R[:n])
    return DATA

#%% ---------------------------------------------------------------
# PEAKS
def PEAKS(R):
    """
    PEAKS() : Extracts the four spectral ordinates (max |reaction|, |Sd|, |Sv|, |Sa|) from
    a completed time-history dictionary.
    """
    DATA = np.array([np.abs(R['reaction']).max(), np.abs(R['u']).max(),
                     np.abs(R['v']).max(), np.abs(R['a_abs'][1:]).max()])   # t=0 sample (= ag(0), system at rest) excluded
    return DATA 

#%% ---------------------------------------------------------------
# MAIN
if __name__ == '__main__':
    # ---- MODEL ----
    MASS = 5000.0                          # [kg] (the spectrum in N scales with it)
    CY = 0.20                              # Yield coefficient: Fy = CY * m * g
    G = 9.81
    D_MULT = [1, 10, 12, 15]               # Backbone displacement points / DY
    F_MULT = [1, 1.2, 0.25, 0.1]           # Backbone force points / FY
    XI = 0.05
    PERIODS = np.linspace(0.1, 3.0, 60)    # [s] Spectrum periods 
    T_CHECK = 1.0                          # [s] Period used for the detailed time-history comparison

    # ---- GROUND MOTION ----
    GM_FILE = 'Ground_Acceleration_X.txt'
    DT = 0.01
    GM_UNIT_G = 9.81
    GM_SCALE = 30.0
    ag_raw = np.loadtxt(GM_FILE)
    GM_FACTOR = GM_UNIT_G * GM_SCALE
    ag = ag_raw * GM_FACTOR

    #%% DEFINE ANALYSIS PROPERTIES
    MAX_ITERATIONS = 50    # Convergence iteration for test
    MAX_TOLERANCE = 1.0e-6   # Convergence tolerance for test

    #%% Backbone plot (period T_CHECK)
    D_chk, F_chk, _, _ = BUILD_BACKBONE(MASS, T_CHECK, CY, G, D_MULT, F_MULT)
    
    #%% Plot the Force-Displacemnt for Spring
    S01.PLOT_FORCE_DISP_FUN(D_chk, F_chk)

    #%% SPECTRA LOOP
    CASES = ['NUM_EL', 'OS_EL', 'NUM_INEL', 'OS_INEL']
    SP = {c: np.zeros((len(PERIODS), 4)) for c in CASES}     # columns: reaction, Sd, Sv, Sa
    TH = {}
    for j, T in enumerate(PERIODS):
        D, F, k0, w = BUILD_BACKBONE(MASS, T, CY, G, D_MULT, F_MULT)
        out = {
            'NUM_EL':   SDOF_NUMERICAL('ELASTIC',   D, F, MASS, w, ag, DT, XI, MAX_ITERATIONS, MAX_TOLERANCE),
            'OS_EL':    SDOF_OPENSEES ('ELASTIC',   D, F, MASS, w, ag_raw, DT, XI, GM_FACTOR, MAX_ITERATIONS, MAX_TOLERANCE),
            'NUM_INEL': SDOF_NUMERICAL('INELASTIC', D, F, MASS, w, ag, DT, XI, MAX_ITERATIONS, MAX_TOLERANCE),
            'OS_INEL':  SDOF_OPENSEES ('INELASTIC', D, F, MASS, w, ag_raw, DT, XI, GM_FACTOR, MAX_ITERATIONS, MAX_TOLERANCE),
        }
        for c in CASES:
            SP[c][j] = PEAKS(out[c])
        if abs(T - T_CHECK) == np.min(np.abs(PERIODS - T_CHECK)):
            TH = out; T_used = T; DY_used = D[0]
        print(f'T = {T:5.3f} s   Sd_el = {SP["NUM_EL"][j,1]:.4e}   Sd_inel = {SP["NUM_INEL"][j,1]:.4e}  '
              f'(OpenSees: {SP["OS_INEL"][j,1]:.4e})')

    #%% ERROR REPORT (OpenSees vs numerical)
    names = ['Reaction', 'Displacement', 'Velocity', 'Acceleration']
    for tag in ['EL', 'INEL']:
        for q, nme in enumerate(names):
            err = np.abs(SP['OS_' + tag][:, q] - SP['NUM_' + tag][:, q]) / np.maximum(SP['NUM_' + tag][:, q], 1e-12)
            print(f'{tag:5s} {nme:13s}: max rel. diff (OpenSees vs numerical) = {100 * err.max():.4f} %')

    #%% PLOT 1: the four spectra, four curves each
    labels = ['Base Reaction [N]', 'Sd  [m]', 'Sv  [m/s]', 'Sa  [m/s$^2$]']
    titles = ['Reaction spectrum', 'Displacement spectrum', 'Velocity spectrum', 'Acceleration spectrum']
    fig, ax = plt.subplots(2, 2, figsize=(15, 10))
    for q, a_ in enumerate(ax.ravel()):
        a_.plot(PERIODS, SP['NUM_EL'][:, q],   'k',  lw=3,   label='Numerical - Elastic')
        a_.plot(PERIODS, SP['OS_EL'][:, q],    'r--', lw=1.8, label='OpenSeesPy - Elastic')
        a_.plot(PERIODS, SP['NUM_INEL'][:, q], 'b',  lw=3,   label='Numerical - Inelastic')
        a_.plot(PERIODS, SP['OS_INEL'][:, q],  'c--', lw=1.8, label='OpenSeesPy - Inelastic')
        a_.set_title(titles[q])
        a_.set_xlabel('Period T [s]')
        a_.set_ylabel(labels[q])
        a_.grid(True, alpha=0.4)
        a_.legend(fontsize=8)
    plt.suptitle(f'Response spectra, xi = {XI*100:.0f} %, Cy = {CY} g', fontsize=14)
    plt.tight_layout()
    plt.savefig('SDOF_00_RESPONSE_SPECTRUM.png', dpi=150)
    plt.show()
    
    #%% Compare the Spectrums
    re_el = SP['OS_EL'][:, 0]
    re_inel = SP['OS_INEL'][:, 0]
    
    disp_el = SP['OS_EL'][:, 1]
    disp_inel = SP['OS_INEL'][:, 1]
    
    velo_el = SP['OS_EL'][:, 2]
    velo_inel = SP['OS_INEL'][:, 2]
    
    acce_el = SP['OS_EL'][:, 3]
    acce_inel = SP['OS_INEL'][:, 3]
    
    plt.figure(1, figsize=(12, 8))
    plt.plot(disp_el, velo_el, color='black')
    plt.plot(disp_inel, velo_inel, color='purple')
    plt.xlabel('Displacement spectrum [m]')
    plt.ylabel('Velocity spectrum [m/s]')
    plt.title('Displacement & Velocity Spectrum During the Analysis')
    plt.legend(['ELASTIC', 'INELASTIC'])
    plt.grid(True, alpha=0.4)
    plt.savefig('SDOF_01_RESPONSE_SPECTRUM.png', dpi=150)
    plt.show()
    
    plt.figure(2, figsize=(12, 8))
    plt.plot(disp_el, acce_el, color='black')
    plt.plot(disp_inel, acce_inel, color='purple')
    plt.xlabel('Displacement spectrum [m]')
    plt.ylabel('Acceleration spectrum [m/s^2]')
    plt.title('Displacement & Acceleration Spectrum During the Analysis')
    plt.legend(['ELASTIC', 'INELASTIC'])
    plt.grid(True, alpha=0.4)
    plt.savefig('SDOF_02_RESPONSE_SPECTRUM.png', dpi=150)
    plt.show()
    
    plt.figure(3, figsize=(12, 8))
    plt.plot(disp_el, re_el, color='black')
    plt.plot(disp_inel, re_inel, color='purple')
    plt.ylabel('Base Reaction spectrum [N]')
    plt.xlabel('Velocity spectrum [m/s]')
    plt.title('Base Reaction & Acceleration Spectrum During the Analysis')
    plt.legend(['ELASTIC', 'INELASTIC'])
    plt.grid(True, alpha=0.4)
    plt.savefig('SDOF_03_RESPONSE_SPECTRUM.png', dpi=150)
    plt.show()
    
    plt.figure(4, figsize=(12, 8))
    plt.plot(acce_el, re_el, color='black')
    plt.plot(acce_inel, re_inel, color='purple')
    plt.ylabel('Base Reaction spectrum [N]')
    plt.xlabel('Acceleration spectrum [m/s^2]')
    plt.title('Base Reaction & Acceleration Spectrum During the Analysis')
    plt.legend(['ELASTIC', 'INELASTIC'])
    plt.grid(True, alpha=0.4)
    plt.savefig('SDOF_04_RESPONSE_SPECTRUM.png', dpi=150)
    plt.show()

    #%% PLOT 2: numerical vs OpenSees difference, inelastic / elastic ratio
    fig, ax = plt.subplots(1, 3, figsize=(19, 5.5))
    for q, nme in enumerate(names):
        for tag, col in [('EL', 'k'), ('INEL', 'b')]:
            err = 100 * np.abs(SP['OS_' + tag][:, q] - SP['NUM_' + tag][:, q]) / np.maximum(SP['NUM_' + tag][:, q], 1e-12)
            ax[0].semilogy(PERIODS, np.maximum(err, 1e-10), color=col, ls='-' if tag == 'EL' else '--',
                           label=f'{nme} - {tag}', alpha=0.4 + 0.2 * q)
    ax[0].set_title('OpenSeesPy vs numerical: relative difference of peaks')
    ax[0].set_xlabel('Period T [s]')
    ax[0].set_ylabel('[%]')
    ax[0].legend(fontsize=7, ncol=2)
    for q, nme in enumerate(names):
        ax[1].plot(PERIODS, SP['NUM_INEL'][:, q] / SP['NUM_EL'][:, q], lw=2, label=nme)
    ax[1].axhline(1, color='gray', ls=':')
    ax[1].set_title('Inelastic / Elastic spectral ratio (numerical)')
    ax[1].set_xlabel('Period T [s]')
    ax[1].set_ylabel('ratio')
    ax[1].legend()
    DYs = np.array([BUILD_BACKBONE(MASS, T, CY, G, D_MULT, F_MULT)[0][0] for T in PERIODS])
    ax[2].plot(PERIODS, SP['NUM_INEL'][:, 1] / DYs, 'b', lw=3, label='Numerical')
    ax[2].plot(PERIODS, SP['OS_INEL'][:, 1] / DYs, 'c--', lw=2, label='OpenSeesPy')
    ax[2].plot(PERIODS, SP['NUM_EL'][:, 1] / DYs, 'k', lw=1.5, label='Elastic demand / DY')
    ax[2].axhline(1, color='gray', ls=':')
    ax[2].set_title('Displacement ductility demand  Sd / DY')
    ax[2].set_xlabel('Period T [s]')
    ax[2].set_ylabel('mu')
    ax[2].legend()
    for a_ in ax: a_.grid(True, alpha=0.4)
    plt.tight_layout()
    plt.savefig('SDOF_05_RESPONSE_SPECTRUM.png', dpi=150)
    plt.show()

    #%% PLOT 3: detailed time history at T_CHECK
    fig, ax = plt.subplots(2, 3, figsize=(19, 9))
    keys = [('u', 'Displacement [m]'), ('v', 'Velocity [m/s]'), ('a_abs', 'Abs. acceleration [m/s$^2$]')]
    for c_, (k_, lab) in enumerate(keys):
        for case, col, ls, lw in [('NUM_EL', 'k', '-', 3), ('OS_EL', 'r', '--', 1.5),
                                  ('NUM_INEL', 'b', '-', 3), ('OS_INEL', 'c', '--', 1.5)]:
            ax[0, c_].plot(TH[case]['t'], TH[case][k_], color=col, ls=ls, lw=lw, label=case)
        ax[0, c_].set_title(f'{lab}  (T = {T_used:.2f} s)'); ax[0, c_].set_xlabel('Time [s]'); ax[0, c_].legend(fontsize=8)
    ax[1, 0].plot(TH['NUM_EL']['u'], TH['NUM_EL']['reaction'], 'k', lw=3, label='Numerical - Elastic')
    ax[1, 0].plot(TH['OS_EL']['u'], TH['OS_EL']['reaction'], 'r--', lw=1.5, label='OpenSeesPy - Elastic')
    ax[1, 0].plot(TH['NUM_INEL']['u'], TH['NUM_INEL']['reaction'], 'b', lw=3, label='Numerical - Inelastic')
    ax[1, 0].plot(TH['OS_INEL']['u'], TH['OS_INEL']['reaction'], 'c--', lw=1.5, label='OpenSeesPy - Inelastic')
    ax[1, 0].set_title('Hysteresis: reaction vs displacement'); ax[1, 0].set_xlabel('u [m]'); ax[1, 0].set_ylabel('Reaction [N]'); ax[1, 0].legend(fontsize=8)
    ax[1, 1].plot(TH['NUM_INEL']['t'], TH['NUM_INEL']['reaction'], 'b', lw=3, label='Numerical - Inelastic')
    ax[1, 1].plot(TH['OS_INEL']['t'], TH['OS_INEL']['reaction'], 'c--', lw=1.5, label='OpenSeesPy - Inelastic')
    ax[1, 1].plot(TH['NUM_EL']['t'], TH['NUM_EL']['reaction'], 'k', lw=1, alpha=0.6, label='Numerical - Elastic')
    ax[1, 1].set_title('Base reaction time history')
    ax[1, 1].set_xlabel('Time [s]')
    ax[1, 1].legend(fontsize=8)
    ax[1, 2].plot(np.arange(len(ag)) * DT, ag, 'g')
    ax[1, 2].set_title('Ground acceleration [m/s$^2$]'); ax[1, 2].set_xlabel('Time [s]')
    for a_ in ax.ravel(): a_.grid(True, alpha=0.4)
    plt.tight_layout() 
    plt.savefig('SDOF_06_RESPONSE_SPECTRUM.png', dpi=150)
    plt.show()

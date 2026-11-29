###########################################################################################################
#                    >> IN THE NAME OF ALLAH, THE MOST GRACIOUS, THE MOST MERCIFUL <<                     #
#   INCREMENTAL DYNAMIC ANALYSIS (IDA) OF A 2-DOF (X & Y SPRINGS) SYSTEM UNDER 20 GROUND MOTIONS          #
#                  (EACH SCALED AND APPLIED IN X AND Y) WITH CONSTANT DUCTILITY CAPACITY                  #
#---------------------------------------------------------------------------------------------------------#
#                EQUIVALENT VISCOUS DAMPING RATIO: xi_eq = 100 * E_d / (4 * pi * E_s)                     #
#---------------------------------------------------------------------------------------------------------#
#          ENERGY DISSIPATION CAPACITY INDEX = 100 * E_d(earthquake) / E_d(cyclic displacement)           #
#---------------------------------------------------------------------------------------------------------#
#               THIS PYTHON SCRIPT IS WRITTEN BY SALAR DELAVAR GHASHGHAEI (QASHQAI)                       #
#                                   EMAIL: salar.d.ghashghaei@gmail.com                                   #
###########################################################################################################
"""
 This script runs an Incremental Dynamic Analysis on a 2-DOF OpenSeesPy structure
 (`-ndm 2 -ndf 2`): a fixed base node and a mass node (200 t) joined by one `zeroLength`
 element holding an independent hysteretic spring and viscous damper in X and in Y.
 The springs differ (X: FY = 6.5 MN, Ke = 350 MN/m; Y: FY = 8.5 MN, Ke = 450 MN/m), so
 the elastic periods are about 0.150 s in X and 0.132 s in Y. The ductility is constant
 at 10, so each spring's ultimate displacement is `DSU = DUCT * DY` (about 0.186 m in X
 and 0.189 m in Y), and the damping ratio is fixed at 3%. It first runs a cyclic
 displacement protocol (amplitude DSU) on each spring, once, to get the baseline dissipated
 energy. It then loops over 20 ground-motion pairs (record g in X and record g + 1, wrapping
 around, in Y). Each pair is scaled in 20 equal steps of intensity IM, the geometric-mean
 PGA of the pair, from 0.05 g to 2 g. At each level both components are applied together
 in a nonlinear Newmark time-history analysis. For each direction it stores the peak
 displacement, velocity, acceleration and base reaction, the damage index, the stiffness,
 the damping ratio from logarithmic decrement, the Energy Dissipation Capacity Index (EDCI)
 and the equivalent viscous damping ratio (EVDR). A pair counts as collapsed when the peak
 displacement reaches DSU in X or Y, or when the analysis fails to converge, and it is then
 not scaled further, so its remaining levels are NaN. The results are saved to Excel and 
 plotted as IDA curves, one color per record, with a mean ± std band and median and 16/84%
 fractile curves. Collapse points are marked on the curves. Collapse and damage-state
 fragility curves come from lognormal fits of the IM at which each record reaches collapse
 or a damage-index threshold of 20, 40, 60 and 100%. The script then pools all valid points 
 for histograms, scatter and cluster plots, random forest, a correlation heatmap and regression,
 and ends with hysteresis loops, time histories and an X-Y orbit for the last run.
 One small thing: the comment above `PLOT_IDA` still says "EDP on the horizontal axis",
 but the function now puts IM on the horizontal axis.

MODEL (OpenSeesPy):
    ops.model('basic', '-ndm', 2, '-ndf', 2)
    Node 1 : fixed base (both DOFs fixed)
    Node 2 : mass node  (DOF 1 = X, DOF 2 = Y)
    One zeroLength element carrying
        - X spring (Hysteretic or Elastic)   + X viscous damper  -> direction 1
        - Y spring (Hysteretic or Elastic)   + Y viscous damper  -> direction 2
    The X and Y springs are independent (uncoupled) and can have different FY, Ke and OSF (see SPRING).
    DSU = DUCT * DY (DY = FY / Ke) with ONE constant DUCT; the damping ratio is also constant.

INCREMENTAL DYNAMIC ANALYSIS (IDA):
    Records Ground_Acceleration_1.txt ... _NUM_GM.txt (values in g). Pair g = record g in X and record
    (g + GM_SHIFT) mod NUM_GM in Y, applied together (two UniformExcitation patterns).
    Intensity measure  IM = geometric-mean PGA [g] of the scaled pair, IM = sqrt(PGA_X * PGA_Y).
    Each pair is scaled by SF = IM_level / IM_ref (same SF in X and Y) for NUM_IM levels from IM_MIN to IM_MAX.
    Collapse: max|u| >= COLLAPSE_RATIO * DSU in X or Y, or non-convergence -> the record is not scaled further.
    Results: IDA curves (EDP vs IM) of 9 engineering demand parameters for X and Y, 16/50/84 % fractile curves,
    collapse IM, collapse fragility curve and damage-state fragility curves (from the damage index DI).

PER-DIRECTION EDPs (X and Y):
    displacement, velocity, acceleration, base reaction, ductility damage index (DI), damping ratio,
    stiffness, energy dissipation capacity index (EDCI) and equivalent viscous damping ratio (EVDR).

EDCI   = 100 * Ed(earthquake) / Ed(cyclic displacement protocol)   (computed separately for X and Y)
EVDR   = 100 * Ed / (4*pi*Es),  Es = 0.5*Fmax*umax
DI     = (Dd - Dy) / (Du - Dy)
"""
#%%------------------------------------------------------
import openseespy.opensees as ops
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import time as ti
import SALAR_MATH as S01
import ANALYSIS_FUNCTION as S02
import DAMPING_RATIO_FUN as S04
import OPENSEEES_HYSTERETICSM_FORCE_DISP_FUN as S08
from scipy.stats import norm
import EQULIVALENT_VISCOUS_DAMPING_RATIO_FUN as S055
import DAMAGE_INDEX_FUN as S066
#%%------------------------------------------------------
# Define parameters (units: m, N)
NUM_GM = 20                                    # Number of ground motions (files Ground_Acceleration_1.txt ... _20.txt)
GM_SHIFT = 1                                   # Y record of analysis g = (g + GM_SHIFT) mod NUM_GM  (0: same record in X and Y)

# IDA settings: intensity measure IM = geometric-mean PGA [g] of the scaled (X, Y) pair
IM_MIN = 0.05                                  # [g] First intensity level
IM_MAX = 2.00                                  # [g] Last intensity level
NUM_IM = 20                                    # Number of intensity levels (equal steps from IM_MIN to IM_MAX)
STOP_AT_COLLAPSE = True                        # True: stop scaling a record once collapse is reached
COLLAPSE_RATIO = 1.0                           # Collapse if max|u| >= COLLAPSE_RATIO * DSU in X or Y (or analysis fails)

DUCT = 10.0                                    # CONSTANT ductility capacity  (DSU = DUCT * DY, must be > 1)
DAMPING_RATIO = 0.03                           # Fixed Structural Damping Ratio
VERBOSE = False                                # True: print every energy / damage-zone message of every run
SEI = 'XY'                                     # Seismic direction: 'X', 'Y' or 'XY'

TOTAL_MASS = 200000.0                          # [kg] Total Mass of Structure (same in X and Y)
GMfact = 9.81                                  # [m/s^2] standard acceleration of gravity (ground motion files are in g)
IV0_X = 0.0005                                 # [m/s] Initial velocity in X Direction
IV0_Y = 0.0005                                 # [m/s] Initial velocity in Y Direction

SHOW_LOOP_PLOTS = False                        # False: close the hysteresis figures created inside the IDA loops
TRACK_TANGENT_PERIOD = False                   # True : eigen-analysis at every step (slow) -> tangent period history

# Spring properties in each direction  (FY [N], OSF = FU/FY, KE [N/m]);  DSU = DUCT * DY (constant ductility)
SPRING = {
    'X': dict(FY=6500000.0, OSF=1.18, KE=350000000.0),
    'Y': dict(FY=8500000.0, OSF=1.18, KE=450000000.0),
}
#%%------------------------------------------------------
# Define Analysis Properties
MAX_ITERATIONS = 5000     # Convergence iteration for test
MAX_TOLERANCE = 1.0e-6    # Convergence tolerance for test
DIR = {'X': 1, 'Y': 2}    # DOF number of each direction
MAT = {'X': 1, 'Y': 2}    # Spring material tags
CMAT = {'X': 3, 'Y': 4}   # Damper material tags
#%%------------------------------------------------------
def SPRING_PARAMS(d, DUCT):
    P = SPRING[d]
    FY, Ke = P['FY'], P['KE']
    FU = P['OSF'] * FY                                # [N] Ultimate Force
    DY = FY / Ke                                      # [m] Yield Displacement
    DSU = DUCT * DY                                   # [m] Ultimate Displacement: DSU = DUCT * DY
    DP = [DY, DSU, 1.1*DSU, 1.25*DSU]
    FP = [FY, FU, 0.20*FU, 0.10*FU]
    DN = [-x for x in DP]
    FN = [-x for x in FP]
    return dict(FY=FY, FU=FU, Ke=Ke, DY=DY, DUCT=DUCT, DSU=DSU, DP=DP, FP=FP, DN=DN, FN=FN)

PAR = {}
def SET_DUCTILITY(DUCT):
    # Update the spring properties of both directions for the ductility DUCT (DSU = DUCT * DY).
    if DUCT <= 1.0:
        raise ValueError("DUCT must be greater than 1 (DSU > DY).")
    PAR['X'] = SPRING_PARAMS('X', DUCT)
    PAR['Y'] = SPRING_PARAMS('Y', DUCT)

SET_DUCTILITY(DUCT)
#%%------------------------------------------------------
# EVALUATION OF DISSIPATED ENERGY CAPACITY INDEX
def DISSIPATED_ENERGY_FUN_WITH_PLOT(displacement, base_shear, method, title="Hysteresis Curve"):
    if method == 1:
        """
        Compute dissipated energy using convex hull and plot the hysteresis curve
        with the outer hull area shaded.
        """
        from scipy.spatial import ConvexHull
        displacement = np.asarray(displacement)
        base_shear  = np.asarray(base_shear)

        if displacement.size != base_shear.size:
            raise ValueError("Displacement and base shear arrays must have equal lengths.")

        points = np.column_stack((displacement, base_shear))
        hull = ConvexHull(points)
        area = hull.volume   # 2D hull -> area

        fig, ax = plt.subplots(figsize=(7, 6))
        ax.plot(displacement, base_shear, 'k-', linewidth=1, label="Hysteresis Curve")
        hull_pts = points[hull.vertices]
        ax.plot(hull_pts[:, 0], hull_pts[:, 1], 'r--', lw=2, label="Convex Hull")
        ax.fill(hull_pts[:, 0], hull_pts[:, 1], color='red', alpha=0.25, label="Hull Area (Energy)")
        ax.set_title(f"{title} - (Convex Hull)")
        ax.set_xlabel("Displacement (m)")
        ax.set_ylabel("Base Shear (N)")
        ax.grid(True, linestyle='--', alpha=0.5)
        ax.legend()

    if method == 2:
        disp = np.asarray(displacement, dtype=float)
        shear = np.asarray(base_shear, dtype=float)

        if disp.size != shear.size:
            raise ValueError("Displacement and base shear arrays must have the same length.")
        if disp.size < 3:
            raise ValueError("At least 3 points are required to form a closed loop.")

        # Close the loop if not already closed (important for shoelace)
        if not (disp[0] == disp[-1] and shear[0] == shear[-1]):
            disp = np.append(disp, disp[0])
            shear = np.append(shear, shear[0])

        # Dissipated energy (E_d) via Shoelace formula
        x = disp
        y = shear
        area = 0.5 * np.abs(np.dot(x[:-1], y[1:]) - np.dot(y[:-1], x[1:]))

        fig, ax = plt.subplots(figsize=(7, 6))
        idx_max = np.argmax(np.abs(disp))
        ax.plot(disp, shear, 'k-', linewidth=1.2, label="Hysteresis Loop")
        ax.scatter(disp[idx_max], shear[idx_max], color='blue', s=80,
                   zorder=5, label=r"$(u_{\rm max}, F_{\rm max})$")
        ax.fill(disp, shear, color='red', alpha=0.25, label=f"E$_d$ = {area:.3f} N·m")
        ax.set_title(title)
        ax.set_xlabel("Displacement (m)")
        ax.set_ylabel("Base Shear (N)")
        ax.grid(True, linestyle='--', alpha=0.5)
        ax.legend(loc='lower right')
        fig.tight_layout()

    return area, fig
#%%------------------------------------------------------
def DECI_ZONE(DECI):
    # Print the damage zone of the Energy Dissipation Capacity Index [%] (if VERBOSE) and cap it at 100.
    if not VERBOSE:
        return min(DECI, 100.0)
    zones = ["ZONE 1: VERY MINOR DAMAGE", "ZONE 2: MINOR DAMAGE", "ZONE 3: MODERATE-LOW DAMAGE",
             "ZONE 4: MODERATE DAMAGE", "ZONE 5: MODERATE-HIGH DAMAGE", "ZONE 6: SEVERE-LOW DAMAGE",
             "ZONE 7: SEVERE-MEDIUM DAMAGE", "ZONE 8: SEVERE-HIGH DAMAGE", "ZONE 9: VERY SEVERE DAMAGE",
             "ZONE 10: FAILURE DAMAGE"]
    if DECI <= 100:
        print(f'\n\tDISSIPATED ENERGY CAPACITY INDEX: {DECI:.3f} [%]\n')
        if DECI <= 0:
            print("\n\tZONE 0: NO DAMAGE\n")
        else:
            print(f"\n\t{zones[min(int(np.ceil(DECI / 10.0)), 10) - 1]}\n")
    else:
        print('\n\tFOR EVALUATION OF DISSIPATED ENERGY CAPACITY INDEX:')
        print('\n\tCHECK THE CYCLIC DISPLACEMENT ANALYSIS AND IF IT IS POSSIBLE')
        print('\t\t\tINCREASE THE DISPLACEMENT.\n')
    return min(DECI, 100.0)
#%%------------------------------------------------------
### OPENSEES FUNCTIONS
def BUILD_MODEL(DR, MAT_TYPE, M):
    # 2-DOF model: node 1 fixed, node 2 free in X (DOF 1) and Y (DOF 2).
    ops.wipe()
    ops.model('basic', '-ndm', 2, '-ndf', 2)

    ops.node(1, 0.0, 0.0)               # Fixed base
    ops.node(2, 0.0, 0.0)               # Mass node
    ops.fix(1, 1, 1)                    # Fix both DOFs of the base
    ops.mass(2, M, M)                   # Mass in X and Y

    for d in ('X', 'Y'):
        P = PAR[d]
        if MAT_TYPE == 'INELASTIC':
            S08.OPENSEEES_HYSTERETICSM_FORCE_DISP_FUN(MAT[d], P['DP'], P['FP'], P['DN'], P['FN'], PLOT=False,
                                                      X_LABEL='Displacement (m)', Y_LABEL='Force [N]',
                                                      TITLE=f'FORCE-DISPLACEMENT CURVE - {d}')
        if MAT_TYPE == 'ELASTIC':
            ops.uniaxialMaterial('Elastic', MAT[d], P['Ke'], 0.0, 0.5*P['Ke'])  # Tension and compression are not same
        omega = np.sqrt(P['Ke'] / M)
        Cd = 2 * DR * omega * M                                  # [N·s/m] Damping coefficient
        ops.uniaxialMaterial('Viscous', CMAT[d], Cd, 1.0)        # alpha = 1.0 -> linear damper

    # One element: X spring + X damper on direction 1, Y spring + Y damper on direction 2
    ops.element('zeroLength', 1, 1, 2, '-mat', MAT['X'], MAT['Y'], CMAT['X'], CMAT['Y'], '-dir', 1, 2, 1, 2)


def SETUP_ANALYSIS(MAT_TYPE):
    ops.constraints('Plain')
    ops.numberer('Plain')
    ops.system('BandGeneral')
    ops.test('NormDispIncr', MAX_TOLERANCE, MAX_ITERATIONS)
    ops.algorithm('Newton')   # Newton for both: the 'Elastic' material above is bilinear (Eneg = 0.5*E)


def TANGENT_PERIODS():
    # Tangent periods (min, max) of the 2-DOF system from eigen analysis.
    lam = ops.eigen('-fullGenLapack', 2)
    T = [2*np.pi/np.sqrt(l) if l > 1e-12 else np.nan for l in lam]
    return np.fmin(T[0], T[1]), np.fmax(T[0], T[1])


def NEW_REC():
    return {'disp': [], 'velo': [], 'acc': [], 'reaction': [], 'stiffness': [], 'DI': []}


def RECORD(REC, MAT_TYPE, dynamic):
    # Store the response of both directions at the current step.
    ops.reactions()
    for d in ('X', 'Y'):
        dof, P, r = DIR[d], PAR[d], REC[d]
        r['reaction'].append(ops.nodeReaction(1, dof))           # BASE REACTION
        r['disp'].append(ops.nodeDisp(2, dof))                   # DISPLACEMENT NODE 2
        if dynamic:
            r['velo'].append(ops.nodeVel(2, dof))                # VELOCITY NODE 2
            r['acc'].append(ops.nodeAccel(2, dof))               # ACCELERATION NODE 2
        u = abs(r['disp'][-1])
        r['stiffness'].append(abs(r['reaction'][-1]) / u if u > 1e-12 else np.nan)
        if MAT_TYPE == 'INELASTIC':
            r['DI'].append(S066.DAMAGE_INDEX_FUN(r['disp'][-1], P['DY'], P['DSU']))   # DAMAGE INDEX
        else:
            r['DI'].append(0.0)
    if TRACK_TANGENT_PERIOD:
        Tmin, Tmax = TANGENT_PERIODS()
        REC['T_MIN'].append(Tmin)
        REC['T_MAX'].append(Tmax)


def SDOF_2D(DAMPING_RATIO, MAT_TYPE, TOTAL_MASS, ANAL_TYPE, GM_X=None, GM_Y=None, SF_X=1.0, SF_Y=1.0, CTRL='X'):
    """
    ANAL_TYPE: 'PERIOD' | 'STATIC' | 'PUSHOVER' | 'CYCLIC_DISPLACEMENT' | 'SEISMIC'
    CTRL     : direction ('X' or 'Y') controlled in PUSHOVER / CYCLIC_DISPLACEMENT
    """
    BUILD_MODEL(DAMPING_RATIO, MAT_TYPE, TOTAL_MASS)
    REC = {'X': NEW_REC(), 'Y': NEW_REC(), 'TIME': [], 'T_MIN': [], 'T_MAX': []}
    center_node = 2

    if ANAL_TYPE == 'PERIOD':
        Tmin, Tmax = TANGENT_PERIODS()
        ops.modalProperties("-print", "-file", f"SALAR_ModalReport_{ANAL_TYPE}.txt", "-unorm")
        return Tmin, Tmax

    # Reference load for static analyses (unit load in each direction)
    if ANAL_TYPE in ('STATIC', 'PUSHOVER', 'CYCLIC_DISPLACEMENT'):
        ops.timeSeries('Linear', 1)
        ops.pattern('Plain', 1, 1)
        if ANAL_TYPE == 'STATIC':
            ops.load(center_node, 1.0, 1.0)
        else:
            ops.load(center_node, *( (1.0, 0.0) if CTRL == 'X' else (0.0, 1.0) ))

    if ANAL_TYPE == 'STATIC':
        SETUP_ANALYSIS(MAT_TYPE)
        ops.integrator('LoadControl', 1.0)
        ops.analysis('Static')
        OK = ops.analyze(1)
        if OK != 0:
            S02.ANALYSIS(OK, 1, MAX_TOLERANCE, MAX_ITERATIONS)
        RECORD(REC, MAT_TYPE, dynamic=False)
        print('\n\nSTATIC ANALYSIS DONE.\n\n')
        return REC

    if ANAL_TYPE == 'PUSHOVER':
        SETUP_ANALYSIS(MAT_TYPE)
        dof = DIR[CTRL]
        DINCR = -0.001                       # [m] Displacement increment
        DMAX = -PAR[CTRL]['DSU']             # [m] Max. displacement
        ops.integrator('DisplacementControl', center_node, dof, DINCR)
        ops.analysis('Static')
        for step in range(int(np.abs(DMAX / DINCR))):
            OK = ops.analyze(1)
            if OK != 0:
                S02.ANALYSIS(OK, 1, MAX_TOLERANCE, MAX_ITERATIONS)
            RECORD(REC, MAT_TYPE, dynamic=False)
        print('\n\nPUSHOVER ANALYSIS DONE.\n\n')
        return REC

    if ANAL_TYPE == 'CYCLIC_DISPLACEMENT':
        SETUP_ANALYSIS(MAT_TYPE)
        dof = DIR[CTRL]
        DMAX = -PAR[CTRL]['DSU']             # [m] Max. displacement
        n_points = 10000
        key_disp = np.array([
             0.0,
             0.1*DMAX,   -0.1*DMAX,
             0.5*DMAX,   -0.5*DMAX,
             0.8*DMAX,   -0.8*DMAX,
             DMAX,       -DMAX,
             0.1*DMAX,   -0.1*DMAX,
             0.5*DMAX,   -0.5*DMAX,
             0.8*DMAX,   -0.8*DMAX,
             DMAX,       -DMAX,
             0.0
        ])
        disp_protocol = np.interp(np.linspace(0, len(key_disp) - 1, n_points),
                                  np.arange(len(key_disp)), key_disp)
        ops.analysis('Static')
        for target_disp in disp_protocol:
            dU = target_disp - ops.nodeDisp(center_node, dof)
            ops.integrator('DisplacementControl', center_node, dof, dU)
            OK = ops.analyze(1)
            if OK != 0:
                S02.ANALYSIS(OK, 1, MAX_TOLERANCE, MAX_ITERATIONS)
            RECORD(REC, MAT_TYPE, dynamic=False)
        print(f'\n\nCYCLIC DISPLACEMENT ANALYSIS ({CTRL}) DONE.\n\n')
        return REC

    if ANAL_TYPE == 'SEISMIC':
        duration = 20.0                      # [s] Analysis duration
        dt = 0.01                            # [s] Time step

        # Define time series + UniformExcitation patterns for the two ground motions
        if SEI in ('X', 'XY'):
            gm_X = GM_X                                                        # acceleration record in g
            ops.timeSeries('Path', 100, '-dt', dt, '-values', *gm_X.tolist(), '-factor', GMfact)
            ops.pattern('UniformExcitation', 100, 1, '-accel', 100, '-vel0', IV0_X, '-fact', SF_X)   # SEISMIC-X
        if SEI in ('Y', 'XY'):
            gm_Y = GM_Y                                                        # acceleration record in g
            ops.timeSeries('Path', 200, '-dt', dt, '-values', *gm_Y.tolist(), '-factor', GMfact)
            ops.pattern('UniformExcitation', 200, 2, '-accel', 200, '-vel0', IV0_Y, '-fact', SF_Y)   # SEISMIC-Y
        print('Seismic Defined Done.')

        SETUP_ANALYSIS(MAT_TYPE)
        ops.integrator('Newmark', 0.5, 0.25)
        ops.analysis('Transient')

        stable = 0
        current_time = 0.0
        while stable == 0 and current_time < duration:
            stable = ops.analyze(1, dt)
            if stable != 0:
                S02.ANALYSIS(stable, 1, MAX_TOLERANCE, MAX_ITERATIONS)
            current_time = ops.getTime()
            REC['TIME'].append(current_time)
            RECORD(REC, MAT_TYPE, dynamic=True)
        REC['failed'] = (stable != 0)        # True: analysis did not converge (treated as collapse in the IDA)
        print('\n\nSEISMIC ANALYSIS DONE.\n\n')

        # Damping ratio by logarithmic decrement (each direction)
        REC['damping_ratio'] = {d: S04.DAMPING_RATIO(REC[d]['disp']) for d in ('X', 'Y')}
        return REC
#%%------------------------------------------------------
# Analysis Durations:
starttime = ti.process_time()

KEYS = ('time', 'displacement', 'velocity', 'acceleration', 'base_reaction', 'DI', 'K', 'dr', 'edci', 'zeta')

# Collect Data  (each key -> {'X': [...], 'Y': [...]}, one row per ground motion, one column per IM level)
DATA = {k: {'X': [], 'Y': []} for k in range(1, 10)}
# 1: DISP, 2: VELOCITY, 3: ACCELERATION, 4: REACTION, 5: DI, 6: DAMPING RATIO, 7: STIFFNESS,
# 8: DISSIPATED ENERGY CAPACITY INDEX, 9: EQUIVALENT VISCOUS DAMPING RATIO

# Elastic period of each direction: T = 2*pi*sqrt(m/K)
T_EL = {d: float(2*np.pi*np.sqrt(TOTAL_MASS / PAR[d]['Ke'])) for d in ('X', 'Y')}
print(f"Elastic periods: T_X = {T_EL['X']:.4f} s | T_Y = {T_EL['Y']:.4f} s")

# Load the ground motions once (values in g) and define the (X, Y) record pairs
GM_ALL = [np.loadtxt(f'Ground_Acceleration_{k+1}.txt') for k in range(NUM_GM)]
GM_PAIRS = [(k, (k + GM_SHIFT) % NUM_GM) for k in range(NUM_GM)]            # (X record, Y record)
PGA_RAW = {'X': [float(np.max(np.abs(GM_ALL[kx]))) for kx, ky in GM_PAIRS],  # unscaled PGA [g]
           'Y': [float(np.max(np.abs(GM_ALL[ky]))) for kx, ky in GM_PAIRS]}

def IM_REFERENCE(px, py):
    # Unscaled intensity of a record pair: PGA of X, PGA of Y, or geometric mean for 'XY'.
    if SEI == 'X':
        return px
    if SEI == 'Y':
        return py
    return float(np.sqrt(px * py))

IM_REF = [IM_REFERENCE(PGA_RAW['X'][g], PGA_RAW['Y'][g]) for g in range(NUM_GM)]
IM_LEVELS = np.linspace(IM_MIN, IM_MAX, NUM_IM)                              # [g] target intensity levels

#%% BASELINE: CYCLIC DISPLACEMENT ANALYSIS FOR EACH DIRECTION (DMAX = DSU is constant -> run once)
ED_CP = {}
for d in ('X', 'Y'):
    REC_CP = SDOF_2D(DAMPING_RATIO, 'INELASTIC', TOTAL_MASS, 'CYCLIC_DISPLACEMENT', CTRL=d)
    ED_CP[d], fig_CP = DISSIPATED_ENERGY_FUN_WITH_PLOT(REC_CP[d]['disp'], REC_CP[d]['reaction'], method=2,
                                                       title=f"Cyclic Loading ({d}), DUCT = {DUCT:.2f} – Dissipated Energy")
    fig_CP.show()
    print(f"Dissipated Energy from Cyclic Displacement {d} = {ED_CP[d]:.2f} N·m  (DSU = {PAR[d]['DSU']:.4f} m)")

#%% INCREMENTAL DYNAMIC ANALYSIS
MX_ALL = []
IM_COLLAPSE = np.full(NUM_GM, np.nan)          # IM at which each record pair collapses (NaN: no collapse up to IM_MAX)
IDX_COLLAPSE = np.full(NUM_GM, -1)             # index of the collapse level

for g, (kx, ky) in enumerate(GM_PAIRS):

    # Lists of maxima for this ground-motion pair (one value per IM level)
    mx = {d: {k: [] for k in KEYS} for d in ('X', 'Y')}
    collapsed = False

    for i, IM in enumerate(IM_LEVELS):

        if collapsed and STOP_AT_COLLAPSE:
            for d in ('X', 'Y'):
                for k in KEYS:
                    mx[d][k].append(np.nan)               # IDA curve ends at the collapse point
            continue

        SF = IM / IM_REF[g]                               # scale factor of this pair at this IM level

        # SEISMIC ANALYSIS (DYNAMIC TIME-HISTORY ANALYSIS) - X AND Y GROUND MOTIONS TOGETHER
        REC_SEI = SDOF_2D(DAMPING_RATIO, 'INELASTIC', TOTAL_MASS, 'SEISMIC', GM_ALL[kx], GM_ALL[ky], SF, SF)

        for d in ('X', 'Y'):
            R = REC_SEI[d]

            #%% START - Energy Dissipation Capacity Index
            Ed_SEI, fig_SEI = DISSIPATED_ENERGY_FUN_WITH_PLOT(
                R['disp'], R['reaction'], method=2,
                title=f"Earthquake Response ({d}) – Dissipated Energy")
            if SHOW_LOOP_PLOTS:
                fig_SEI.show()
            else:
                plt.close(fig_SEI)
            if VERBOSE:
                print(f"Dissipated Energy from Earthquake {d} = {Ed_SEI:.2f} N·m")
            DECI = DECI_ZONE(100 * Ed_SEI / ED_CP[d])
            #%% END - Energy Dissipation Capacity Index

            #%% START - Equivalent viscous damping ratio
            zeta = S055.EQULIVALENT_VISCOUS_DAMPING_RATIO_FUN(
                R['disp'], R['reaction'], 1, "Displacement [m]", "Base Reaction [N]",
                f"Equivalent viscous damping ratio ({d}) - Incremental Dynamic Analysis Hysteresis")
            if VERBOSE:
                print(f"Equivalent viscous damping ratio {d} = {zeta:.4f}")
            #%% END - Equivalent viscous damping ratio

            # Calculate and store the max absolute values
            mx[d]['time'].append(np.max(np.abs(REC_SEI['TIME'])))
            mx[d]['displacement'].append(np.max(np.abs(R['disp'])))
            mx[d]['velocity'].append(np.max(np.abs(R['velo'])))
            mx[d]['acceleration'].append(np.max(np.abs(R['acc'])))
            mx[d]['base_reaction'].append(np.max(np.abs(R['reaction'])))
            mx[d]['DI'].append(np.max(np.abs(R['DI'])))
            mx[d]['K'].append(np.nanmax(np.abs(R['stiffness'])))
            mx[d]['dr'].append(REC_SEI['damping_ratio'][d])
            mx[d]['edci'].append(DECI)
            mx[d]['zeta'].append(zeta)

        # Collapse check: ultimate displacement reached in X or Y, or non-convergence
        collapsed = bool(REC_SEI['failed']) or any(
            mx[d]['displacement'][-1] >= COLLAPSE_RATIO * PAR[d]['DSU'] for d in ('X', 'Y'))
        if collapsed:
            IM_COLLAPSE[g] = IM
            IDX_COLLAPSE[g] = i
            print(f'   >> COLLAPSE of pair {g + 1} at IM = {IM:.3f} g (SF = {SF:.3f})')

        print(f'IDA - GM {g + 1}/{NUM_GM} (X: file {kx+1}, Y: file {ky+1}) - IM {i + 1}/{NUM_IM} = {IM:.3f} g - SF = {SF:.3f}')

    # Store Data
    MX_ALL.append(mx)
    for d in ('X', 'Y'):
        for key, name in zip(range(1, 10), ('displacement', 'velocity', 'acceleration', 'base_reaction',
                                            'DI', 'dr', 'K', 'edci', 'zeta')):
            DATA[key][d].append(mx[d][name])
    print(f'\n GROUND MOTION {g + 1}/{NUM_GM} DONE \n')
else:
    print('\n\n Analysis completed successfully')

totaltime = ti.process_time() - starttime
print(f'\nTotal time (s): {totaltime:.4f} \n\n')

# All valid (non-collapsed-padding) IDA points are pooled for the statistics below
FLAT = {d: {k: [] for k in KEYS} for d in ('X', 'Y')}
GM_FLAT, IM_FLAT = [], []
for g, run in enumerate(MX_ALL):
    valid = [not np.isnan(v) for v in run['X']['displacement']]
    for d in ('X', 'Y'):
        for k in KEYS:
            FLAT[d][k] += [v for v, ok in zip(run[d][k], valid) if ok]
    GM_FLAT += [g + 1 for ok in valid if ok]
    IM_FLAT += [float(im) for im, ok in zip(IM_LEVELS, valid) if ok]
max_X, max_Y = FLAT['X'], FLAT['Y']
#%%------------------------------------------------------
# OUTPUT DATA FROM IDA TO EXCEL FILE
labels = {1: "DISP", 2: "VELO", 3: "ACC", 4: "BASE_REACTION", 5: "DAMAGE_INDEX", 6: "DAMPING_RATIO",
          7: "STIFFNESS", 8: "EDCI", 9: "EVDR"}
IM_COLS = [f"IM_{v:.3f}g" for v in IM_LEVELS]

with pd.ExcelWriter("IDA_2DOF_20GM_CONSTANT_DUCTILITY_RESULTS.xlsx", engine="openpyxl") as writer:
    for key, value in DATA.items():
        for d in ('X', 'Y'):
            pd.DataFrame(value[d], columns=IM_COLS).to_excel(writer, sheet_name=f"{labels[key]}_{d}"[:31], index=False)
    pd.DataFrame({'IM_PGA_g': IM_LEVELS}).to_excel(writer, sheet_name="IM_LEVELS", index=False)
    pd.DataFrame({'T_X': [T_EL['X']], 'T_Y': [T_EL['Y']]}).to_excel(writer, sheet_name="PERIOD", index=False)
    pd.DataFrame({'DUCT': [DUCT], 'DSU_X': [PAR['X']['DSU']], 'DSU_Y': [PAR['Y']['DSU']],
                  'DAMPING_RATIO': [DAMPING_RATIO]}).to_excel(writer, sheet_name="DUCTILITY", index=False)
    pd.DataFrame({'GM_index': np.arange(1, NUM_GM + 1), 'X_file': [kx + 1 for kx, ky in GM_PAIRS],
                  'Y_file': [ky + 1 for kx, ky in GM_PAIRS], 'PGA_X_raw_g': PGA_RAW['X'],
                  'PGA_Y_raw_g': PGA_RAW['Y'], 'IM_ref_g': IM_REF,
                  'IM_collapse_g': IM_COLLAPSE}).to_excel(writer, sheet_name="GROUND_MOTIONS", index=False)

print("Excel file saved: IDA_2DOF_20GM_CONSTANT_DUCTILITY_RESULTS.xlsx")
#%%------------------------------------------------------
# PLOT THE IDA CURVES (X AND Y):  EDP on the horizontal axis, IM on the vertical axis
def PLOT_IDA(COUNT, d, YLABEL, TITLE):
    import warnings
    arr = np.array(DATA[COUNT][d], dtype=float)         # Shape: (NUM_GM, NUM_IM), NaN after collapse
    n = arr.shape[0]
    # one distinct color per ground motion
    idx = (np.arange(n) % 10) * 2 + (np.arange(n) // 10) % 2      # tab20 order: neighbours get clearly different colors
    colors = plt.cm.tab20(idx) if n <= 20 else plt.cm.turbo(np.linspace(0, 1, n))

    fig, ax = plt.subplots(figsize=(13, 8))

    # Statistics at each IM level over the records still alive at that level
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        mean = np.nanmean(arr, axis=0)
        std = np.nanstd(arr, axis=0)
        med = np.nanmedian(arr, axis=0)
        p16 = np.nanpercentile(arr, 16, axis=0)
        p84 = np.nanpercentile(arr, 84, axis=0)

    # Mean ± standard deviation band (drawn first, behind the curves)
    ax.fill_between(IM_LEVELS, np.maximum(mean - std, 0.0), mean + std, color='gray', alpha=0.25, zorder=1, label='Mean ± Std')

    # Individual IDA curves, each ground motion with its own color
    for g in range(n):
        ok = ~np.isnan(arr[g])
        kx, ky = GM_PAIRS[g]
        ax.plot(IM_LEVELS[ok], arr[g][ok], color=colors[g], lw=1.4, alpha=0.9, marker='o', ms=3, zorder=2,
                label=f'GM {g + 1} (X: {kx + 1}, Y: {ky + 1})')
        if IDX_COLLAPSE[g] >= 0:                         # collapse point of this record
            ax.plot(IM_LEVELS[IDX_COLLAPSE[g]], arr[g][IDX_COLLAPSE[g]], 'x', color='k', ms=8, mew=2, zorder=4,
                    label='Collapse point' if g == int(np.argmax(IDX_COLLAPSE >= 0)) else None)

    ax.plot(IM_LEVELS, mean, color='black', lw=3, ls='-.', zorder=5, label='Mean')
    ax.plot(IM_LEVELS, med, color='red', lw=3, zorder=5, label='Median (50 %)')
    ax.plot(IM_LEVELS, p16, color='green', lw=2, ls='--', zorder=5, label='16 %')
    ax.plot(IM_LEVELS, p84, color='orange', lw=2, ls='--', zorder=5, label='84 %')

    ax.set_xlabel('Intensity measure IM: geometric-mean PGA [g]')
    ax.set_ylabel(YLABEL)
    ax.set_title(f'{TITLE} - {d} Direction')
    ax.grid(True)
    ax.legend(loc='center left', bbox_to_anchor=(1.01, 0.5), fontsize=8)
    fig.tight_layout()
    plt.show()

IDA_PLOTS = [
    (1, "Max Displacement [m]",                      "IDA Curves - Displacement"),
    (2, "Max Velocity [m/s]",                        "IDA Curves - Velocity"),
    (3, "Max Acceleration [m/s²]",                   "IDA Curves - Acceleration"),
    (4, "Max Base Reaction [N]",                     "IDA Curves - Base Reaction"),
    (5, "Damage Index (DI) [%]",                     "IDA Curves - Ductility Damage Index"),
    (6, "Damping Ratio [%]",                         "IDA Curves - Damping Ratio"),
    (7, "Structural Stiffness [N/m]",                "IDA Curves - Stiffness"),
    (8, "Energy Dissipation Capacity Index [%]",     "IDA Curves - Energy Dissipation Capacity Index"),
    (9, "Equivalent viscous damping ratio [%]",      "IDA Curves - Equivalent viscous damping ratio"),
]
for d in ('X', 'Y'):
    for COUNT, XLABEL, TITLE in IDA_PLOTS:
        PLOT_IDA(COUNT, d, XLABEL, TITLE)
#%%------------------------------------------------------
# FRAGILITY CURVES FROM THE IDA (lognormal fit: median theta and dispersion beta)
def LOGNORMAL_FIT(x):
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x) & (x > 0)]
    if x.size < 2:
        return None
    return float(np.exp(np.mean(np.log(x)))), float(np.std(np.log(x), ddof=1))

def PLOT_FRAGILITY(samples, label, ax, color):
    # samples: IM at which each record reaches the state (NaN: not reached up to IM_MAX)
    s = np.sort(np.asarray(samples, dtype=float)[np.isfinite(samples)])
    fit = LOGNORMAL_FIT(s)
    if len(s) > 0:
        ax.step(s, np.arange(1, len(s) + 1) / NUM_GM, where='post', color=color, alpha=0.5, lw=1)  # empirical
    if fit is None:
        print(f"{label}: fewer than 2 records reached this state up to IM_MAX -> no fit")
        return
    theta, beta = fit
    im = np.linspace(1e-3, IM_MAX * 1.2, 400)
    ax.plot(im, norm.cdf(np.log(im / theta) / beta), color=color, lw=2,
            label=f'{label}: median = {theta:.3f} g, beta = {beta:.2f}  ({len(s)}/{NUM_GM} reached)')
    print(f"{label}: median IM = {theta:.4f} g | beta = {beta:.3f} | records reaching the state = {len(s)}/{NUM_GM}")

# Collapse fragility curve
plt.figure(figsize=(9, 6))
PLOT_FRAGILITY(IM_COLLAPSE, 'Collapse', plt.gca(), 'red')
plt.xlabel('Intensity measure IM: geometric-mean PGA [g]')
plt.ylabel('P(collapse | IM)')
plt.title('Collapse Fragility Curve from IDA')
plt.grid(True)
plt.legend()
plt.tight_layout()
plt.show()

# Damage-state fragility curves from the damage index DI [%]  (X, Y and governing = max of X and Y)
DI_STATES = {'Minor Damage Level': 20.0, 'Moderate Damage Level': 40.0,
             'Severe Damage Level': 60.0, 'Failure Level': 100.0}

def IM_AT_THRESHOLD(curve, thr):
    # IM at which the (running-maximum) EDP curve first reaches thr (linear interpolation); NaN if never.
    c = np.asarray(curve, dtype=float)
    valid = ~np.isnan(c)
    if not valid.any():
        return np.nan
    run = np.maximum.accumulate(np.where(valid, c, -np.inf))
    hit = np.where(run >= thr)[0]
    if hit.size == 0:
        return np.nan
    k = int(hit[0])
    if k == 0 or not np.isfinite(run[k - 1]):
        return float(IM_LEVELS[k])
    f = (thr - run[k - 1]) / (run[k] - run[k - 1])
    return float(IM_LEVELS[k - 1] + f * (IM_LEVELS[k] - IM_LEVELS[k - 1]))

DI_X = np.array(DATA[5]['X'], dtype=float)
DI_Y = np.array(DATA[5]['Y'], dtype=float)
for name, DIM in (('X', DI_X), ('Y', DI_Y), ('Governing (max of X, Y)', np.fmax(DI_X, DI_Y))):
    plt.figure(figsize=(9, 6))
    for (state, thr), color in zip(DI_STATES.items(), ('green', 'gold', 'orange', 'red')):
        IM_state = [IM_AT_THRESHOLD(DIM[g], thr) for g in range(NUM_GM)]
        PLOT_FRAGILITY(IM_state, f'{state} (DI >= {thr:.0f} %)', plt.gca(), color)
    plt.xlabel('Intensity measure IM: geometric-mean PGA [g]')
    plt.ylabel('P(damage state | IM)')
    plt.title(f'Damage-State Fragility Curves from IDA - {name}')
    plt.grid(True)
    plt.legend(fontsize=8)
    plt.tight_layout()
    plt.show()
#%%------------------------------------------------------
# Print the last results (last valid IDA point of the last record pair)
for d in ('X', 'Y'):
    M = max_X if d == 'X' else max_Y
    print(f"\nMaximum Absolute Values - Direction {d}:")
    print("Duration:", M['time'][-1])
    print("Displacement:", M['displacement'][-1])
    print("Velocity:", M['velocity'][-1])
    print("Acceleration:", M['acceleration'][-1])
    print("Base Reaction:", M['base_reaction'][-1])
    print("Ductility Damage Index:", M['DI'][-1])
    print("Energy Dissipation Capacity Index:", M['edci'][-1])
    print("Equivalent viscous damping ratio:", M['zeta'][-1])
    print("Elastic period:", T_EL[d])
print(f"\nCollapsed record pairs: {int(np.sum(IDX_COLLAPSE >= 0))}/{NUM_GM} | "
      f"median collapse IM = {np.nanmedian(IM_COLLAPSE) if np.any(IDX_COLLAPSE >= 0) else float('nan'):.4f} g")
#%%------------------------------------------------------
for d in ('X', 'Y'):
    M = max_X if d == 'X' else max_Y
    S01.HISROGRAM_BOXPLOT(M['displacement'], HISTO_COLOR='blue', LABEL=f'Displacement {d}')
    S01.HISROGRAM_BOXPLOT(M['velocity'], HISTO_COLOR='purple', LABEL=f'Velocity {d}')
    S01.HISROGRAM_BOXPLOT(M['acceleration'], HISTO_COLOR='green', LABEL=f'Acceleration {d}')
    S01.HISROGRAM_BOXPLOT(M['base_reaction'], HISTO_COLOR='gold', LABEL=f'Base Reaction {d}')
    S01.HISROGRAM_BOXPLOT(M['DI'], HISTO_COLOR='pink', LABEL=f'Ductility Damage Index {d}')
    S01.HISROGRAM_BOXPLOT(M['edci'], HISTO_COLOR='cyan', LABEL=f'Energy Dissipation Capacity Index {d}')
    S01.HISROGRAM_BOXPLOT(M['zeta'], HISTO_COLOR='brown', LABEL=f'Equivalent viscous damping ratio {d}')
#%%------------------------------------------------------
# Last-analysis acceleration time history of both directions
REC_LAST = REC_SEI
plt.figure(figsize=(10, 6))
plt.plot(REC_LAST['TIME'], REC_LAST['X']['acc'], lw=1, color='black', label='X')
plt.plot(REC_LAST['TIME'], REC_LAST['Y']['acc'], lw=1, color='red', label='Y')
plt.xlabel('Time (s)')
plt.ylabel('Acceleration (m/s²)')
plt.title(f"Last Analysis Response - MAX. ABS. X: {np.max(np.abs(REC_LAST['X']['acc'])):.4f} | "
          f"Y: {np.max(np.abs(REC_LAST['Y']['acc'])):.4f}")
plt.legend()
plt.grid(True)
plt.show()
#%%------------------------------------------------------
# HYSTERESIS LOOPS AND DISPLACEMENT ORBIT OF THE LAST DYNAMIC ANALYSIS
fig, axs = plt.subplots(1, 3, figsize=(18, 6))
for ax, d in zip(axs[:2], ('X', 'Y')):
    ax.plot(REC_LAST[d]['disp'], REC_LAST[d]['reaction'], color='black')
    ax.set_xlabel(f"Displacement {d} [m]")
    ax.set_ylabel(f"Base Reaction {d} [N]")
    ax.set_title(f"Hysteresis Loop - {d}")
    ax.grid(True)
axs[2].plot(REC_LAST['X']['disp'], REC_LAST['Y']['disp'], color='navy')
axs[2].set_xlabel("Displacement X [m]")
axs[2].set_ylabel("Displacement Y [m]")
axs[2].set_title("Displacement Orbit (X-Y)")
axs[2].set_aspect('equal', adjustable='datalim')
axs[2].grid(True)
plt.tight_layout()
plt.show()
#%%------------------------------------------------------
# Cumulative Maximum Absolute Value of Last Analysis Data
def MAX_ABS(X):
    return np.maximum.accumulate(np.abs(np.asarray(X)))

TIME_SEI = REC_LAST['TIME']
for d in ('X', 'Y'):
    R = REC_LAST[d]
    for name, ylabel, key in (('Displacement', 'Displacement [m]', 'disp'),
                              ('Velocity', 'Velocity [m/s]', 'velo'),
                              ('Acceleration', 'Acceleration [m/s^2]', 'acc'),
                              ('Base-reaction', 'Base-reaction [N]', 'reaction')):
        Z = MAX_ABS(R[key])
        plt.figure(figsize=(8, 6))
        plt.plot(TIME_SEI, R[key], color='blue', linewidth=2)
        plt.plot(TIME_SEI, Z, color='red', linewidth=2)
        plt.xlabel('Time [s]')
        plt.ylabel(ylabel)
        plt.title(f'Time vs {name} ({d}) - MAX. ABS: {Z[-1]}')
        plt.grid()
        plt.show()
#%%------------------------------------------------------
# EXPORT POOLED IDA DATA TO EXCEL
with pd.ExcelWriter('MDOF2D_IDA_20GM_CONSTANT_DUCTILITY_DATA_RESULTS.xlsx', engine='openpyxl') as writer:
    for d in ('X', 'Y'):
        M = max_X if d == 'X' else max_Y
        pd.DataFrame({
            'GM_index': GM_FLAT,
            'IM_PGA_g': IM_FLAT,
            'Max_displacement': M['displacement'],
            'Max_velocity': M['velocity'],
            'Max_acceleration': M['acceleration'],
            'Max_Base_Reaction': M['base_reaction'],
            'Ductility_Damage_Index': M['DI'],
            'Energy Dissipation Capacity Index': M['edci'],
            'Equivalent viscous damping ratio': M['zeta'],
        }).to_excel(writer, sheet_name=f'RESULTS_{d}', index=False)
#%%------------------------------------------------------
# SCATTER + CLUSTER PLOTS (X AND Y)
for d in ('X', 'Y'):
    M = max_X if d == 'X' else max_Y
    for XL, YL, XD, YD, COLOR in (
        ('Displacement', 'Base Reaction', M['displacement'], M['base_reaction'], 'orange'),
        ('Velocity', 'Base Reaction', M['velocity'], M['base_reaction'], 'cyan'),
        ('Acceleration', 'Base Reaction', M['acceleration'], M['base_reaction'], 'lime'),
        ('Displacement', 'Structural Ductility Damage Index (%)', M['displacement'], M['DI'], 'purple')):
        TITLE = f'{YL} and {XL} scatter chart - {d}'
        S01.PLOT_SCATTER(XD, YD, XL, YL, TITLE, COLOR, LOG=0, ORDER=1)
        S01.CLUSTER_DATA(XD, YD, XL, YL, MAX_CLUSTERS=3)
#%%------------------------------------------------------
# PLOT THE TIME-HISTORY (X AND Y)
for d in ('X', 'Y'):
    R = REC_LAST[d]
    S01.PLOT_TIME_HISTORY(TIME_SEI, R['disp'], R['velo'], R['acc'], R['reaction'])
#%%------------------------------------------------------
# RANDOM FOREST / HEATMAP / MULTIPLE REGRESSION (X AND Y)
for d in ('X', 'Y'):
    M = max_X if d == 'X' else max_Y
    df = pd.DataFrame({
        'Max_displacement': M['displacement'],
        'Max_velocity': M['velocity'],
        'Max_acceleration': M['acceleration'],
        'Max_Base_Reaction': M['base_reaction'],
        'Ductility_Damage_Index': M['DI'],
        'Energy_Dissipation_Capacity_Index': M['edci'],
        'Equivalent_viscous_damping_ratio': M['zeta'],
    })
    print(f'\n------ DIRECTION {d} ------')
    S01.RANDOM_FOREST(df)
    S01.PLOT_HEATMAP(df)
    S01.MULTIPLE_REGRESSION(df)

#############################
#  Robust Analysis Step     #
#############################
"""
ANALYSIS() performs ONE analysis step with a ladder of convergence strategies.

Return codes of ops.analyze():   0 = converged,  <0 = failed (-1/-2/-3 solver/integrator/algorithm failure).

Behaviour (differences from the previous version):
  * the first attempt uses the default Newton + NormDispIncr, so the ladder is NOT run on good steps;
  * the function RETURNS the final flag -> the caller can stop the analysis on failure;
  * the default test/algorithm are restored after a successful fallback, so one hard step
    does not leave the whole remaining analysis on a slow algorithm.
"""
import openseespy.opensees as ops

_LADDER = [
    ('NormDispIncr',        ('Newton',)),
    ('NormDispIncr',        ('Newton', '-initial')),
    ('NormDispIncr',        ('KrylovNewton',)),
    ('NormDispIncr',        ('NewtonLineSearch',)),
    ('NormDispIncr',        ('BFGS',)),
    ('RelativeEnergyIncr',  ('Newton', '-initial')),
    ('RelativeEnergyIncr',  ('KrylovNewton',)),
]

def SET_DEFAULTS(tol, max_iter):
    ops.test('NormDispIncr', tol, max_iter, 0)
    ops.algorithm('Newton')

def ANALYSIS(tol=1.0e-6, max_iter=100, dt=None, verbose=False):
    """One step (static: analyze(1), transient: analyze(1, dt)). Returns 0 if converged."""
    ok = -1
    for k, (test, alg) in enumerate(_LADDER):
        ops.test(test, tol if test != 'RelativeEnergyIncr' else 1e-8, max_iter, 0)
        ops.algorithm(*alg)
        ok = ops.analyze(1) if dt is None else ops.analyze(1, dt)
        if ok == 0:
            if k > 0 and verbose:
                print(f'   (converged with {test} + {alg})')
            break
    SET_DEFAULTS(tol, max_iter)          # restore defaults for the next step
    return ok

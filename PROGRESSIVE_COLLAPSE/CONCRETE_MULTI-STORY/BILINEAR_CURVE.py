import numpy as np

def BILINEAR_FIT(disp, force, slope_idx=10, end_idx=None, verbose=True):
    """
    Equal-energy bilinear idealisation of a monotonic capacity curve.
      k0       : initial secant stiffness taken at point `slope_idx`
      end_idx  : index of the ultimate point (default = last point; pass the index of
                 first bar fracture / peak load if you want a different definition)
    Returns X=[0,dy,du], Y=[0,Fy,Fu], and a dict of indicators.
    """
    d = np.abs(np.asarray(disp, float)); f = np.abs(np.asarray(force, float))
    n = (len(d) - 1) if end_idx is None else int(end_idx)
    d, f = d[:n + 1], f[:n + 1]
    area = (np.trapezoid if hasattr(np, "trapezoid") else np.trapz)(f, d)
    k0 = f[slope_idx] / d[slope_idx]
    du, Fu = d[-1], f[-1]
    dy = (Fu * du - 2.0 * area) / (Fu - k0 * du)          # equal energy
    if not (0.0 < dy < du):
        raise ValueError('Bilinear fit failed (check slope_idx / end_idx).')
    Fy = k0 * dy
    X, Y = np.array([0.0, dy, du]), np.array([0.0, Fy, Fu])
    res = dict(K_elastic=Fy / dy, K_tangent=(Fu - Fy) / (du - dy),
               ductility=du / dy, overstrength=Fu / Fy)
    if verbose:
        print(f"  Elastic stiffness {res['K_elastic']:.4g} | post-yield stiffness {res['K_tangent']:.4g} | "
              f"ductility {res['ductility']:.3f} | overstrength {res['overstrength']:.3f}")
    return X, Y, res

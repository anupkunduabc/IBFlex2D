"""Predefined benchmark cases. Values are SI quantities divided by rho_f = 1000 kg/m^3
(the flag case is non-dimensional: L = U = rho_f = 1)."""
import math

# Flexible flag (filament) in a uniform flow, pinned leading edge, streamwise gravity:
# Huang, Shin & Sung (2007), Re = 200, mass ratio 1.5, bending stiffness 0.0015, Fr = 0.5.
# Domain 12 L x 8 L with the leading edge 6 L downstream of the inlet: a shorter inlet distance
# or a narrower channel raises the amplitude (see validation/runs/FLAG-H07_*).
_FLAG = dict(domain="channel", body="none", inflow="uniform", walls="slip", Lx=12.0, Ly=8.0,
             xc=6.0, yc=4.0, U_mean=1.0, nu=5e-3, rho_f_SI=1.0, ramp_time=0.0,
             plate="elastic", thick=False, L_plate=1.0, h=0.01, mu_l=1.5, EI=1.5e-3, EA=1e3,
             root="pinned", theta0=0.1 * math.pi, g_x=0.5, ny=384, T_end=30.0)

CASES = {
    # Schafer & Turek (1996), 2D-2: rigid cylinder in a channel, Re = 100
    "ST-2D2": dict(Lx=2.2, plate="none", U_mean=1.0, nu=1e-3, ramp_time=0.0, T_end=12.0),
    # Turek & Hron (2006): rigid plate (CFD) and elastic plate (FSI) tests
    "CFD2": dict(plate="rigid", U_mean=1.0, T_end=12.0),
    "CFD3": dict(plate="rigid", U_mean=2.0, T_end=10.0),
    "FSI1": dict(plate="elastic", U_mean=0.2, rho_s=1.0, E=1.4e3, T_end=20.0),
    "FSI2": dict(plate="elastic", U_mean=1.0, rho_s=10.0, E=1.4e3, T_end=15.0),
    "FSI3": dict(plate="elastic", U_mean=2.0, rho_s=1.0, E=5.6e3, T_end=10.0),
    # Kundu, Soti, Bhardwaj & Thompson (2017), J. Fluids Struct. 68, 423-443
    "K17-rho5": dict(plate="elastic", U_mean=1.0, rho_s=5.0, E=1.4e3, T_end=30.0),   # slow onset
    "K17-Re200": dict(plate="elastic", U_mean=1.0, nu=5e-4, rho_s=10.0, E=1.4e3, T_end=15.0),
    "K17-lockin": dict(plate="elastic", U_mean=1.0, rho_s=10.0, E=1.4e3, K=0.4, St_f=0.4, T_end=25.0),
    # free flag without a cylinder (length scale L = 1, ny = 384 gives L/dx = 48)
    "FLAG-H07": _FLAG,
}

# published reference values used by the validation scripts
REFERENCE = {
    "ST-2D2": dict(Cd_max=(3.22, 3.24), Cl_max=(0.99, 1.01), St=(0.295, 0.305)),
    "CFD3": dict(drag=(439.45, 5.6183, 4.3956), lift=(-11.893, 437.81, 4.3956)),
    "FSI1": dict(ux=(0.0227e-3, 0, None), uy=(0.8209e-3, 0, None), drag=(14.295, 0, None), lift=(0.7638, 0, None)),
    "FSI2": dict(ux=(-14.58e-3, 12.44e-3, 3.8), uy=(1.23e-3, 80.6e-3, 2.0),
                 drag=(208.83, 73.75, 3.8), lift=(0.88, 234.2, 2.0)),
    "FSI3": dict(ux=(-2.69e-3, 2.53e-3, 10.9), uy=(1.48e-3, 34.38e-3, 5.3),
                 drag=(457.3, 22.66, 10.9), lift=(2.22, 149.78, 5.3)),
    # Kundu et al. (2017), Tables 3 and 6: max tip displacement / D and plate Strouhal number
    "K17-FSI2": dict(Ytip=0.83, Stp=0.19),
    "K17-rho5": dict(Ytip=0.45, Stp=0.23),
    "K17-Re200": dict(Ytip=0.89, Stp=0.20),
    # trailing-edge transverse amplitude A/L and St = f L / U, as tabulated by Goza & Colonius
    # (2017, J. Comput. Phys. 336, 401-411, Table 2): Huang et al. (2007) 0.35, 0.30;
    # Wang et al. 0.35, 0.31; Lee et al. 0.38, 0.31; Goza & Colonius 0.38, 0.32.
    "FLAG-H07": dict(A=(0.35, 0.38), St=(0.30, 0.32)),
}

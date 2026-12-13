"""
IBFlex2D solver: 2D incompressible flow past a thin elastic plate, attached to a cylinder in a
channel or as a free flag in a uniform stream (body="none", inflow="uniform", walls="slip").

Fluid      Incompressible Navier-Stokes on a uniform staggered (MAC) grid. Central differences
           for convection and diffusion, 2nd-order Adams-Bashforth in time, Chorin projection.
           The pressure Poisson equation is solved directly with a 2D cosine transform.
Cylinder   Direct forcing on grid faces inside the cylinder (rigid, at rest), if present.
Plate      Geometrically nonlinear, extensible Euler-Bernoulli beam (plane-strain stiffness),
           clamped or pinned at the root and free at the tip, sub-cycled explicitly.
Coupling   Immersed boundary method: Roma 3-point delta function and feedback forcing
           F = alpha * int(u_f - u_s) dt + beta * (u_f - u_s) on Lagrangian markers placed on the
           plate outline (thickness h). Marker forces and their moments are transferred to the beam.
           The fluid enclosed by the outline is treated with one of three models (see `enclosed`).

Units: all quantities are dimensional SI divided by the fluid density (rho_f = 1).
Forces are reported per unit depth and multiplied back by `rho_f_SI` in the statistics.
"""
from __future__ import annotations

import time
from dataclasses import dataclass, asdict, field

import numpy as np
from scipy.fft import dctn, idctn


# --------------------------------------------------------------------------------------
# configuration
# --------------------------------------------------------------------------------------
@dataclass
class Config:
    # domain and grid
    Lx: float = 2.5                  # channel length [m]
    Ly: float = 0.41                 # channel height [m]
    ny: int = 128                    # cells across the channel (dx = dy)
    domain: str = "channel"          # "channel" (inflow/outflow) or "box" (closed, free-slip walls)
    walls: str = "noslip"            # channel top/bottom walls: "noslip" or "slip"
    body: str = "cylinder"           # "cylinder" or "none" (plate root fixed at (xc, yc))
    # cylinder
    xc: float = 0.2
    yc: float = 0.2
    R: float = 0.05
    # fluid
    U_mean: float = 1.0              # mean inflow velocity [m/s]
    nu: float = 1e-3                 # kinematic viscosity [m^2/s]
    rho_f_SI: float = 1000.0         # used only to report forces in N/m
    # inflow: profile x ramp(t) x (1 + K sin(2 pi f t)), f = St_f U_mean / D
    inflow: str = "parabolic"        # "parabolic" (mean U_mean) or "uniform" (U_mean)
    ramp_time: float = 2.0           # Turek-Hron start-up ramp; 0 = impulsive
    K: float = 0.0                   # pulsatile amplitude (Kundu et al. 2017)
    St_f: float = 0.0                # pulsatile Strouhal number f D / U_mean
    # plate
    plate: str = "elastic"           # "elastic", "rigid" or "none" (cylinder only)
    L_plate: float = 0.35
    h: float = 0.02
    rho_s: float = 10.0              # solid / fluid density ratio
    E: float = 1.4e3                 # Young's modulus / rho_f [m^2/s^2]
    nu_s: float = 0.4                # Poisson ratio (plane strain)
    EI: float = 0.0                  # >0: bending stiffness per unit depth (overrides E, h, nu_s)
    EA: float = 0.0                  # >0: axial stiffness per unit depth (overrides E, h, nu_s)
    mu_l: float = 0.0                # >0: plate mass per unit length (overrides rho_s * h)
    root: str = "clamped"            # leading edge: "clamped" (position and slope) or "pinned"
    theta0: float = 0.0              # initial plate angle to the x axis [rad]
    g_x: float = 0.0                 # streamwise gravity acting on the plate mass [m/s^2]
    thick: bool = True               # markers on the h-thick outline (False: centre line)
    enclosed: str = "auto"           # "implicit" (rho_s > 1), "mask", "none"; "auto" chooses
    moment: bool = True              # transfer marker-force moments to the beam
    retract: float = 0.0             # move surface markers inward by retract*dx (Breugem 2012)
    tip_spacing: float = 1.25        # tip-face marker spacing in units of dx (>= 1 avoids an
                                     # over-constrained, slowly drifting feedback at the tip)
    # numerics
    cfl: float = 0.3
    ca: float = 1.0                  # feedback gain coefficients (dimensionless)
    cb: float = 1.5
    # run control
    T_end: float = 15.0
    sample_every: int = 5            # time-history sampling interval [steps]
    field_dt: float = 0.0            # >0: store velocity and pressure fields every field_dt [s]
    field_from: float = 0.0          # ... starting at this time
    progress_every: int = 2000       # 0: silent

    def resolved_enclosed(self) -> str:
        if self.enclosed != "auto":
            return self.enclosed
        if self.rho_s > 1.5:
            return "implicit"
        return "mask" if self.K > 0 or self.U_mean > 0.5 else "none"


# --------------------------------------------------------------------------------------
# immersed-boundary kernels
# --------------------------------------------------------------------------------------
def _phi(r):
    """Roma et al. (1999) 3-point regularised delta function."""
    r = np.abs(r)
    out = np.zeros_like(r)
    a = r <= 0.5
    b = (r > 0.5) & (r <= 1.5)
    out[a] = (1 + np.sqrt(1 - 3 * r[a] ** 2)) / 3
    out[b] = (5 - 3 * r[b] - np.sqrt(np.maximum(0, 1 - 3 * (1 - r[b]) ** 2))) / 6
    return out


def _stencil(gi, gj):
    off = np.array([-1, 0, 1])
    I = np.rint(gi)[:, None].astype(int) + off
    J = np.rint(gj)[:, None].astype(int) + off
    return I, J, _phi(gi[:, None] - I), _phi(gj[:, None] - J)


def _interp(arr, st):
    I, J, wi, wj = st
    return np.einsum("na,nb,nab->n", wi, wj, arr[I[:, :, None], J[:, None, :]])


class DivergenceError(RuntimeError):
    pass


# --------------------------------------------------------------------------------------
# simulation
# --------------------------------------------------------------------------------------
class Simulation:
    def __init__(self, cfg: Config):
        self.cfg = c = cfg
        # ---- grid
        self.nx = int(round(c.Lx / c.Ly * c.ny))
        self.dx, self.dy = c.Lx / self.nx, c.Ly / c.ny
        dx, dy, nx, ny = self.dx, self.dy, self.nx, c.ny
        self.dt = min(c.cfl * dx / (1.5 * c.U_mean * (1 + c.K)), 0.1 * dx * dx / c.nu)
        self.n_steps = int(round(c.T_end / self.dt))
        self.xu = np.arange(nx + 1) * dx
        self.yu = (np.arange(ny + 2) - 0.5) * dy
        self.xv = (np.arange(nx + 2) - 0.5) * dx
        self.yv = np.arange(ny + 1) * dy
        XU, YU = np.meshgrid(self.xu, self.yu, indexing="ij")
        XV, YV = np.meshgrid(self.xv, self.yv, indexing="ij")
        cyl = c.body == "cylinder"
        self.solid_u = ((XU - c.xc) ** 2 + (YU - c.yc) ** 2 <= c.R ** 2) & cyl
        self.solid_v = ((XV - c.xc) ** 2 + (YV - c.yc) ** 2 <= c.R ** 2) & cyl
        self.xp = (np.arange(nx) + 0.5) * dx
        self.yp = (np.arange(ny) + 0.5) * dy
        XP, YP = np.meshgrid(self.xp, self.yp, indexing="ij")
        self.solid_p = ((XP - c.xc) ** 2 + (YP - c.yc) ** 2 <= c.R ** 2) & cyl
        y_in = self.yu[1:-1]
        if c.domain == "box":
            self.U_in = np.zeros_like(y_in)
        elif c.inflow == "uniform":
            self.U_in = np.full_like(y_in, c.U_mean)
        else:
            self.U_in = 6.0 * c.U_mean * y_in * (c.Ly - y_in) / c.Ly ** 2
        self.Q_in = self.U_in.sum() * dy
        self.u = np.zeros((nx + 1, ny + 2))
        self.v = np.zeros((nx + 2, ny + 1))
        if c.domain == "channel" and c.inflow == "uniform":
            self.u[:, 1:-1] = self.U_in * self.inflow_factor(0.0)
            self.u[self.solid_u] = 0.0
        kx, ky = np.arange(nx), np.arange(ny)
        self.lam = ((2 * np.cos(np.pi * kx / nx) - 2) / dx ** 2)[:, None] + \
                   ((2 * np.cos(np.pi * ky / ny) - 2) / dy ** 2)[None, :]
        self.lam[0, 0] = 1.0
        self.rhs_old = None
        # ---- plate
        self.has_plate = c.plate in ("elastic", "rigid")
        self.rigid = c.plate == "rigid"
        self.enclosed = c.resolved_enclosed()
        if self.has_plate:
            self._init_plate()

    # ---------------------------------------------------------------- plate set-up
    def _init_plate(self):
        c, dx, dy, dt = self.cfg, self.dx, self.dy, self.dt
        if c.body == "cylinder":
            self.x_root = c.xc + np.sqrt(c.R ** 2 - (c.h / 2) ** 2)
        else:
            self.x_root = c.xc
        self.y_root = c.yc
        self.n_fixed = 2 if c.root == "clamped" else 1
        self.EI = c.EI if c.EI > 0 else c.E * c.h ** 3 / (12 * (1 - c.nu_s ** 2))
        self.EA = c.EA if c.EA > 0 else c.E * c.h / (1 - c.nu_s ** 2)
        mu_l = c.mu_l if c.mu_l > 0 else c.rho_s * c.h
        self.Ns = Ns = int(np.ceil(c.L_plate / (0.8 * dx))) + 1
        self.ds = ds = c.L_plate / (Ns - 1)
        s_ = ds * np.arange(Ns)
        self.X = np.stack([self.x_root + s_ * np.cos(c.theta0), self.y_root + s_ * np.sin(c.theta0)], axis=1)
        self.Vs = np.zeros_like(self.X)
        self.m_pt = np.full(Ns, mu_l * ds)
        self.m_pt[[0, -1]] *= 0.5
        self.m_int = self.m_pt * c.h / mu_l                   # enclosed fluid per node (rho_f h ds)
        dts_max = 0.25 * min(ds ** 2 * np.sqrt(mu_l / self.EI), ds * np.sqrt(mu_l / self.EA))
        self.n_sub = int(np.ceil(dt / dts_max))
        self.dts = dt / self.n_sub
        self.alpha = c.ca * dx * dy / (dt ** 2 * ds)
        self.beta = c.cb * dx * dy / (dt * ds)
        self.m_tip = max(1, int(np.ceil((c.h / 2) / (c.tip_spacing * dx))))
        P0, self.own, self.LM = self.markers(self.X)
        self.I_int = np.zeros_like(P0)
        if self.enclosed == "implicit" and c.rho_s <= 1.0 and c.thick and not self.rigid:
            raise ValueError("enclosed='implicit' needs rho_s > 1; use 'mask' or 'none'")

    def markers(self, X):
        """Lagrangian markers on the top/bottom surfaces (X +- h/2 n) and the tip face.
        Returns positions (M,2), owning beam node (M,), marker length (M,)."""
        c, Ns, ds = self.cfg, self.Ns, self.ds
        if not c.thick:
            return X, np.arange(Ns), np.full(Ns, ds)
        tv = np.gradient(X, axis=0)
        tv /= np.linalg.norm(tv, axis=1)[:, None]
        nv = np.stack([-tv[:, 1], tv[:, 0]], axis=1)
        k = np.arange(-(self.m_tip - 1), self.m_tip) / self.m_tip
        hm = 0.5 * c.h - c.retract * self.dx            # half thickness seen by the markers
        tip = X[-1] - c.retract * self.dx * tv[-1]
        P = np.vstack([X + hm * nv, X - hm * nv, tip + hm * k[:, None] * nv[-1]])
        own = np.concatenate([np.arange(Ns), np.arange(Ns), np.full(len(k), Ns - 1)])
        L = np.concatenate([np.full(Ns, ds), np.full(Ns, ds), np.full(len(k), 0.5 * c.h / self.m_tip)])
        L[[0, Ns - 1, Ns, 2 * Ns - 1]] *= 0.5
        return P, own, L

    def _stencils(self, P):
        dx, dy = self.dx, self.dy
        return (_stencil(P[:, 0] / dx, P[:, 1] / dy + 0.5), _stencil(P[:, 0] / dx + 0.5, P[:, 1] / dy))

    def _spread(self, arr, st, F, Lw):
        I, J, wi, wj = st
        w = wi[:, :, None] * wj[:, None, :] * (F * Lw / (self.dx * self.dy))[:, None, None]
        np.add.at(arr, (np.broadcast_to(I[:, :, None], w.shape), np.broadcast_to(J[:, None, :], w.shape)), w)

    def elastic_force(self, X):
        """energy-consistent discrete stretching and bending forces on the beam nodes"""
        ds = self.ds
        seg = X[1:] - X[:-1]
        l = np.linalg.norm(seg, axis=1)
        t = (self.EA * (l / ds - 1))[:, None] * seg / l[:, None]
        F = np.zeros_like(X)
        F[:-1] += t
        F[1:] -= t
        k = (X[2:] - 2 * X[1:-1] + X[:-2]) / ds ** 2
        cb = self.EI / ds * k
        F[2:] -= cb
        F[1:-1] += 2 * cb
        F[:-2] -= cb
        return F

    def moment_forces(self, X, Fk):
        """couples r x F of marker forces acting off the centre line -> zero-net-force node pairs"""
        Ns, ds = self.Ns, self.ds
        PM, _, _ = self.markers(X)
        r = PM - X[self.own]
        Mk = r[:, 0] * Fk[:, 1] - r[:, 1] * Fk[:, 0]
        M = np.zeros(Ns)
        np.add.at(M, self.own, Mk)
        tv = np.gradient(X, axis=0)
        tv /= np.linalg.norm(tv, axis=1)[:, None]
        nv = np.stack([-tv[:, 1], tv[:, 0]], 1)
        F = np.zeros_like(X)
        f = (M[1:-1] / (2 * ds))[:, None] * nv[1:-1]
        F[2:] += f
        F[:-2] -= f
        fe = (M[-1] / ds) * nv[-1]
        F[-1] += fe
        F[-2] -= fe
        return F

    def interior_faces(self, X, Vs):
        """staggered faces inside the plate outline and their target velocity (enclosed='mask')"""
        c, dx = self.cfg, self.dx
        out = []
        tv = np.gradient(X, axis=0)
        tv /= np.linalg.norm(tv, axis=1)[:, None]
        for comp, (gx, gy) in enumerate(((self.xu, self.yu), (self.xv, self.yv))):
            x0, x1 = X[:, 0].min() - c.h, X[:, 0].max() + c.h
            y0, y1 = X[:, 1].min() - c.h, X[:, 1].max() + c.h
            ia = np.where((gx >= x0) & (gx <= x1))[0]
            ja = np.where((gy >= y0) & (gy <= y1))[0]
            GX, GY = np.meshgrid(gx[ia], gy[ja], indexing="ij")
            pts = np.stack([GX.ravel(), GY.ravel()], 1)
            k = ((pts[:, None, :] - X[None, :, :]) ** 2).sum(-1).argmin(1)
            rel = pts - X[k]
            dn = np.abs(-rel[:, 0] * tv[k, 1] + rel[:, 1] * tv[k, 0])
            dt_ = (rel * tv[k]).sum(1)
            inside = (dn < c.h / 2 - 0.5 * dx) & ~((k == self.Ns - 1) & (dt_ > 0)) & ~((k == 0) & (dt_ < 0))
            II, JJ = np.meshgrid(ia, ja, indexing="ij")
            out.append((II.ravel()[inside], JJ.ravel()[inside], Vs[k[inside], comp]))
        return out

    def struct_advance(self, Uf):
        """sub-cycle the beam; feedback force uses the current node velocity in every sub-step.
        Returns the time-averaged marker force (force per length on the plate)."""
        c = self.cfg
        X, Vs, I_int = self.X, self.Vs, self.I_int
        nf = self.n_fixed
        Xfix = X[:nf].copy()
        Fsum = np.zeros_like(Uf)
        implicit = c.thick and self.enclosed == "implicit"
        mass = (self.m_pt - self.m_int) if implicit else self.m_pt
        for _ in range(self.n_sub):
            slip = Uf - Vs[self.own]
            I_int = I_int + slip * self.dts
            Fm = self.alpha * I_int + self.beta * slip
            if not c.thick:
                Fm[:nf] = 0.0
            Fsum += Fm
            if self.rigid:
                continue
            Fn = np.zeros_like(X)
            np.add.at(Fn, self.own, Fm * self.LM[:, None])
            if c.thick and c.moment:
                Fn += self.moment_forces(X, Fm * self.LM[:, None])
            if c.g_x:
                Fn[:, 0] += mass * c.g_x
            Vs = Vs + self.dts * (self.elastic_force(X) + Fn) / mass[:, None]
            Vs[:nf] = 0.0
            X = X + self.dts * Vs
            X[:nf] = Xfix
        self.X, self.Vs, self.I_int = X, Vs, I_int
        return Fsum / self.n_sub

    # ---------------------------------------------------------------- fluid
    def inflow_factor(self, t):
        c = self.cfg
        rp = 0.5 * (1 - np.cos(np.pi * t / c.ramp_time)) if (c.ramp_time > 0 and t < c.ramp_time) else 1.0
        if c.K > 0:
            f = c.St_f * c.U_mean / (2 * c.R)
            rp *= 1.0 + c.K * np.sin(2 * np.pi * f * t)
        return rp

    def apply_bc(self, t):
        u, v, dt, dx, dy = self.u, self.v, self.dt, self.dx, self.dy
        if self.cfg.domain == "box":                  # closed box, free-slip walls
            u[0, :] = 0.0
            u[-1, :] = 0.0
            v[:, 0] = 0.0
            v[:, -1] = 0.0
            u[:, 0] = u[:, 1]
            u[:, -1] = u[:, -2]
            v[0, :] = v[1, :]
            v[-1, :] = v[-2, :]
            return
        fac = self.inflow_factor(t)
        u[0, 1:-1] = self.U_in * fac
        v[0, :] = -v[1, :]
        u[-1, 1:-1] -= dt * self.cfg.U_mean * (u[-1, 1:-1] - u[-2, 1:-1]) / dx
        Q_out = u[-1, 1:-1].sum() * dy
        if abs(Q_out) > 1e-12:
            u[-1, 1:-1] *= self.Q_in * fac / Q_out
        v[-1, :] = v[-2, :]
        sgn = -1.0 if self.cfg.walls == "noslip" else 1.0
        u[:, 0] = sgn * u[:, 1]
        u[:, -1] = sgn * u[:, -2]
        v[:, 0] = 0.0
        v[:, -1] = 0.0

    def fluid_step(self, fu, fv, interior=None):
        u, v, dx, dy, dt, nu = self.u, self.v, self.dx, self.dy, self.dt, self.cfg.nu
        F, G = u.copy(), v.copy()
        uc, ue, uw, un, us = u[1:-1, 1:-1], u[2:, 1:-1], u[:-2, 1:-1], u[1:-1, 2:], u[1:-1, :-2]
        vne = 0.5 * (v[1:-2, 1:] + v[2:-1, 1:])
        vse = 0.5 * (v[1:-2, :-1] + v[2:-1, :-1])
        du2dx = (((uc + ue) / 2) ** 2 - ((uw + uc) / 2) ** 2) / dx
        duvdy = (vne * (uc + un) / 2 - vse * (us + uc) / 2) / dy
        RU = nu * ((ue - 2 * uc + uw) / dx ** 2 + (un - 2 * uc + us) / dy ** 2) - du2dx - duvdy
        vc, ve, vw, vn, vs = v[1:-1, 1:-1], v[2:, 1:-1], v[:-2, 1:-1], v[1:-1, 2:], v[1:-1, :-2]
        une = 0.5 * (u[1:, 1:-2] + u[1:, 2:-1])
        unw = 0.5 * (u[:-1, 1:-2] + u[:-1, 2:-1])
        dv2dy = (((vc + vn) / 2) ** 2 - ((vs + vc) / 2) ** 2) / dy
        duvdx = (une * (vc + ve) / 2 - unw * (vw + vc) / 2) / dx
        RV = nu * ((ve - 2 * vc + vw) / dx ** 2 + (vn - 2 * vc + vs) / dy ** 2) - duvdx - dv2dy
        if self.rhs_old is None:                      # first step: explicit Euler
            EU, EV = RU, RV
        else:                                         # 2nd-order Adams-Bashforth
            EU, EV = 1.5 * RU - 0.5 * self.rhs_old[0], 1.5 * RV - 0.5 * self.rhs_old[1]
        self.rhs_old = (RU, RV)
        F[1:-1, 1:-1] = uc + dt * (EU + fu[1:-1, 1:-1])
        G[1:-1, 1:-1] = vc + dt * (EV + fv[1:-1, 1:-1])
        Fcx = F[self.solid_u].sum() * dx * dy / dt
        Fcy = G[self.solid_v].sum() * dx * dy / dt
        F[self.solid_u] = 0.0
        G[self.solid_v] = 0.0
        if interior is not None:
            (iu, ju, tu), (iv, jv, tvv) = interior
            F[iu, ju] = tu
            G[iv, jv] = tvv
        div = (F[1:, 1:-1] - F[:-1, 1:-1]) / dx + (G[1:-1, 1:] - G[1:-1, :-1]) / dy
        ph = dctn(div / dt, type=2, norm="ortho") / self.lam
        ph[0, 0] = 0.0
        p = idctn(ph, type=2, norm="ortho")
        F[1:-1, 1:-1] -= dt * (p[1:, :] - p[:-1, :]) / dx
        G[1:-1, 1:-1] -= dt * (p[:, 1:] - p[:, :-1]) / dy
        self.u, self.v, self.p = F, G, p
        return Fcx, Fcy

    def cell_velocity(self):
        u, v = self.u, self.v
        return 0.5 * (u[:-1, 1:-1] + u[1:, 1:-1]), 0.5 * (v[1:-1, :-1] + v[1:-1, 1:])

    # ---------------------------------------------------------------- driver
    def run(self, log=print):
        c = self.cfg
        hist, fields, field_t, plates, pfields = [], [], [], [], []
        next_field = c.field_from
        t, t0 = 0.0, time.time()
        if log and c.progress_every:
            msg = f"IBFlex2D: grid {self.nx}x{c.ny}, dt={self.dt:.3e}, steps={self.n_steps}"
            if self.has_plate:
                msg += (f"; plate '{c.plate}', {self.Ns} nodes, {len(self.LM)} markers, "
                        f"enclosed='{self.enclosed}', {self.n_sub} sub-steps")
            log(msg)
        for n in range(1, self.n_steps + 1):
            self.apply_bc(t)
            fu = np.zeros_like(self.u)
            fv = np.zeros_like(self.v)
            Fb = np.zeros(2)
            interior = None
            if self.has_plate:
                PM, _, _ = self.markers(self.X)
                st_u, st_v = self._stencils(PM)
                Uf = np.stack([_interp(self.u, st_u), _interp(self.v, st_v)], axis=1)
                V_old = self.Vs
                Ffl = self.struct_advance(Uf)
                self._spread(fu, st_u, -Ffl[:, 0], self.LM)
                self._spread(fv, st_v, -Ffl[:, 1], self.LM)
                Fb = (Ffl * self.LM[:, None]).sum(axis=0)
                if c.thick and self.enclosed == "implicit":
                    Fb = Fb + (self.m_int[:, None] * (self.Vs - V_old) / self.dt).sum(axis=0)
                if c.thick and self.enclosed == "mask":
                    interior = self.interior_faces(self.X, self.Vs)
            Fcx, Fcy = self.fluid_step(fu, fv, interior)
            t += self.dt
            if not np.isfinite(self.u).all() or np.abs(self.u).max() > 10 * c.U_mean * (1 + c.K) + 10:
                raise DivergenceError(f"diverged at t = {t:.3f}")
            if n % c.sample_every == 0:
                tip = self.X[-1] if self.has_plate else (np.nan, np.nan)
                hist.append((t, tip[0], tip[1], Fcx + Fb[0], Fcy + Fb[1], Fcx, Fcy, self.inflow_factor(t)))
            if c.field_dt > 0 and t >= next_field:
                ucc, vcc = self.cell_velocity()
                fields.append(np.stack([ucc, vcc]).astype(np.float16))
                pfields.append(self.p.astype(np.float32))     # kinematic pressure p/rho_f at cell centres
                field_t.append(t)
                plates.append(self.X.astype(np.float32).copy() if self.has_plate else None)
                next_field += c.field_dt
            if log and c.progress_every and n % c.progress_every == 0:
                tip_y = f"  tip y={self.X[-1, 1]:+.4f}" if self.has_plate else ""
                log(f"  t={t:6.2f}{tip_y}  wall {time.time() - t0:.0f} s")
        self.history = np.array(hist)
        self.fields = (np.array(field_t), fields, plates)
        self.pressure_fields = pfields
        self.wall_time = time.time() - t0
        return self.history

    def metadata(self):
        d = dict(config=asdict(self.cfg), nx=self.nx, dx=self.dx, dt=self.dt, n_steps=self.n_steps,
                 enclosed=self.enclosed, wall_time_s=getattr(self, "wall_time", None))
        if self.has_plate:
            d.update(Ns=self.Ns, n_markers=len(self.LM), n_sub=self.n_sub,
                     x_tip0=float(self.x_root + self.cfg.L_plate), EI=self.EI, EA=self.EA)
        return d


HISTORY_COLUMNS = ["t", "tip_x", "tip_y", "Fx", "Fy", "Fx_cyl", "Fy_cyl", "inflow_factor"]

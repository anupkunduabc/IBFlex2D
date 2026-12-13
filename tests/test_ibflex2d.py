"""Unit tests for IBFlex2D (run with:  python -m pytest -q)."""
import numpy as np
import pytest

from ibflex2d import Config, Simulation
from ibflex2d.solver import _phi, _stencil, _interp


def test_delta_partition_of_unity_and_first_moment():
    r0 = np.random.default_rng(0).uniform(10, 20, 200)
    I, J, wi, wj = _stencil(r0, r0)
    assert np.allclose(wi.sum(1), 1.0, atol=1e-12)
    assert np.allclose((wi * (r0[:, None] - I)).sum(1), 0.0, atol=1e-12)


def test_interpolation_exact_for_linear_field():
    sim = Simulation(Config(ny=32, plate="none", T_end=0.01, progress_every=0))
    a, b = 0.7, -1.3
    sim.u = a * sim.xu[:, None] + b * sim.yu[None, :]
    P = np.array([[0.53, 0.17], [1.21, 0.31], [0.9, 0.2]])
    st_u, _ = sim._stencils(P)
    assert np.allclose(_interp(sim.u, st_u), a * P[:, 0] + b * P[:, 1], atol=1e-12)


def test_projection_is_divergence_free():
    sim = Simulation(Config(ny=32, plate="none", T_end=0.05, progress_every=0))
    sim.run(log=None)
    u, v, dx, dy = sim.u, sim.v, sim.dx, sim.dy
    div = (u[1:, 1:-1] - u[:-1, 1:-1]) / dx + (v[1:-1, 1:] - v[1:-1, :-1]) / dy
    assert np.abs(div).max() < 1e-8


def test_cantilever_tip_load_matches_euler_bernoulli():
    """static tip deflection P L^3 / (3 EI) of the discrete beam (Newton solve), at the
    resolution used in the paper (ny = 128, 138 nodes; error 1.1 %)"""
    sim = Simulation(Config(ny=128, plate="elastic", T_end=0.01, progress_every=0))
    L, EI, Ns = sim.cfg.L_plate, sim.EI, sim.Ns
    P = 1e-3 * 3 * EI / L ** 3 * 0.01            # small load: deflection ~ 0.01 % of L (linear regime)
    X = sim.X.copy()
    free = np.arange(2 * 2, 2 * Ns)              # nodes 0 and 1 clamped
    load = np.zeros_like(X); load[-1, 1] = P
    for _ in range(5):
        r = (sim.elastic_force(X) + load).ravel()[free]
        Jm = np.zeros((free.size, free.size)); eps = 1e-9
        for j, k in enumerate(free):
            Xp = X.copy().ravel(); Xp[k] += eps
            Jm[:, j] = ((sim.elastic_force(Xp.reshape(X.shape)) + load).ravel()[free] - r) / eps
        dXf = np.linalg.solve(Jm, -r)
        Xr = X.ravel(); Xr[free] += dXf; X = Xr.reshape(X.shape)
    # discrete clamp: slope is fixed between nodes 0 and 1, so the effective length is L
    delta = X[-1, 1] - sim.cfg.yc
    assert delta == pytest.approx(P * L ** 3 / (3 * EI), rel=0.015)


def test_short_fsi_run_is_stable_and_symmetric_start():
    sim = Simulation(Config(ny=64, plate="elastic", T_end=0.3, progress_every=0))
    H = sim.run(log=None)
    assert np.isfinite(H).all()
    assert abs(H[-1, 2] - sim.cfg.yc) < 1e-3     # plate still near the centre line during start-up


def test_taylor_green_vortex_is_second_order():
    """fluid solver alone: decaying Taylor-Green vortex in a free-slip box"""
    import os, sys
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "validation"))
    from verify_taylor_green import taylor_green_error
    e = [taylor_green_error(n)[0] for n in (16, 32, 64)]
    orders = np.log2(np.array(e[:-1]) / np.array(e[1:]))
    assert (orders > 1.9).all(), orders


def test_free_flag_pinned_root_and_gravity():
    """flag without cylinder: root node fixed, rest free; gravity stretches it downstream"""
    from ibflex2d import CASES
    kw = dict(CASES["FLAG-H07"])
    kw.update(ny=96, T_end=0.2, progress_every=0)
    sim = Simulation(Config(**kw))
    X0 = sim.X.copy()
    H = sim.run(log=None)
    assert np.isfinite(H).all()
    assert np.allclose(sim.X[0], X0[0])                       # pinned: position fixed
    assert not np.allclose(sim.X[1], X0[1])                   # ... but free to rotate
    assert not sim.solid_u.any()                              # no cylinder

"""Statistics of time histories (Turek-Hron convention) and simple plots."""
import numpy as np


def periodic_stats(t, y):
    """mean = (max+min)/2, amplitude = (max-min)/2, frequency from upward mean crossings."""
    z = y - y.mean()
    up = np.where((z[:-1] < 0) & (z[1:] >= 0))[0]
    tc = t[up] - z[up] * (t[up + 1] - t[up]) / (z[up + 1] - z[up])    # interpolated crossings
    f = 1.0 / np.mean(np.diff(tc)) if len(tc) > 2 else float("nan")
    return dict(mean=float((y.max() + y.min()) / 2), amp=float((y.max() - y.min()) / 2),
                f=float(f), time_mean=float(y.mean()), rms=float(np.sqrt(np.mean(z ** 2))))


def lowpass(t, y, fc):
    """4th-order Butterworth low-pass (zero phase); used only for the optional 'filtered' statistics."""
    from scipy.signal import butter, filtfilt
    dt = np.median(np.diff(t))
    b, a = butter(4, fc / (0.5 / dt))
    return filtfilt(b, a, y)


def summarize(sim, window, filter_hz=None):
    """statistics over the last `window` seconds of a finished Simulation."""
    c, H = sim.cfg, sim.history
    t = H[:, 0]
    m = t > t[-1] - window
    D = 2 * c.R if c.body == "cylinder" else c.L_plate    # length scale of Cd, Cl, St, Ytip
    out = dict(window=window, length_scale=D)
    F = c.rho_f_SI
    out["drag"] = periodic_stats(t[m], F * H[m, 3])
    out["lift"] = periodic_stats(t[m], F * H[m, 4])
    out["Cd"] = periodic_stats(t[m], 2 * H[m, 3] / (c.U_mean ** 2 * D))
    out["Cl"] = periodic_stats(t[m], 2 * H[m, 4] / (c.U_mean ** 2 * D))
    out["Cd_max"] = float((2 * H[m, 3] / (c.U_mean ** 2 * D)).max())
    out["Cl_max"] = float((2 * H[m, 4] / (c.U_mean ** 2 * D)).max())
    out["St"] = out["Cl"]["f"] * D / c.U_mean
    if sim.has_plate:
        x0 = sim.x_root + c.L_plate
        ux, uy = H[m, 1] - x0, H[m, 2] - sim.y_root
        out["ux"] = periodic_stats(t[m], ux)
        out["uy"] = periodic_stats(t[m], uy)
        out["Ytip_over_D"] = float(np.abs(uy).max() / D)
        out["Stp"] = out["uy"]["f"] * D / c.U_mean
    if filter_hz:
        out["filtered_hz"] = filter_hz
        out["drag_filtered"] = periodic_stats(t[m], F * lowpass(t, H[:, 3], filter_hz)[m])
        out["lift_filtered"] = periodic_stats(t[m], F * lowpass(t, H[:, 4], filter_hz)[m])
    return out

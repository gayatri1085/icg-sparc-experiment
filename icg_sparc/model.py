"""Appendix C of the manuscript. Units: kpc, km/s."""
from pathlib import Path

import numpy as np

COLUMNS = ("r", "v_obs", "err", "v_gas", "v_disk", "v_bul")
A0 = 1.2e-10 * 3.0857e19 / 1e6  # m s^-2 -> (km/s)^2 / kpc


def load_rotmod(path):
    """Read a SPARC *_rotmod.dat file (extra columns are ignored)."""
    data = np.loadtxt(Path(path), comments="#", usecols=range(6), ndmin=2)
    return dict(zip(COLUMNS, data.T))


def vbar_squared(g, ups_disk=0.5, ups_bul=0.7):
    # SPARC encodes inward forces as negative velocities, hence v*|v| for gas.
    # The manuscript writes V_gas^2; see README, "Choices".
    signed = lambda v: v * np.abs(v)
    return (signed(g["v_gas"]) + ups_disk * signed(g["v_disk"])
            + ups_bul * signed(g["v_bul"]))


def fisher_density(r, vb2):
    """I = (dln Sigma/dr)^2 with Sigma = Vbar^2/r; second-order differences."""
    if np.any(vb2 <= 0):
        raise ValueError("Vbar^2 must be positive to take its logarithm")
    return np.gradient(np.log(vb2 / r), r, edge_order=2) ** 2


def fit_alpha(x, y):
    """Unweighted least squares through the origin."""
    return float(np.dot(x, y) / np.dot(x, x))


def reduced_chi2(v_obs, v_pred, err, n_par):
    return float(np.sum(((v_obs - v_pred) / err) ** 2) / (len(v_obs) - n_par))


def mond_velocity(r, vb2):
    """MOND with the McGaugh et al. (2016) relation, fixed a0."""
    g_bar = vb2 / r
    g = g_bar / -np.expm1(-np.sqrt(g_bar / A0))
    return np.sqrt(g * r)


def fit_galaxy(g, threshold=4.0, ups_disk=0.5, ups_bul=0.7,
               clip=True, min_points=3):
    vb2 = vbar_squared(g, ups_disk, ups_bul)
    keep = (g["r"] > 0) & (vb2 > 0) & (g["err"] > 0)
    if keep.sum() < min_points:
        raise ValueError("too few usable points")
    r, v_obs, err, vb2 = g["r"][keep], g["v_obs"][keep], g["err"][keep], vb2[keep]

    info = fisher_density(r, vb2)
    x = info * r**2
    residual = v_obs**2 - vb2
    y = np.maximum(residual, 0.0) if clip else residual
    sel = y > threshold if clip else np.ones_like(y, dtype=bool)
    if sel.sum() < min_points or not np.any(x[sel]):
        raise ValueError("too few points to fit alpha")
    alpha = fit_alpha(x[sel], y[sel])

    # chi^2 uses every usable point, not only those used to fit alpha.
    v_icg2 = vb2 + alpha * x
    n_negative = int(np.sum(v_icg2 < 0))
    v_icg = np.sqrt(np.maximum(v_icg2, 0.0))
    varies = np.ptp(info) > 0 and np.ptp(residual) > 0
    return {
        "n": int(len(r)),
        "n_fit": int(sel.sum()),
        "n_dropped": int((~keep).sum()),
        "n_negative_v2": n_negative,
        "alpha": alpha,
        "chi2_baryon": reduced_chi2(v_obs, np.sqrt(vb2), err, 0),
        "chi2_icg": reduced_chi2(v_obs, v_icg, err, 1),
        "chi2_mond": reduced_chi2(v_obs, mond_velocity(r, vb2), err, 0),
        "r_fisher": float(np.corrcoef(info, residual)[0, 1]) if varies else float("nan"),
    }

"""Synthetic inputs only: these test the code, not the physics."""
import numpy as np
import pytest

from icg_sparc import model, run


def galaxy(alpha=500.0):
    r = np.linspace(1.0, 10.0, 200)
    vb2 = 1e4 * r**-1.0  # Sigma ~ r^-2, so I r^2 = 4
    zero = np.zeros_like(r)
    return {"r": r, "v_obs": np.sqrt(vb2 + 4 * alpha), "err": np.ones_like(r),
            "v_gas": np.sqrt(vb2), "v_disk": zero, "v_bul": zero}


def test_power_law_information_density():
    r = np.linspace(1, 10, 400)
    info = model.fisher_density(r, 1e4 / r)
    assert np.allclose(info * r**2, 4.0, rtol=2e-3)


def test_recovers_injected_alpha():
    res = model.fit_galaxy(galaxy(500.0))
    assert res["alpha"] == pytest.approx(500.0, rel=2e-3)
    assert res["chi2_icg"] < res["chi2_baryon"]


def test_clipped_fit_cannot_be_negative():
    g = galaxy()
    g["v_obs"] = g["v_obs"].copy()
    g["v_obs"][:150] = 1.0  # mostly below the baryonic prediction
    assert model.fit_galaxy(g)["alpha"] > 0


def test_unclipped_fit_can_be_negative():
    g = galaxy()
    g["v_obs"] = 0.5 * np.sqrt(model.vbar_squared(g))
    assert model.fit_galaxy(g, clip=False)["alpha"] < 0


def test_negative_gas_velocity_subtracts():
    g = galaxy()
    g["v_gas"] = -g["v_gas"]
    assert np.all(model.vbar_squared(g) < 0)


def test_end_to_end(tmp_path):
    g = galaxy()
    table = np.column_stack([g[c] for c in model.COLUMNS])
    np.savetxt(tmp_path / "SYNTH_rotmod.dat", table, header="synthetic")
    summary = run.run(tmp_path, tmp_path / "out")
    assert summary["n_galaxies"] == 1
    assert (tmp_path / "out" / "per_galaxy.csv").exists()

"""Checks of the observational-comparison code (skipped if the data are absent)."""

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "observations"
sys.path.insert(0, str(ROOT / "scripts"))

pytestmark = pytest.mark.skipif(not (DATA / "rxte_lmcx3" / "observations.csv").exists(),
                                reason="run scripts/fetch_observations.py first")


@pytest.fixture(scope="module")
def co():
    import compare_observations
    return compare_observations


def test_composite_slope_matches_published_value(co):
    # Vanden Berk et al. (2001) quote alpha_nu = -0.44 for the composite continuum
    lam, flam, _ = np.loadtxt(DATA / "vandenberk2001_composite.txt", unpack=True)
    med = [np.median(flam[(lam >= lo) & (lam <= hi)]) for lo, hi in co.VDB_WINDOWS]
    l1, l2 = [np.mean(w) for w in co.VDB_WINDOWS]
    alpha_nu = -(np.log(med[1] / med[0]) / np.log(l2 / l1) + 2)
    assert alpha_nu == pytest.approx(-0.44, abs=0.05)


def test_pca_response_is_summed_over_five_pcus(co):
    obsid, date = (DATA / "rxte_lmcx3" / "observations.csv").read_text().splitlines()[1].split(",")[:2]
    spec = co.load_pca(obsid, date)
    area = spec.resp.sum(axis=1)
    e = 0.5 * (spec.e_lo + spec.e_hi)
    assert 5500 < area[np.argmin(abs(e - 8.0))] < 7500     # ~1300 cm^2 per PCU
    assert spec.use.sum() > 30 and np.all(spec.ch_lo[spec.use] >= co.PCA_BAND[0])


@pytest.mark.parametrize("mass_msun", [None, 2.5])
def test_scaled_disk_template_matches_direct_calculation(co, mass_msun):
    # the rescaled template must equal a direct ring sum for any accretion rate and mass
    from accretion_disk import ThinDisk, constants as C
    e_lo = np.geomspace(2.0, 30.0, 41)[:-1]
    e_hi = np.geomspace(2.0, 30.0, 41)[1:]
    m = co.DiskModel(e_lo, e_hi, 7.0, 60.0, 50.0, n_sub=1)
    mdot = 2.3 * m.mdot0
    fast = m.disk_photons(mdot, mass_msun)
    mass = m.mass if mass_msun is None else mass_msun * C.M_sun
    d = ThinDisk(mass=mass, mdot=mdot, n_rings=1500, r_out=1e4 * C.G * mass / C.c ** 2)
    nu = m.E[:, 0] * C.keV / C.h
    F_nu = m.cos_i / m.D ** 2 * d._ring_sum(nu)
    direct = F_nu * C.keV / C.h / (m.E[:, 0] * C.keV) * m.dE[:, 0]
    np.testing.assert_allclose(fast, direct, rtol=2e-3)
    assert m.T_max_keV(mdot, mass_msun) == pytest.approx(d.T_max * C.k_B / C.keV, rel=1e-6)


def test_fit_recovers_mass_and_rate_from_synthetic_spectrum(co):
    # a noiseless spectrum made by the model is fitted back exactly
    obsid, date = (DATA / "rxte_lmcx3" / "observations.csv").read_text().splitlines()[1].split(",")[:2]
    spec = co.load_pca(obsid, date)
    m = co.DiskModel(spec.e_lo, spec.e_hi, 7.0, 69.0, 48.0)
    true_mdot, true_mass = 1.7 * m.mdot0, 3.0
    spec.rate = m.disk_photons(true_mdot, true_mass) @ spec.resp
    spec.rate_err = np.full_like(spec.rate, 0.01 * spec.rate.max())
    spec.use = spec.use & (spec.rate > 0)
    fit = co.fit_pca(spec, m, free_mass=True)
    assert fit["mass_msun"] == pytest.approx(true_mass, rel=1e-3)
    assert fit["luminosity"] == pytest.approx(true_mdot * co.C.c ** 2 / 12, rel=1e-3)
    assert fit["chi2"] < 1e-6

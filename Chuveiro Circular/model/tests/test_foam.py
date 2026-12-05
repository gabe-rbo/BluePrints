"""Testes de tensão superficial, jatos e espuma (pytest)."""
import math
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import foam as fm  # noqa: E402


def test_szyszkowski_zero_and_plateau():
    s0 = float(fm.sigma_w(25))
    assert fm.sigma_szyszkowski(0.0, fm.CAPB, 25) == pytest.approx(s0)
    a = fm.sigma_szyszkowski(fm.CAPB.cmc, fm.CAPB, 25)
    b = fm.sigma_szyszkowski(10 * fm.CAPB.cmc, fm.CAPB, 25)
    assert a == pytest.approx(b)


def test_capb_fit_consistency():
    """B_Sz = R T G_inf / gamma0 (Szyszkowski) deve reproduzir o 5,67e-2 da fonte."""
    B = fm.R * 298.15 * fm.CAPB.G_inf / 0.0728
    assert B == pytest.approx(0.0567, rel=0.01)
    s = fm.sigma_szyszkowski(fm.CAPB.cmc, fm.CAPB, 25)
    assert 0.033 < s < 0.040


def test_sles_parameter_reproduces_gamma_cmc():
    assert fm.sigma_szyszkowski(fm.SLES2.cmc, fm.SLES2, 25) == pytest.approx(0.034, rel=1e-6)


def test_rubingh_limits():
    c1, c2 = 3.0, 0.89
    assert fm.mixed_cmc(0.5, c1, c2, 0.0) == pytest.approx(1 / (0.5 / c1 + 0.5 / c2))
    assert fm.mixed_cmc(0.5, c1, c2, -3.0) < fm.mixed_cmc(0.5, c1, c2, 0.0)
    assert fm.mixed_cmc(1 - 1e-9, c1, c2, -3.0) == pytest.approx(c1, rel=1e-4)


def test_sigma_dyn_limits():
    b = fm.Blend()
    assert b.sigma_dyn(1000, 1e-9) == pytest.approx(float(fm.sigma_w(38)), rel=1e-3)
    assert b.sigma_dyn(1000, 1e3) == pytest.approx(b.sigma_eq(1000), rel=1e-6)
    ts = np.logspace(-4, 1, 20)
    s = [b.sigma_dyn(1000, t) for t in ts]
    assert np.all(np.diff(s) <= 0)


def test_sigma_eq_monotone_in_concentration():
    b = fm.Blend()
    s = [b.sigma_eq(c) for c in (50, 200, 500, 1000, 2000)]
    assert np.all(np.diff(s) < 0)


def test_rayleigh_drop_inviscid_limit():
    j = fm.Jet(1.0, 1e5)
    j.mu = 1e-12
    assert j.rayleigh_drop() / j.d == pytest.approx(1.89, abs=0.005)


def test_jet_scalings():
    a, b = fm.Jet(1.0, 1e5), fm.Jet(1.0, 4e5)
    assert b.v / a.v == pytest.approx(2.0)
    assert b.d / a.d == pytest.approx(1 / math.sqrt(2))
    assert b.We_g / a.We_g == pytest.approx(4 / math.sqrt(2))


def test_regime_never_atomization_for_microjets():
    for q in (0.5, 1.0, 1.5):
        for dp in (0.2e5, 1e5, 4e5):
            assert fm.Jet(q, dp).regime() != "atomizacao"


def test_lower_sigma_lengthens_rayleigh_breakup():
    """Regime capilar: t_b ~ sqrt(rho d^3/sigma) => sigma menor => jato intacto MAIS longo."""
    a = fm.Jet(1.0, 1e5)
    b = fm.Jet(1.0, 1e5, sigma=0.035)
    assert b.breakup_length()[0] > a.breakup_length()[0]


def test_splash_always_on_skin():
    for dp in (0.2e5, 1e5, 4e5):
        a = fm.assess(1000, 1.0, dp)
        assert a["splash_dry"] and a["wet_film"][0] > a["wet_film"][1]


def test_foam_probability_monotone_and_zero_without_soap():
    p = [fm.assess(c, 1.0, 1e5)["P_foam_skin"] for c in (1, 200, 1000, 3000)]
    assert np.all(np.diff(p) > 0)
    assert fm.p_bubble_survival(0.0) == 0.0


def test_inhaled_linear():
    assert fm.inhaled_surfactant(200, 2) == pytest.approx(2 * fm.inhaled_surfactant(100, 2))


def test_sauter_scaling():
    a = fm.sauter_pressure_swirl(3, 2e5, 0.07)
    b = fm.sauter_pressure_swirl(3, 8e5, 0.07)
    assert b / a == pytest.approx(0.5)

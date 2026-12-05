"""Correlacoes de propriedades contra IAPWS-95 (CoolProp), quando disponivel."""
import numpy as np
import pytest

import props as P

CP = pytest.importorskip("CoolProp.CoolProp")


@pytest.mark.parametrize("T", [5.0, 17.0, 25.0, 40.0, 55.0, 70.0])
def test_water_props_vs_iapws(T):
    TK = T + 273.15
    assert P.rho_w(T) == pytest.approx(CP.PropsSI("D", "T", TK, "P", 101325, "Water"), rel=2e-5)
    assert P.cp_w(T) == pytest.approx(CP.PropsSI("C", "T", TK, "P", 101325, "Water"), rel=1.5e-3)
    assert P.mu_w(T) == pytest.approx(CP.PropsSI("V", "T", TK, "P", 101325, "Water"), rel=1.5e-2)
    assert P.k_w(T) == pytest.approx(CP.PropsSI("L", "T", TK, "P", 101325, "Water"), rel=1.5e-2)
    assert P.psat_w(T) == pytest.approx(CP.PropsSI("P", "T", TK, "Q", 0, "Water"), rel=1e-3)
    hfg = CP.PropsSI("H", "T", TK, "Q", 1, "Water") - CP.PropsSI("H", "T", TK, "Q", 0, "Water")
    assert P.hfg_w(T) == pytest.approx(hfg, rel=2e-3)


def test_wet_bulb_limits():
    p = P.p_atm(850.0)
    assert P.wet_bulb(30.0, 1.0, p) == pytest.approx(30.0, abs=1e-6)
    tw = P.wet_bulb(22.0, 0.6, p)
    assert 15.0 < tw < 18.0

"""Testes do balanco termico."""
import math

import numpy as np
import pytest
from scipy.integrate import solve_ivp

import props as P
import thermal as TH
from hydraulics import LPM, PIPES


def test_power_constant_cp_limit():
    Pw = TH.power_heat(12.0, 17.0, 41.0)
    approx = float(P.rho_w(41.0)) * 12 * LPM * 4180.0 * 24.0
    assert Pw == pytest.approx(approx, rel=2e-3)


def test_mix_energy_conservation():
    Tc, Th, Tm = 17.0, 55.0, 41.0
    mf = TH.mix_fraction(Tc, Th, Tm)
    y = mf["y_mass"]
    lhs = y * TH.dh_water(0, Th) + (1 - y) * TH.dh_water(0, Tc)
    assert lhs == pytest.approx(TH.dh_water(0, Tm), rel=1e-10)  # tolerancia da quadratura
    # massa: rho_q Q_q + rho_f Q_f = rho_m Q_m
    assert (mf["x_hot_vol"] * float(P.rho_w(Th)) + mf["x_cold_vol"] * float(P.rho_w(Tc))
            == pytest.approx(float(P.rho_w(Tm)), rel=1e-12))


def test_line_exponential_matches_ode():
    spec, ins = PIPES["PEX20"], TH.Insulation()
    L, Q, Tin, Tinf = 20.0, 6.0, 55.0, 15.0
    r = TH.line_outlet_temperature(spec, ins, L, Q, Tin, Tinf)
    R = r["R"]["R_tot"]
    m = float(P.rho_w(0.5 * (Tin + r["T_out"]))) * Q * LPM
    cp = float(P.cp_w(0.5 * (Tin + r["T_out"])))
    sol = solve_ivp(lambda x, T: -(T - Tinf) / (m * cp * R), (0, L), [Tin], rtol=1e-12, atol=1e-12)
    assert r["T_out"] == pytest.approx(sol.y[0, -1], abs=1e-6)


def test_resistances_positive_and_insulation_helps():
    spec = PIPES["PEX20"]
    bare = TH.line_resistance(spec, None, 6.0, 55.0, 20.0)["R_tot"]
    ins = TH.line_resistance(spec, TH.Insulation(), 6.0, 55.0, 20.0)["R_tot"]
    assert ins > 2 * bare > 0


def test_warmup_bounds():
    w = TH.warmup(PIPES["PEX20"], 10.0, 12.0, 55.0, 20.0, t_ignition=0.0)
    V = PIPES["PEX20"].A * 10.0
    assert w["t_min_s"] == pytest.approx(V / (12 * LPM), rel=1e-12)
    assert w["t_max_s"] == pytest.approx(w["t_min_s"] * (1 + w["beta"]), rel=1e-12)


def test_droplet_no_driving_force():
    amb = TH.Ambient(T=40.0, RH=1.0)
    r = TH.droplet_flight(1e-3, 40.0, 10.0, 0.4, amb)
    assert abs(r["dT"]) < 1e-3


def test_small_droplet_tends_to_wet_bulb():
    amb = TH.Ambient(T=22.0, RH=0.6)
    r = TH.droplet_flight(50e-6, 41.0, 10.0, 0.5, amb)
    assert r["T_arrival"] == pytest.approx(r["T_wet_bulb"], abs=0.5)


def test_droplet_cooling_monotone_in_size():
    amb = TH.Ambient(T=22.0, RH=0.6)
    dts = [TH.droplet_flight(d, 41.0, 11.0, 0.35, amb)["dT"] for d in (0.5e-3, 1e-3, 2e-3)]
    assert dts[0] > dts[1] > dts[2] > 0


def test_gas_consumption_e27_nominal():
    """Na potencia nominal, o consumo calculado reproduz a ficha Rinnai E27 (3,18 kg/h GLP)."""
    import scenarios as S
    e27 = next(h for h in S.HEATERS if "E271" in h.name)
    g = TH.gas_per_bath(e27.P_util("GLP"), 3600.0, S.eta_pci("GLP"), TH.FUELS["GLP"])
    assert g["qty"] == pytest.approx(3.18, rel=1e-9)


def test_scenario_smoke_1p_micro():
    """Cenario base de ponta a ponta: converge, conserva massa e atende os alvos."""
    import scenarios as S
    r = S.design(S.Params())
    assert r["ok"]
    # com reguladores de vazao a vazao e imposta ate a deriva do regulador (drift 2 % sobre 0,2-6 bar)
    assert r["Q_micro_lpm"] == pytest.approx(r["Q_targets"][0], rel=2e-3)
    assert r["checks"]["mass_res"] < 1e-12
    assert r["uniform_micro"]["cv"] < 1e-2
    # balanco de energia (sem misturador, N1): o aquecedor leva TODA a vazao de T_fria ao ajuste
    p = S.Params()
    Ts = r["heater_setpoint_C"]
    P_chk = TH.power_heat(r["Q_all_lpm"], p.T_cold, Ts, T_vol=Ts)
    assert r["P_req_kW"] * 1e3 == pytest.approx(P_chk, rel=1e-9)
    # a perda na linha esta embutida: a agua chega ao box mais fria que o ajuste, e acima do exigido no bico
    assert Ts - r["T_box_C"] == pytest.approx(r["dT_line"], rel=1e-9)
    assert r["T_mix"] >= r["thermal"]["T_mix_nozzle"] and Ts <= 45.0

"""Testes do dosador mecânico (pytest).  Rodar:  cd model && python -m pytest -q tests/test_dosing.py"""
import math
import os
import sys
from dataclasses import replace

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import erfc

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import dosing as ds  # noqa: E402

D = ds.GroovedNeedleDoser()
L = ds.LMIN


# ------------------------------------------------------------- geometria da ranhura
def test_vgroove_small_depth_asymptote():
    """delta << R: área -> delta^2 tan(gamma/2) (triângulo); erro O(delta/R)."""
    for g in (60, 90):
        gam = math.radians(g)
        d = 1e-6
        assert ds.vgroove_area(d, 2e-3, gam) == pytest.approx(d * d * math.tan(gam / 2), rel=1e-3)


def test_vgroove_area_by_grid_integration():
    R, gam, d = 2e-3, math.radians(90), 0.7e-3
    n = 1500
    x = np.linspace(R - d, R, n)
    y = np.linspace(-1.2e-3, 1.2e-3, n)
    X, Y = np.meshgrid(x, y)
    inside = (X**2 + Y**2 <= R**2) & (np.abs(Y) <= (X - (R - d)) * math.tan(gam / 2))
    A_num = inside.mean() * (x[-1] - x[0]) * (y[-1] - y[0])
    assert ds.vgroove_area(d, R, gam) == pytest.approx(A_num, rel=5e-3)


def test_vgroove_monotone():
    a = ds.vgroove_area(np.linspace(1e-6, 1.5e-3, 50))
    assert np.all(np.diff(a) > 0)


def test_cone_is_not_linear_paraboloid_is():
    z = np.linspace(0, 0.6e-3 / math.sin(math.radians(10)), 11)   # abertura até s = 0,8 R_s
    A = ds.cone_annulus_area(z, 0.75e-3, math.radians(10))
    lin = A[-1] * z / z[-1]
    assert np.max(np.abs(A - lin)) / A[-1] > 0.05          # cone: não-linear
    r = ds.paraboloid_profile(z, 0.75e-3, 1e-6, z[-1])
    A_p = math.pi * (0.75e-3**2 - r**2)
    assert np.allclose(A_p, 1e-6 * z / z[-1], rtol=1e-9, atol=1e-15)


# ------------------------------------------------------------- Cd(Re): limites assintóticos
def test_cd_high_Re_limit():
    assert ds.cd_orifice(1e9) == pytest.approx(0.61, rel=1e-6)


def test_cd_low_Re_gives_laminar_law():
    """Re -> 0: Cd ~ Re/B  =>  q = Cd A V ∝ dP  (Poiseuille-like).  Inclinação log q vs log dP."""
    A, Dh, rho, mu = 1e-7, 1e-4, 1000.0, 1.0     # muito viscoso -> Re pequeno
    def q(dP):
        V = math.sqrt(2 * dP / rho)
        Re = Dh * V * rho / mu
        return float(ds.cd_orifice(Re)) * A * V
    s = math.log(q(2000) / q(1000)) / math.log(2)
    assert s == pytest.approx(1.0, abs=0.01)


def test_cd_high_Re_gives_orifice_law():
    A, Dh, rho, mu = 1e-7, 1e-3, 1000.0, 1e-6
    def q(dP):
        V = math.sqrt(2 * dP / rho)
        return float(ds.cd_orifice(Dh * V * rho / mu)) * A * V
    s = math.log(q(2000) / q(1000)) / math.log(2)
    assert s == pytest.approx(0.5, abs=0.005)


def test_re_min_for_error_is_consistent():
    Re = ds.re_min_for_error(0.05, 0.3)
    assert float(ds.cd_orifice(Re, 0.3)) / 0.61 == pytest.approx(0.95, rel=1e-9)


# ------------------------------------------------------------- venturi
def test_venturi_quadratic_and_design():
    v = ds.Venturi.design(7 * L, 10e3)
    assert v.dp(7 * L) == pytest.approx(10e3, rel=1e-9)
    assert v.dp(14 * L) / v.dp(7 * L) == pytest.approx(4.0, rel=1e-12)
    assert v.dp_perm(7 * L) == pytest.approx(1.5e3, rel=1e-9)
    assert v.Re_throat(3 * L) > 1e4                      # Cv constante (turbulento) na faixa


# ------------------------------------------------------------- proporcionalidade
def test_ideal_doser_exactly_proportional():
    """Sem crack, sem perda de linha, Cd constante (B0=0): c independe de Q (exato)."""
    d = replace(ds.DoserDesign(), p_crack=0.0, line_L=0.0, B0=0.0)
    Di = ds.GroovedNeedleDoser(d, n_profile=120)
    c = [Di.c_ppm_Lmin(34, q) for q in (2, 5, 7, 13, 30)]
    assert np.ptp(c) / np.mean(c) < 1e-7          # tolerância numérica do brentq


def test_real_doser_proportional_band():
    for th in (20, 34, 60):
        c = np.array([D.c_ppm_Lmin(th, q) for q in (5, 7, 10, 14, 20)])
        assert np.ptp(c) / c.mean() < 0.06


def test_linear_in_angle_at_reference():
    d = D.d
    th = np.linspace(d.theta_0 + 1, d.theta_max, 15)
    c = np.array([D.c_ppm_Lmin(t, d.Q_ref_Lmin) for t in th])
    lin = d.c_max_ppm * (th - d.theta_0) / (d.theta_max - d.theta_0)
    assert np.max(np.abs(c / lin - 1)) < 0.01


def test_off_and_pretravel_are_zero_and_flush_is_full():
    for th in (0.0, 4.0, 7.9):
        assert D.q(th, 7 * L) == 0.0
    assert D.q(-25.0, 7 * L) == pytest.approx(D.q(60.0, 7 * L), rel=1e-9)


def test_monotone_in_angle():
    c = [D.c_ppm_Lmin(t, 7) for t in np.linspace(8.5, 60, 30)]
    assert np.all(np.diff(c) > 0)


def test_no_flow_without_main_flow():
    assert D.q(40, 0.0) == 0.0


def test_dose_scales_with_phi():
    c1, c2 = D.c_ppm_Lmin(34, 7, phi=0.2), D.c_ppm_Lmin(34, 7, phi=0.3)
    assert c2 / c1 == pytest.approx(1.5, rel=0.02)


def test_temperature_insensitive_in_orifice_regime():
    c = [D.c_ppm_Lmin(34, 7, T_add=t) for t in (15, 25, 35)]
    assert np.ptp(c) / np.mean(c) < 0.02


def test_capillary_loses_proportionality():
    """(a)/(b) laminar: q ∝ dP ∝ Q^2  ⇒  c ∝ Q."""
    v = D.v
    mu = 1e-3
    c = [ds.capillary_q(v.dp(q * L), 0.3e-3, 0.05, mu) / (q * L) for q in (5, 10)]
    assert c[1] / c[0] == pytest.approx(2.0, rel=1e-9)


def test_venturi_open_reservoir_ill_conditioned():
    v = D.v
    Q = 7 * L
    a = 0.85 * v.dp(Q)
    K = 0.9 * a / Q**2
    assert ds.venturi_condition_number(K, v, Q) == pytest.approx(9.0, rel=1e-9)


def test_mass_conservation_mixing():
    q = D.q(34, 7 * L)
    c = D.c_ppm(34, 7 * L) * 1e-6
    assert c * (7 * L + q) == pytest.approx(D.d.phi * q, rel=1e-12)


def test_ball_check_crack_small():
    assert ds.ball_check_crack() < 100.0


# ------------------------------------------------------------- flush / dispersão
def test_taylor_turbulent_coefficient():
    U, d, nu = 1.0, 0.012, 0.7e-6
    Re = U * d / nu
    f = 0.316 * Re**-0.25
    assert ds.dispersion_coeff(U, d, nu) == pytest.approx(10.1 * d / 2 * U * math.sqrt(f / 8))


def test_flush_outlet_mass_balance():
    """∫ c_out Q dt ≈ c0 V (massa inicial sai toda); solução erfc tem erro O(Pe^-1)."""
    Ld, d, Q, nu = 1.0, 0.012, 7 * L, 0.7e-6
    A = math.pi * d * d / 4
    U = Q / A
    Dd = ds.dispersion_coeff(U, d, nu)
    c = lambda t: 0.5 * erfc((U * t - Ld) / (2 * math.sqrt(Dd * t))) if t > 0 else 1.0
    m, _ = quad(c, 0, 20 * Ld / U, limit=200)
    assert m * Q == pytest.approx(A * Ld, rel=0.02)


def test_flush_volume_limits():
    V, Dd = ds.plug_dispersion_flush_volume(2000, 1, 1.0, 0.012, 7 * L, 0.7e-6)
    Vline = math.pi * 0.012**2 / 4
    assert Vline < V < 2 * Vline                         # pouco acima de 1 volume (Pe alto)
    V2, _ = ds.plug_dispersion_flush_volume(2000, 1e-3, 1.0, 0.012, 7 * L, 0.7e-6)
    assert V2 > V                                        # alvo mais estrito => mais volume


def test_manifold_factor_by_discrete_simulation():
    N = 7
    x_last = 1 - 1 / (2 * N)
    xs = np.linspace(0, x_last, 200001)
    t = np.trapezoid(1 / (1 - xs), xs)
    assert t == pytest.approx(ds.manifold_washout_factor(N), rel=1e-4)


def test_flush_plan_reasonable():
    f = ds.flush_plan(2000, 1, 7)
    assert f["V_line_L"] < f["V_total_L"] < 6 * f["V_line_L"]
    assert f["t_s"] < 15


# ------------------------------------------------------------- CIP
def test_citric_pH_limits():
    assert ds.citric_pH(0.0) == pytest.approx(7.0, abs=0.01)
    assert 2.2 < ds.citric_pH(5.0) < 2.6
    assert ds.citric_pH(0.0, alk_mgL_CaCO3=20.0, pH0=7.2) == pytest.approx(7.2, abs=1e-6)
    assert ds.citric_pH(1e-3, 20.0) > 7.0                # 1 mg/L: muda < 0,2 pH


def test_citric_stoichiometry():
    assert ds.citric_capacity_caco3(2 * ds.CITRIC_M) == pytest.approx(3 * 100.09)


def test_cip_plan_mass_balance():
    p = ds.CIPPlan()
    r = p.run()
    assert r["m_citric_g"] == pytest.approx(r["V_solution_L"] * p.c_acid_gL)
    assert r["m_citric_per_bucket_g"] == pytest.approx(r["V_bucket_L"] * p.c_acid_gL)
    assert r["V_bucket_L"] >= max(p.zone_flows_Lmin) * p.t_contact_min


def test_manifold_plug_factor_is_exact_discrete_transit():
    """Frente pistonada num coletor de N bicos pontuais (1o a D/2): soma direta dos trechos."""
    for N in (2, 3, 7, 16):
        t = 0.5 / N + sum(1.0 / N / (1 - j / N) for j in range(1, N))   # (V/Q) unidades
        assert ds.manifold_plug_factor(N) == pytest.approx(t, rel=1e-12)
    # limite: H_{N-1} + 1/(2N) - ln N -> gamma; ln 2N - ln N = ln 2
    N = 200000
    assert ds.manifold_plug_factor(N) - math.log(N) == pytest.approx(0.5772156649, abs=1e-5)
    assert ds.manifold_washout_factor(N) - ds.manifold_plug_factor(N) == pytest.approx(math.log(2) - 0.5772156649, abs=1e-5)


def test_path_flush_uniform_tube_matches_erfc_solution():
    """Um tubo uniforme turbulento: a soma por trechos reproduz a solucao erfc fechada."""
    Q, d, Ltot, nu = 7 * L, 0.012, 1.2, 0.7e-6
    V_ref, _ = ds.plug_dispersion_flush_volume(2000, 1, Ltot, d, Q, nu)
    t, tp, s = ds.path_flush_time([(Ltot / 4, d, Q)] * 4, 2000, 1, nu)
    assert Q * t == pytest.approx(V_ref, rel=0.01)


def test_flush_plan_does_not_double_count_flow_decay():
    """A purga do coletor e a da frente pistonada com dispersao na vazao REAL; o volume do coletor
    fica entre o pistao exato (H_{N-1}+1/2N) e o pistao + 3 sigma."""
    f = ds.flush_plan(2000, 1, 7, ds.ZoneLine(L_stub=0.0))
    lz = ds.ZoneLine()
    Vm = lz.volumes()["manifold"] * 1e3
    assert f["V_manifold_L"] > Vm * ds.manifold_plug_factor(lz.N_nozzles) * 0.999
    assert f["V_manifold_L"] < 2 * Vm * ds.manifold_washout_factor(lz.N_nozzles)


def test_stub_models():
    """Trecho cego: rente (troca por recirculacao) da segundos; longo (difusao) da dias."""
    assert ds.stub_washout_time(2000, 1, 0.0, 0.2) == 0.0
    t = ds.stub_washout_time(2000, 1, 0.005, 0.185, 0.03)
    assert 0 < t < 10
    assert ds.stub_diffusion_time(2000, 1, 0.06) > 86400        # > 1 dia so por difusao
    # concentracao no jato do ultimo bico <= c_target no tempo devolvido
    k, c0, ct, Ls, U = 0.03, 2000, 1, 0.005, 0.185
    tt = ds.stub_washout_time(c0, ct, Ls, U, k)
    assert k * c0 * math.exp(-k * U * tt / Ls) == pytest.approx(ct, rel=1e-9)


def test_laminar_bound_exceeds_plug():
    assert ds.laminar_segment_extra(1.0, 2000, 1) == pytest.approx(0.5 * math.sqrt(2000) - 1.0)


# ------------------------------------------------------------- viscosidade
def test_viscosity_limits():
    assert ds.mu_additive(0.0, 25) == pytest.approx(float(ds.mu_w(25)))
    assert ds.mu_additive(1.0, 25) == pytest.approx(5.0, rel=1e-9)
    mus = [ds.mu_additive(p, 25) for p in np.linspace(0, 1, 21)]
    assert np.all(np.diff(mus) >= 0)
    assert ds.mu_additive(0.2, 15) > ds.mu_additive(0.2, 35)


# ------------------------------------------------------------- faixa válida / especificação
def test_valid_flow_range_contains_reference_and_respects_tol():
    r = ds.valid_flow_range(D, 13.0, 0.06, Q_hi=12.0, n=120)
    assert r[0] < 7 < r[1] and 2.5 < r[0] < 4.0
    for q in (r[0] + 0.05, 7.0, 11.9):
        for t in ds.detents(D.d):
            assert abs(ds.dose_error(D, t, q)) <= 0.06 + 1e-9


def test_mu_max_above_nominal_and_monotone_in_theta_min():
    m13, m18 = ds.mu_dilute_max(D, 13.0), ds.mu_dilute_max(D, 18.0)
    assert ds.mu_additive(0.2, 25) < m13 < m18


def test_inscribed_passage_monotone():
    ds_ = [ds.min_passage_inscribed_diameter(D, t) for t in ds.detents(D.d)]
    assert np.all(np.diff(ds_) > 0) and ds_[0] > 150e-6


def test_zone_pressure_law():
    assert ds.zone_pressure_from_flow(7 * 2**0.5) == pytest.approx(2e5)


def test_zone_dose_envelope_legacy_and_regulated():
    """Com p_ref = 1 bar (legado) reproduz 3,1-9,9 L/min; com a pressao real dos bicos
    (reguladores, 0,585 bar a 7 L/min) o limite superior sobe e a vazao regulada de 7 +- 15 % cabe."""
    leg = ds.zone_dose_envelope(D, 13.0, 0.06, 1.0e5, n=120)
    assert leg["q_valid"][1] == pytest.approx(7 * 2 ** 0.5, rel=1e-9)
    assert leg["p_at_qlo_Pa"] == pytest.approx(0.2e5, rel=0.05)           # os 0,2 bar antigos = Q_min mapeado
    real = ds.zone_dose_envelope(D, 13.0, 0.06, 0.585e5, n=120)
    assert real["limited_by_hi"] == "pressao"
    assert real["q_valid"][1] == pytest.approx(7 * math.sqrt(2.0 / 0.585), rel=1e-9)
    assert real["q_valid"][0] < 7 * 0.85 and 7 * 1.15 < real["q_valid"][1]
    assert real["p_at_qhi_Pa"] == pytest.approx(2.0e5, rel=1e-9)

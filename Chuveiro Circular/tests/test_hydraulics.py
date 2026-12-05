"""Testes da rede hidraulica: atrito, conservacao, casos analiticos."""
import math

import numpy as np
import pytest
from scipy.optimize import brentq, root

import hydraulics as H
from hydraulics import LPM
from props import G, mu_w, nu_w, rho_w


# ----------------------------------------------------------------- Colebrook
@pytest.mark.parametrize("Re", [4e3, 1e4, 1e5, 1e6, 1e8])
@pytest.mark.parametrize("rr", [0.0, 1e-6, 1e-4, 1e-2, 5e-2])
def test_colebrook_newton_matches_exact(Re, rr):
    f, it = H.colebrook(Re, rr, return_iter=True)
    assert it <= 6
    # a forma fechada perde digitos por cancelamento em x = (u - a)/b quando b x << a
    # (regime totalmente rugoso): numero de condicao ~ a/(b x)
    x = 1 / math.sqrt(f)
    cond = 1 + (rr / 3.7) / (2.51 * x / Re)
    assert f == pytest.approx(H.colebrook_exact(Re, rr), rel=1e-13 * cond + 1e-13)
    # residuo da equacao implicita
    x = 1 / math.sqrt(f)
    assert abs(x + 2 * math.log10(rr / 3.7 + 2.51 * x / Re)) < 1e-12


def test_colebrook_newton_quadratic_convergence():
    """Erros sucessivos de Newton: e_{k+1} <= C e_k^2 (convergencia quadratica)."""
    Re, rr = 2e4, 1e-4
    a, b = rr / 3.7, 2.51 / Re
    x_star = 1 / math.sqrt(H.colebrook_exact(Re, rr))
    x = 1 / math.sqrt(H.f_swamee_jain(Re, rr))
    errs = []
    for _ in range(4):
        u = a + b * x
        x -= (x + 2 * math.log10(u)) / (1 + 2 * b / (u * math.log(10)))
        errs.append(abs(x - x_star))
    for e0, e1 in zip(errs, errs[1:]):
        if e0 > 1e-13:
            assert e1 <= 10 * e0**2 + 1e-15


def test_swamee_jain_close_to_colebrook():
    for Re in np.logspace(3.7, 8, 12):
        for rr in (1e-6, 1e-4, 1e-2):
            assert abs(H.f_swamee_jain(Re, rr) / H.colebrook(Re, rr) - 1) < 0.03


def test_friction_continuity():
    rr = 1e-4
    for Rb in (H.RE_LAM, H.RE_TURB):
        assert H.f_darcy(Rb * (1 - 1e-9), rr) == pytest.approx(H.f_darcy(Rb * (1 + 1e-9), rr), rel=1e-6)


# ----------------------------------------------------------------- casos analiticos
def test_hagen_poiseuille():
    T, D, L, dH = 20.0, 2e-3, 2.0, 0.5
    net = H.Network()
    net.add_node("A", z=0, head=dH)
    net.add_node("B", z=0, head=0.0)
    net.add_node("M", z=0)
    net.add_link("p1", "A", "M", H.Pipe(D=D, L=L / 2, eps=0, T=T))
    net.add_link("p2", "M", "B", H.Pipe(D=D, L=L / 2, eps=0, T=T))
    sol = net.solve()
    Q_hp = math.pi * D**4 * float(rho_w(T)) * G * dH / (128 * float(mu_w(T)) * L)
    pipe = net.links[0].el
    assert pipe.reynolds(sol.Q["p1"]) < 2000
    assert sol.Q["p1"] == pytest.approx(Q_hp, rel=1e-9)
    assert sol.H["M"] == pytest.approx(dH / 2, rel=1e-9)


def test_single_pipe_with_orifice_vs_closed_form():
    """Reservatorio -> tubo (Colebrook + K) -> bico na atmosfera. Solucao fechada
    escalar: H = (f L/D + K) V^2/2g + (Q/(Cd A_o))^2/2g, f = Colebrook(Re(Q))."""
    T, D, L, K, eps, Htot = 40.0, 0.0144, 9.0, 3.5, 7e-6, 12.0
    d, Cd = 2.5e-3, 0.8
    A, Ao, nu = math.pi * D**2 / 4, math.pi * d**2 / 4, float(nu_w(T))

    def F(Q):
        V = Q / A
        f = H.colebrook(V * D / nu, eps / D)
        return (f * L / D + K) * V**2 / (2 * G) + (Q / (Cd * Ao)) ** 2 / (2 * G) - Htot
    Q_ref = brentq(F, 1e-7, 1e-2, xtol=1e-16)
    net = H.Network()
    net.add_node("R", z=3.0, head=3.0 + Htot)
    net.add_node("J", z=0.0)
    net.add_link("tubo", "R", "J", H.Pipe(D=D, L=L, eps=eps, K=K, T=T))
    net.add_outlet("bico", "J", H.Orifice(d=d, Cd=Cd, T=T), z=3.0)
    sol = net.solve()
    assert H.Pipe(D=D, L=L, T=T).reynolds(Q_ref) > 4000
    assert sol.Q["tubo"] == pytest.approx(Q_ref, rel=1e-8)


def test_parallel_pipes_vs_independent_root():
    """Dois tubos em paralelo: GGA x scipy.optimize.root numa formulacao independente."""
    p1 = H.Pipe(D=0.012, L=5.0, K=2.0, T=40)
    p2 = H.Pipe(D=0.016, L=9.0, K=4.0, T=40)
    ko = H.KOutlet.from_point(20.0, 5.0)
    net = H.Network()
    net.add_node("S", z=0, head=15.0)
    net.add_node("J", z=0)
    net.add_link("a", "S", "J", p1)
    net.add_link("b", "S", "J", p2)
    net.add_outlet("o", "J", ko, z=0.0)
    sol = net.solve()

    def eqs(v):
        q1, q2, hj = v
        return [15.0 - hj - p1.h(q1), 15.0 - hj - p2.h(q2), hj - ko.h(q1 + q2)]
    r = root(eqs, [1e-4, 1e-4, 5.0], tol=1e-14)
    assert sol.Q["a"] == pytest.approx(r.x[0], rel=1e-7)
    assert sol.Q["b"] == pytest.approx(r.x[1], rel=1e-7)


# ----------------------------------------------------------------- conservacao
def _ring_net(topo="anel1", N=10, D=0.008):
    net = H.Network()
    net.add_node("S", z=1.0, head=9.0)
    net.add_node("F", z=1.0)
    net.add_link("alim", "S", "F", H.Pipe(D=0.013, L=1.0))
    outs = H.build_manifold(net, "r", ["F", "F"], N, 3.14, D, 15e-6, H.Orifice(d=0.8e-3), 1.0, topo)
    return net, outs


@pytest.mark.parametrize("topo", ["serie", "anel1", "anel2"])
def test_mass_conservation_nodes(topo):
    net, outs = _ring_net(topo)
    sol = net.solve()
    bal = sol.node_balance()
    assert max(abs(v) for v in bal.values()) < 1e-13
    # vazao que entra = soma das saidas
    assert sol.Q["alim"] == pytest.approx(sum(sol.Q[o] for o in outs), rel=1e-10)


def test_loop_energy_closure():
    """Lei das malhas: soma das perdas ao longo do anel (orientada) = 0."""
    net, outs = _ring_net("anel1", N=10)
    sol = net.solve()
    links = {l.name: l for l in net.links}
    s = links["r_f0a"].el.h(sol.Q["r_f0a"])
    for i in range(9):
        s += links[f"r_s{i}"].el.h(sol.Q[f"r_s{i}"])
    s -= links["r_f0b"].el.h(sol.Q["r_f0b"])
    assert abs(s) < 1e-9


def test_ring_vs_series_theory():
    """Com f constante (m = 2) e bicos dominantes (vazoes ~ iguais), a razao
    dH_anel/dH_serie deve coincidir com a formula discreta."""
    N = 16
    res = {}
    for topo in ("serie", "anel1", "anel2"):
        net = H.Network()
        net.add_node("S", z=0, head=50.0)
        outs = H.build_manifold(net, "m", ["S", "S"], N, 3.0, 0.008, 0.0, H.Orifice(d=0.5e-3), 0.0, topo,
                                f_fixed=0.03)
        sol = net.solve()
        heads = [sol.H[f"m_n{i}"] for i in range(N)]
        res[topo] = 50.0 - min(heads)
    for topo in ("anel1", "anel2"):
        th = H.manifold_dH_discrete(N, topo) / H.manifold_dH_discrete(N, "serie")
        assert res[topo] / res["serie"] == pytest.approx(th, rel=0.01)
    # limite continuo
    assert H.manifold_dH_discrete(4000, "anel1") / H.manifold_dH_discrete(4000, "serie") == pytest.approx(1 / 8, rel=1e-3)


def test_christiansen_limit():
    assert H.christiansen_F(10000, 2.0) == pytest.approx(1 / 3, rel=1e-3)
    assert H.christiansen_F(10000, 1.75) == pytest.approx(1 / 2.75, rel=1e-3)


def test_ring_more_uniform_than_series():
    cv = {}
    for topo in ("serie", "anel1", "anel2"):
        net, outs = _ring_net(topo, N=16)
        sol = net.solve()
        cv[topo] = H.uniformity([sol.Q[o] for o in outs])["cv"]
    assert cv["anel2"] < cv["anel1"] < cv["serie"]


# ----------------------------------------------------------------- bomba, orificio, ariete
def test_pump_operating_point():
    curve = H.PUMPS["Komeco TP 820"]
    pipe = H.Pipe(D=0.0144, L=15.0, K=8.0, T=20)
    ko = H.KOutlet.from_point(12.0, 10.0)
    net = H.Network()
    net.add_node("T", z=3.0, head=3.0)
    net.add_node("A", z=0.3)
    net.add_node("B", z=0.3)
    net.add_link("suc", "T", "A", H.Pipe(D=0.0232, L=0.01, T=20))
    net.add_link("pump", "A", "B", H.Pump(curve))
    net.add_node("C", z=1.5)
    net.add_link("tubo", "B", "C", pipe)
    net.add_outlet("o", "C", ko, z=1.5)
    sol = net.solve()
    q = sol.Q["pump"] / LPM
    sys_curve = lambda ql: (1.5 - 3.0) + pipe.h(ql * LPM) + ko.h(ql * LPM) + net.links[0].el.h(ql * LPM)
    q_ref = H.operating_point(curve, sys_curve)
    assert q == pytest.approx(q_ref, rel=1e-6)
    assert curve.H(20) == pytest.approx(15.0, rel=1e-9)  # ponto de catalogo


def test_orifice_formula_and_lichtarowicz():
    o = H.Orifice(d=1e-3, Cd=0.8)
    dh = 10.0
    Q = o.q_of_dh(dh)
    assert Q == pytest.approx(0.8 * math.pi * 1e-6 / 4 * math.sqrt(2 * G * dh), rel=1e-12)
    assert o.h(Q) == pytest.approx(dh, rel=1e-12)
    ol = H.Orifice(d=1e-3, cd_model="lichtarowicz", l_d=2.0, T=40)
    assert ol.h(ol.q_of_dh(dh)) == pytest.approx(dh, rel=1e-9)
    assert 0.75 < ol.cd(dh) < 0.83


def test_nozzle_diameter_inverse():
    d = H.nozzle_diameter(0.5, 8.0, 0.8)
    assert H.Orifice(d=d, Cd=0.8).q_of_dh(8.0) / LPM == pytest.approx(0.5, rel=1e-12)
    dg = H.graded_diameters(d, 8.0, [8.0, 9.0, 10.0])
    qs = [H.Orifice(d=x).q_of_dh(h) for x, h in zip(dg, [8.0, 9.0, 10.0])]
    assert np.ptp(qs) / np.mean(qs) < 1e-12


def test_wave_speed_limits():
    rigid = H.PipeSpec("rig", "rig", 0.02, 0.002, 0, 1, 1, 1e30, 0.3, 1)
    from props import bulk_modulus_w
    assert H.wave_speed(rigid, 20) == pytest.approx(math.sqrt(float(bulk_modulus_w(20)) / float(rho_w(20))), rel=1e-9)
    a_pex = H.wave_speed(H.PIPES["PEX20"], 20)
    assert 200 < a_pex < 500
    assert H.wave_speed(H.PIPES["CU22"], 20) > 1000


# ------------------------------------------------------------- reguladores de vazao
def test_flow_regulator_two_branches():
    """Abaixo da ativacao: orificio (Q ~ sqrt dh); acima: Q ~ Q_nom (deriva pequena)."""
    reg = H.make_regulator(4.0, "E-LP", 0.05)
    Qn = reg.Q_nom
    assert reg.dh_act == pytest.approx(0.25e5 / (992.0 * H.G), rel=1e-9)
    # ramo orificio: Q(dh_act/4) = Q_nom/2
    assert reg.q_of_dh(reg.dh_act / 4) == pytest.approx(Qn / 2, rel=1e-12)
    # h e q_of_dh sao inversas nos dois ramos
    for dh in (0.3 * reg.dh_act, 0.9 * reg.dh_act, 1.5 * reg.dh_act, 20.0):
        assert reg.h(reg.q_of_dh(dh)) == pytest.approx(dh, rel=1e-9)
    # continuidade em Q_nom e imparidade
    assert reg.h(Qn * (1 - 1e-12)) == pytest.approx(reg.h(Qn * (1 + 1e-12)), rel=1e-6)
    assert reg.h(-0.7 * Qn) == pytest.approx(-reg.h(0.7 * Qn))
    # de 3x a 20x a ativacao a vazao varia < 2 % (drift do modelo)
    assert reg.q_of_dh(20 * reg.dh_act) / reg.q_of_dh(3 * reg.dh_act) - 1 < 0.02
    # derivada analitica = diferenca finita
    for Q in (0.5 * Qn, 1.0000001 * Qn, 1.0001 * Qn):
        d = 1e-7 * Qn
        assert reg.dh(Q) == pytest.approx((reg.h(Q + d) - reg.h(Q - d)) / (2 * d), rel=1e-3)


def test_flow_regulator_in_network_holds_flow_vs_head():
    """Regulador em serie com um bico: variar a carga de 8 a 30 mca quase nao muda Q;
    abaixo da ativacao a vazao cai como orificio."""
    reg = H.make_regulator(3.0, "E-LP", 0.05)
    qs = []
    for head in (4.0, 8.0, 15.0, 30.0):
        net = H.Network()
        net.add_node("S", z=0.0, head=head)
        net.add_node("M", z=0.0)
        net.add_link("reg", "S", "M", reg)
        net.add_outlet("n", "M", H.Orifice(d=H.nozzle_diameter(3.0, 5.0, 0.8)), z=0.0)
        qs.append(net.solve().Q["reg"] / H.LPM)
    assert qs[1] == pytest.approx(3.0, rel=0.01) and qs[3] == pytest.approx(3.0, rel=0.02)
    assert qs[0] < qs[1]  # carga de 4 mca nao cobre ativacao + bico de 3 L/min


def test_regulator_catalog_and_types():
    assert H.regulator_catalog_flow(3.2) == 3.0 and H.regulator_catalog_flow(5.4) == 5.0
    assert H.REGULATOR_TYPES["E-LP"]["p_pub_bar"] < H.REGULATOR_TYPES["E-NT"]["p_pub_bar"]


def test_hybrid_micro_flow_held_with_regulators():
    """Com tudo aberto (hibrido) os microjatos ficam em 1,0 L/min (antes: 0,63-0,80)."""
    import scenarios as S
    r = S.design(S.Params(persons=1, mode="hibrido"))
    assert r["ok"] and r["checks"]["reg_ok"]
    assert r["uniform_micro_allopen"]["mean_lpm"] == pytest.approx(1.0, rel=5e-3)
    assert r["regulators"]["q_ratio_min"] >= 0.99

"""Testes da arquitetura corrigida (revisao independente de 2026-12-05):
C2/I8 ramal proprio do torso com o dosador no grafo; C3 CIP sem ligacao com a rede; C4 criterios do
misturador no `ok`; item 4 UMA bomba de pressao constante; I4 dois furos no teto; I7 materiais a
jusante do carretel; I9 velocidades das linhas quente e fria; purga na geometria real."""
import glob
import os
import re

import numpy as np
import pytest

import hydraulics as H
import scenarios as S
import dosing as DS

ROOT = os.path.join(os.path.dirname(__file__), "..")


@pytest.fixture(scope="module")
def r1h():
    p = S.Params(persons=1, mode="hibrido")
    return p, S.design(p)


@pytest.fixture(scope="module")
def r1m():
    p = S.Params(persons=1, mode="micro")
    return p, S.design(p)


def _paths(net, src, dst):
    """Lista de nomes de arestas no caminho src -> dst (arvore, BFS)."""
    adj = {}
    for l in net.links:                      # nao dirigido (a rede e uma arvore a jusante do misturador)
        adj.setdefault(l.n1, []).append((l.name, l.n2))
        adj.setdefault(l.n2, []).append((l.name, l.n1))
    from collections import deque
    q = deque([(src, [])])
    seen = {src}
    while q:
        n, path = q.popleft()
        if n == dst:
            return path
        for nm, m in adj.get(n, []):
            if m not in seen:
                seen.add(m)
                q.append((m, path + [nm]))
    return None


def test_torso_branch_has_doser_elements_in_graph_in_order(r1m):
    """C2/I2: venturi, misturador estatico, AVB e retencao EC sao arestas com perda no ramal do torso,
    na ordem registro -> EC -> reguladores -> carretel -> venturi -> mist. estatico -> AVB -> arcos;
    nenhum arco das pernas fica a jusante do venturi."""
    p, r = r1m
    hw = dict(r["_hw"], x_hot=1.0, T_mix=r["T_mix"], T_hot=r["heater_setpoint_C"])
    net, ids = S.build_network(p, hw, "micro")
    k_torso = [k for k, g in enumerate(p.micro_groups()) if g.zone == "torso"]
    k_legs = [k for k, g in enumerate(p.micro_groups()) if g.zone == "pernas"]
    lk = {l.name: l for l in net.links}
    path = _paths(net, "DIST", lk[ids["micro"][k_torso[-1]][0]].n1)
    order = [n for n in path if n in ("registro_torso", "ec_torso", "reg_torso0", "carretel_torso", "venturi",
                                      "misturador_estatico", "avb")]
    assert order == ["registro_torso", "ec_torso", "reg_torso0", "carretel_torso", "venturi", "misturador_estatico", "avb"]
    for k in k_legs:
        pl = _paths(net, "DIST", lk[ids["micro"][k][0]].n1)
        assert "venturi" not in pl and "carretel_pernas" in pl and any(x.startswith("reg_pernas") for x in pl)
    # perdas positivas e coerentes com o venturi do dosador projetado na vazao regulada
    tq = r["torso"]["micro"]
    v = S.torso_doser_venturi(p)
    vent = lk["venturi"].el                          # Series[tubo D1 0,12 m, KLoss do venturi]
    Q = tq["Q_lpm"] * H.LPM
    rho = 992.6
    assert vent.parts[1].h(Q) == pytest.approx(v.dp_perm(Q, 38.0) / (rho * H.G), rel=0.005)
    assert tq["dp_venturi_perm_mca"] == pytest.approx(vent.parts[0].h(Q) + vent.parts[1].h(Q), rel=1e-6)
    assert tq["dp_ec_mca"] > p.ec_crack_mca and tq["dp_static_mixer_mca"] > 0 and tq["dp_avb_mca"] > 0
    assert tq["Q_lpm"] == pytest.approx(r["torso"]["Q_ref_lpm"], rel=0.01)


def test_doser_sees_regulated_torso_flow_in_every_mode(r1h):
    """O venturi ve so o torso, com a mesma vazao no micro e com tudo aberto (dose independe das zonas)."""
    p, r = r1h
    a, b = r["torso"]["micro"]["Q_lpm"], r["torso"]["all"]["Q_lpm"]
    assert a == pytest.approx(b, rel=0.01) and a == pytest.approx(p.Q_branch("torso"), rel=0.01)
    assert r["Q_all_lpm"] > 1.7 * a


def test_regulators_upstream_of_cip_spool_and_no_module_t(r1h):
    """C3/I7: todo regulador esta a montante do carretel do seu ramo; nao ha Modulo T nem injecao de acido."""
    p, r = r1h
    hw = dict(r["_hw"], x_hot=1.0, T_mix=r["T_mix"], T_hot=r["heater_setpoint_C"])
    net, ids = S.build_network(p, hw, "tudo")
    for b in ("pernas", "torso"):
        for reg in ids["regs"][b]:
            l = next(x for x in net.links if x.name == reg)
            assert l.n2 == f"{b}_REG"
        sp = next(x for x in net.links if x.name == f"carretel_{b}")
        assert sp.n1 == f"{b}_REG" and sp.n2 == ids["spool"][b]
    assert set(ids["spool"]) == {"pernas", "torso", "teto", "ombros", "diagonais"}
    names = " ".join(l.name for l in net.links).lower()
    assert "modulo" not in names and "keg_t" not in names
    assert not hasattr(DS.CIPPlan(), "stock_gL")


def test_heater_locked_at_45_and_setpoint_from_discrete_list():
    """N1: so aquecedores com trava de 45 C documentada; ajuste da lista discreta, <= 45 C; sem misturador."""
    for pe, m in ((1, "micro"), (1, "hibrido"), (2, "micro"), (2, "hibrido")):
        r = S.design(S.Params(persons=pe, mode=m))
        h = next(x for x in S.HEATERS if x.name == r["heater"])
        assert h.lockable and h.lock45 and "45 C" in h.lock45
        Ts = r["heater_setpoint_C"]
        assert Ts in h.setpoints and Ts <= S.T_LOCK and Ts >= r["heater_T_req_C"] - 1e-9
        assert r["checks"]["heater_lock_ok"] and r["checks"]["T_max_box_C"] == 45.0
        assert r["x_hot"] == 1.0 and "mixer" not in r
    e27 = next(x for x in S.HEATERS if "E271" in x.name)
    assert 58 not in e27.setpoints and e27.setpoint_for(56.0) is None      # acima da trava -> inexistente
    assert not any(x.lockable for x in S.HEATERS if "Komeco" in x.name)


def test_burn_safety_margin_documented():
    """A agua no box nunca passa da trava; 46,7 C ja exige 45 min para lesao permanente (fonte citada)."""
    assert S.T_LOCK <= 46.7 and "bulletin-34" in S.BURN_SRC


def test_cip_couplings_not_interchangeable():
    """N2: a mangueira de acido e fisicamente incapaz de acoplar ao lado potavel; so ao soquete do ramo."""
    assert not S.cip_mates("mangueira_acido", "lado_potavel")
    assert not S.cip_mates("mangueira_acido", "carretel_montante")
    assert S.cip_mates("mangueira_acido", "lado_ramo")
    assert S.cip_mates("lado_potavel", "carretel_montante") and S.cip_mates("lado_ramo", "carretel_jusante")
    assert "retencao" in S.CIP_INTERFACES["mangueira_acido"] and "G1/2" in S.CIP_INTERFACES["lado_potavel"]
    assert "CHAVEADO" in S.CIP_INTERFACES["lado_ramo"]


def test_minimum_use_mode_ignites_heater_with_regulator_tolerance(r1m):
    p, r = r1m
    c = r["checks"]
    assert c["heater_ign_ok"] and c["heater_q_hot_min_lpm"] == pytest.approx(p.Q_targets()[0] * (1 - p.reg_tol) / r["n_heaters"])


def test_purge_range_conservative_bound():
    """N5: purga publicada como faixa; o procedimento cobre o limite conservador."""
    p = S.Params()
    r = S.design(p)
    pr = S.torso_purge_range(p, r)
    assert pr["V_cons_L"] > pr["V_nom_L"] and pr["t_procedimento_s"] >= max(30.0, pr["t_cons_s"])
    assert pr["V_procedimento_L"] >= pr["V_cons_L"] - 1e-9


@pytest.mark.parametrize("persons,mode", [(1, "micro"), (1, "hibrido"), (2, "micro"), (2, "hibrido")])
def test_one_constant_pressure_pump_and_static_limit(persons, mode):
    """Item 4: UMA bomba de pressao constante do catalogo; estatica <= 40 mca com a VRP; folga de curva."""
    p = S.Params(persons=persons, mode=mode)
    r = S.design(p)
    c = r["checks"]
    assert r["ok"], c["failed"]
    assert r["n_pumps"] == 1 and r["pump"] in H.CP_PUMPS
    assert c["static_max_mca"] <= 40.0 and c["static_normal_mca"] <= 40.0 and c["prv_open_ok"]
    assert c["pump_margin_mca"] >= 0.5 and c["pump_power_ok"]
    assert c["prv_drop_ok"] and c["relief_ratio_ok"] and c["static_relief_mca"] <= 40.0
    # R3: alivio em abertura plena (+10 %) <= 40 mca; corte termico e desligamento por vazao baixa
    assert c["static_relief_mca"] == pytest.approx(p.relief_set_bar * (1 + H.RELIEF_OVERPRESSURE) * 1e5
                                                   / (S.P.rho_w(p.T_cold) * S.P.G) + p.z_pump - p.z_low)
    assert c["tafr_ok"] and c["heater_off_ok"] and c["heater_q_min_any_lpm"] >= S.HEATER_Q_OFF_LPM
    # verao com o mesmo hardware tambem passa (acionamento do aquecedor, linhas, reguladores)
    rs = S.evaluate_summer(p, r)
    assert rs["ok"], rs["checks"]["failed"]


def test_pump_curve_is_tabulated_from_source():
    """N4: a bomba selecionavel tem curva por pontos publicados; fora da tabela nao inventa carga."""
    cur = H.CP_PUMPS["Schneider Subdrive Inline 1100"]
    assert len(cur.table) >= 10
    for q, h in cur.table:
        assert cur.H(q) == pytest.approx(h)
    assert cur.H(1.0) == pytest.approx(max(h for _, h in cur.table))
    meta = H.CP_PUMP_META["Schneider Subdrive Inline 1100"]
    assert meta["q_min_src"].startswith("[H]") and meta["H0_src"].startswith("[H")


def test_constant_pressure_pump_element():
    """h = -min(H_req, H_max); bomba holds discharge head until the curve saturates."""
    cur = H.CP_PUMPS_REF["Grundfos SCALA2 3-45"]
    succ = H.Pipe.from_spec(H.PIPES["PEX32"], 6.0, 5.0, T=17.0)
    pe = H.ConstantPressurePump(cur, 20.0, 3.5, 0.3, succ)
    for q in (5.0, 20.0, 40.0):
        Q = q * H.LPM
        assert -pe.h(Q) == pytest.approx(0.3 + 20.0 - 3.5 + succ.h(Q), abs=0.03)
        assert not pe.saturated(Q)
    Qhi = 75.0 * H.LPM
    assert -pe.h(Qhi) == pytest.approx(cur.H(75.0), abs=0.03) and pe.saturated(Qhi)


def test_velocity_check_includes_hot_and_cold_lines(r1h):
    p, r = r1h
    c = r["checks"]
    assert set(c["v_lines"]) == {"linha_quente", "linha_quente_entrada"}
    assert max(c["v_lines"].values()) <= c["v_max"] <= 2.0


def test_ceiling_has_two_hole_diameters_and_nominal_flows(r1h):
    """I4: chuva 0,5 L/min e anel 0,8 L/min com furos diferentes e vazoes nominais."""
    p, r = r1h
    dz = r["d_zone_mm"]
    assert {"teto:0.5", "teto:0.8"} <= set(dz) and dz["teto:0.8"] > dz["teto:0.5"]
    u = r["uniform_zones"]["teto"]
    assert u["min_max"] == pytest.approx(0.5 / 0.8, rel=0.02)


def test_microjets_held_and_graded_within_branch(r1h):
    p, r = r1h
    assert r["uniform_micro_allopen"]["mean_lpm"] == pytest.approx(1.0, rel=0.01)
    for b in ("pernas", "torso"):
        ds = [a["d_mm"] for a in r["arcs"] if a["zone"] == b]
        zs = [a["z"] for a in r["arcs"] if a["zone"] == b]
        assert ds == sorted(ds) and zs == sorted(zs)        # arco mais alto, furo maior (menos carga)


def test_purge_uses_real_geometry_and_matches_discrete_manifold():
    """I6: o algoritmo de caminhos reproduz o fator discreto do coletor num coletor sintetico
    (alimentacao + N bicos iguais, 1o a D/2) e a purga do torso usa o volume real (> 0,39 L da revisao)."""
    N, L, D, q = 7, 1.8, 0.0107, 1.0
    net = H.Network()
    net.add_node("S", z=1.0, head=20.0)
    net.add_node("F", z=1.0)
    net.add_link("feed", "S", "F", H.Pipe(D=D, L=0.5, T=38.0), tag="tubo")
    noz = H.Orifice(d=H.nozzle_diameter(q, 6.0, 0.8))
    H.build_manifold(net, "m", ["F"], N, L, D, 15e-6, noz, 1.0, "serie", T=38.0)
    for l in net.links:
        if l.name.startswith("m_s"):
            l.tag = "tubo"
    sol = net.solve()
    fl = S.branch_flush_paths(sol, "F", 2000, 1, 38.0)
    Q = sol.Q["feed"]
    V = np.pi * D**2 / 4 * L
    assert fl["worst"]["t_plug"] == pytest.approx(V / Q * DS.manifold_plug_factor(N), rel=0.02)
    r = S.design(S.Params())
    pg = r["purge"]
    assert pg["V_line_L"] > 0.389 and pg["V_total_L"] > pg["V_line_L"]
    assert pg["Re_min"] > 2300 and pg["L_stub_mm"] <= 0.5 * H.PIPES["SS12"].ID * 1e3 + 1e-9


def test_cip_plan_per_branch(r1h):
    p, r = r1h
    c = r["cip"]
    assert set(c["ramos"]) == {"pernas", "torso", "teto", "ombros", "diagonais"}
    for b, d in c["ramos"].items():
        assert d["m_acido_g"] == pytest.approx(d["V_solucao_L"] * 5.0)
        assert d["H_engate_mca"] > 0
    assert c["Q_bomba_servico_lpm"] == pytest.approx(max(d["Q_lpm"] for d in c["ramos"].values()))


def test_hammer_requires_multiturn_valves(r1m):
    p, r = r1m
    c = r["checks"]
    assert c["hammer_ok"]
    assert max(h["dp_kPa"] for h in c["hammer"]) > 200.0          # 1/4 de volta (0,1 s) reprovaria
    # R3: Michaud com margem 5x (t_ef = 0,2 t_c) no tempo especificado; o tempo exigido fica abaixo do especificado
    for h in c["hammer"]:
        assert h["dp_spec_eff_kPa"] <= 200.0 and h["t_close_req_s"] <= p.t_close_s
        assert h["dp_spec_eff_kPa"] == pytest.approx(H.water_hammer(H.PIPES[p.hot_pipe],
                                                                       h["L"], h["V"], p.michaud_factor * p.t_close_s, T=p.T_cold)["dp_kPa"])


def test_bom_materials_downstream_of_cip_have_no_pom_and_one_pump():
    """I7/I1/item 4 na BOM gerada: POM so nos cartuchos dos reguladores (a montante) e no came seco;
    registro do torso multivoltas; uma unica bomba; carreteis de CIP; sem Modulo T nem espacador."""
    import json
    with open(os.path.join(ROOT, "bom", "bom.json"), encoding="utf-8") as fh:
        b = json.load(fh)
    for cfg, d in b.items():
        ids = {it["id"] for it in d["itens"]}
        assert not any(i in ids for i in ("R91", "A08")) and not any(it["item"].lower().startswith("keg do") for it in d["itens"])
        for it in d["itens"]:
            if "POM" in it["material"]:
                assert it["subsistema"] == "reguladores" or it["id"] == "D11", (cfg, it["id"])
            if it["id"] == "P01":
                assert it["quantidade"] == 1
            if it["id"] == "D21":
                assert "MULTIVOLTAS" in it["especificacao"]
            if it["id"] == "D20":
                assert "SEM POM" in it["especificacao"]
        assert "C01" in ids and "P01b" in ids and "P01c" in ids and "R95" in ids and "A03" in ids


def test_no_ambiguous_tronco_term():
    """I8: 'tronco' nao aparece em codigo, documentos, BOM e desenhos gerados."""
    pats = [os.path.join(ROOT, "model", "*.py"), os.path.join(ROOT, "docs", "*.md"), os.path.join(ROOT, "bom", "*"),
            os.path.join(ROOT, "README.md"), os.path.join(ROOT, "drawings", "hidraulico_*.svg"),
            os.path.join(ROOT, "drawings", "dosador", "*.svg")]
    bad = []
    for pat in pats:
        for f in glob.glob(pat):
            if f.endswith(("CHANGELOG_revisao.md", "visualizacao_3d.md")):   # o proprio registro da renomeacao
                continue
            with open(f, encoding="utf-8", errors="ignore") as fh:
                for i, line in enumerate(fh):
                    if re.search(r"\btronco\b", line, re.I) and "não é mais usado" not in line and "nao e mais usado" not in line \
                            and "não é mais" not in line and "(\"Tronco\" não" not in line:
                        bad.append(f"{os.path.relpath(f, ROOT)}:{i+1}")
    assert not bad, bad


def test_independent_thermal_cutoff_in_every_branch_and_in_graph():
    """R3 (C-1): corte termoativado ASSE 1062 em TODOS os ramais, como aresta com perda a montante dos
    reguladores/carretel; capacidade por ramal; disparo acima da trava; transitorio conservador coberto."""
    m = H.TAFR_MODELS[S.Params().tafr_model]
    assert m["T_act_C"] == pytest.approx(47.2, abs=0.1) and m["q_max_lpm"] == pytest.approx(15.14, abs=0.01)
    for pe, mode in ((1, "micro"), (2, "hibrido")):
        p = S.Params(persons=pe, mode=mode)
        r = S.design(p)
        hw = dict(r["_hw"], x_hot=1.0, T_mix=r["T_mix"], T_hot=r["heater_setpoint_C"])
        net, ids = S.build_network(p, hw, "tudo" if mode == "hibrido" else "micro")
        branches = set(ids["tafr"])
        assert {"pernas", "torso"} <= branches
        if mode == "hibrido":
            assert set(p.zone_groups()) <= branches
        lk = {l.name: l for l in net.links}
        for b in branches:
            l = lk[f"tafr_{b}"]
            assert l.tag == "tafr" and l.el.h(1e-4) > 0
            # a jusante do corte vem o regulador/EC/carretel do ramal (corte a montante do CIP)
            down = [x.name for x in net.links if x.n1 == l.n2]
            assert any(n.startswith(("reg_", "ec_", "carretel_")) for n in down), (b, down)
        c = r["checks"]
        for b, e in c["tafr"].items():
            assert e["q_max_lpm"] <= e["n"] * H.TAFR_Q_USE * m["q_max_lpm"] + 1e-9
        assert c["tafr_margin_K"] > 0 and c["tafr_trip_low_C"] > p.T_lock
        tr = r["transient"]
        assert tr["T_peak_step_C"] == pytest.approx(min(p.T_cold + (r["heater_setpoint_C"] - p.T_cold) * tr["Q1_lpm"] / tr["Q2_lpm"], 97.0))
        assert tr["T_peak_restart_C"] > c["tafr_trip_high_C"]       # sem dado: limitado so pelo corte de 97 C -> o TAFR atua


def test_no_absolute_45C_guarantee_in_docs():
    """R3 (C-1): nenhuma memoria afirma que agua acima de 45 C nunca chega ao box."""
    import glob
    for f in glob.glob(os.path.join(ROOT, "docs", "*.md")) + [os.path.join(ROOT, "README.md")]:
        if f.endswith("CHANGELOG_revisao.md"):
            continue
        t = open(f, encoding="utf-8").read().lower()
        for bad in ("nenhuma água acima de 45 °c existe", "nenhuma água acima de 45 °c chega", "nenhuma água > 45"):
            assert bad not in t, (f, bad)

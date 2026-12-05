"""
report.py - gera TODAS as tabelas e os numeros em prosa das memorias a partir dos modelos.

    python report.py                        imprime o Anexo A (tabelas T1-T19)
    python report.py --inject <memoria.md>  regenera o Anexo A de <memoria.md> E todos os marcadores
                                            <!-- a:chave -->valor<!-- /a --> e blocos
                                            <!-- b:chave -->...<!-- /b --> em docs/*.md e README.md

Nenhum numero de resultado deve ser digitado a mao nos documentos: os que aparecem em prosa ficam
entre marcadores e saem de `auto_values()`/`blocks()`; os testes (tests/test_published_numbers.py)
conferem que o texto publicado e identico ao regenerado a partir do config.toml.
"""
from __future__ import annotations

import copy
import glob
import math
import os
import re
from dataclasses import replace as _rep
from functools import lru_cache

import numpy as np

import props as P
import hydraulics as H
import thermal as TH
import scenarios as S
import dosing as DS
import foam as FO
from hydraulics import LPM, PIPES

CONFIGS = ("espiral_1p", "espiral_2p", "cilindro_porta_1p", "cilindro_porta_2p")


# ------------------------------------------------------------------ formatacao
def md(rows, cols, fmt=None):
    fmt = fmt or {}
    out = ["| " + " | ".join(c[1] for c in cols) + " |", "|" + "---|" * len(cols)]
    for r in rows:
        cells = []
        for key, _ in cols:
            v = r[key] if isinstance(r, dict) else getattr(r, key)
            f = fmt.get(key)
            if f and v is not None and not isinstance(v, str):
                cells.append(format(v, f))
            else:
                cells.append(str(v))
        out.append("| " + " | ".join(cells) + " |")
    return "\n".join(out)


def br(x, nd=1):
    """numero em notacao brasileira (virgula decimal, ponto de milhar fino omitido)."""
    s = f"{x:.{nd}f}"
    return s.replace(".", ",")


def rng(a, b, nd=1, unit=""):
    a, b = (a, b) if a <= b else (b, a)
    sa, sb = br(a, nd), br(b, nd)
    u = f" {unit}" if unit else ""
    return f"{sa}{u}" if sa == sb else f"{sa}–{sb}{u}"


def short(name):
    return name.split(" (")[0]


def section(out, t):
    out.append(f"\n### {t}\n")


# ------------------------------------------------------------------ calculo (uma vez por config)
def _cfg_key():
    return tuple(sorted((k, str(v)) for k, v in S._CFG.items()))


@lru_cache(maxsize=4)
def _compute(cfg_key):
    C = {}
    t7 = []
    for prm in S.all_scenarios(seasons=("inverno",)):
        r = S.design(prm)
        rs = S.evaluate_summer(prm, r)
        rs["label"] = rs["label"] + " (hardware do inverno)"
        t7.append((prm, r, rs))
    C["t7"] = t7
    cfgs = {}
    for lay in CONFIGS:
        for mode in ("micro", "hibrido"):
            prm = S.Params(persons=2 if lay.endswith("2p") else 1, mode=mode, supply="gravidade", layout=lay)
            r = S.design(prm)
            rs = S.evaluate_summer(prm, r)
            cfgs[(lay, mode)] = (prm, r, rs)
    C["cfg"] = cfgs
    return C


def compute():
    return _compute(_cfg_key())


def _t7(C, persons, mode, supply="gravidade", fuel="GLP"):
    for prm, r, rs in C["t7"]:
        if prm.persons == persons and prm.mode == mode and prm.supply == supply and prm.fuel == fuel:
            return prm, r, rs
    raise KeyError


def doser_for(r):
    """Dosador projetado para a vazao regulada do torso do cenario."""
    return DS.GroovedNeedleDoser(_rep(DS.DoserDesign(), Q_ref_Lmin=r["torso"]["Q_ref_lpm"]))


def doser_envelope(r, D=None):
    D = D or doser_for(r)
    tr = r["torso"]["micro"]
    env = DS.zone_dose_envelope(D, 13.0, 0.06, tr["p_nozzle_bar"] * 1e5 * (D.d.Q_ref_Lmin / tr["Q_lpm"]) ** 2)
    tol = r["regulators"]["tol"] if r["regulators"] else 0.0
    Q = r["torso"]["Q_ref_lpm"]
    ok = env["q_valid"] is not None and env["q_valid"][0] <= Q * (1 - tol) and Q * (1 + tol) <= env["q_valid"][1]
    return env, ok, tol


# ------------------------------------------------------------------ Anexo A
def main(out=None):
    printing = out is None
    out = [] if out is None else out
    C = compute()

    section(out, "T1. Propriedades da agua (correlacoes do modelo)")
    rows = [dict(T=T, rho=float(P.rho_w(T)), cp=float(P.cp_w(T)), mu=float(P.mu_w(T)) * 1e3,
                 k=float(P.k_w(T)), psat=float(P.psat_w(T)) / 1e3) for T in (17, 25, 40, 55, 58, 60)]
    out.append(md(rows, [("T", "T [C]"), ("rho", "rho [kg/m3]"), ("cp", "cp [J/kg K]"), ("mu", "mu [mPa s]"),
                         ("k", "k [W/m K]"), ("psat", "p_sat [kPa]")],
                  dict(rho=".2f", cp=".1f", mu=".4f", k=".4f", psat=".3f")))

    section(out, "T2. Colebrook: Newton (chute Swamee-Jain) x solucao exata (omega de Wright)")
    rows = []
    for Re in (4e3, 2e4, 1e5, 1e6):
        for rr in (0.0, 5e-4):
            f, it = H.colebrook(Re, rr, return_iter=True)
            rows.append(dict(Re=Re, rr=rr, sj=H.f_swamee_jain(Re, rr), f=f, it=it,
                             err=abs(f / H.colebrook_exact(Re, rr) - 1)))
    out.append(md(rows, [("Re", "Re"), ("rr", "eps/D"), ("sj", "f Swamee-Jain"), ("f", "f Colebrook"),
                         ("it", "iter."), ("err", "erro rel. vs exata")],
                  dict(Re=".0e", rr=".0e", sj=".6f", f=".6f", err=".1e")))

    section(out, "T3. Uniformidade: coletor em serie x anel (1 e 2 alimentacoes), carga 8 mca, q = 0,5 L/min, perimetro 3,14 m")
    rows = S.manifold_study()
    out.append(md(rows, [("N", "N bicos"), ("tube", "tubo"), ("ID_mm", "DI [mm]"),
                         ("serie_cv", "CV serie"), ("anel1_cv", "CV anel1"), ("anel2_cv", "CV anel2"),
                         ("serie_min_max", "qmin/qmax serie"), ("anel1_min_max", "qmin/qmax anel1"),
                         ("serie_dH", "dH bicos serie [m]"), ("anel1_dH", "dH bicos anel1 [m]"), ("anel2_dH", "dH bicos anel2 [m]"),
                         ("serie_dHf", "dH alim. serie [m]"), ("anel1_dHf", "dH alim. anel1 [m]")],
                  dict(ID_mm=".1f", serie_cv=".2e", anel1_cv=".2e", anel2_cv=".2e", serie_min_max=".4f",
                       anel1_min_max=".4f", serie_dH=".4f", anel1_dH=".4f", anel2_dH=".4f", serie_dHf=".4f", anel1_dHf=".4f")))
    out.append("\nRazao anel1/serie, comparando a MESMA grandeza (revisao M2):")
    for r in rows:
        if r["N"] == 16:
            m2b = sum(j**2 for j in range(1, 8)) / sum(j**2 for j in range(1, 16))
            m175b = sum(j**1.75 for j in range(1, 8)) / sum(j**1.75 for j in range(1, 16))
            out.append(f"- N=16, {r['tube']}: entre bicos (max-min) observado {r['anel1_dH']/r['serie_dH']:.4f}, teoria "
                       f"sum_1^7 j^m / sum_1^15 j^m = {m2b:.4f} (m=2) / {m175b:.4f} (m=1,75); a partir da alimentacao observado "
                       f"{r['anel1_dHf']/r['serie_dHf']:.4f}, teoria discreta {H.manifold_dH_discrete(16,'anel1')/H.manifold_dH_discrete(16,'serie'):.4f} (m=2) / "
                       f"{H.manifold_dH_discrete(16,'anel1',1.75)/H.manifold_dH_discrete(16,'serie',1.75):.4f} (m=1,75)")

    section(out, "T4. Cd(Re) de Lichtarowicz (l/d = 2) e efeito da temperatura num bico d = 0,8 mm a 10 mca")
    rows = []
    for T in (17, 40, 55):
        o = H.Orifice(d=0.8e-3, cd_model="lichtarowicz", l_d=2.0, T=T)
        q = o.q_of_dh(10.0) / LPM
        v = math.sqrt(2 * P.G * 10.0)
        rows.append(dict(T=T, Re=v * 0.8e-3 / float(P.nu_w(T)), cd=o.cd(10.0), q=q))
    out.append(md(rows, [("T", "T [C]"), ("Re", "Re ideal"), ("cd", "Cd"), ("q", "Q [L/min]")],
                  dict(Re=".0f", cd=".4f", q=".4f")))

    section(out, "T5. Resfriamento de gota (T0 = 41 C, v0 = 11 m/s, 10 graus abaixo da horizontal)")
    rows = S.droplet_table()
    out.append(md([r for r in rows if r["s"] in (0.35, 0.5, 0.9)],
                  [("T_air", "T ar [C]"), ("RH", "UR"), ("d_um", "d [um]"), ("s", "s [m]"), ("dT", "queda T [K]"),
                   ("reached", "alcanca s?"), ("x", "x final [m]"), ("evap_pct", "massa evap. [%]"), ("Twb", "T bulbo umido [C]")],
                  dict(dT=".2f", x=".3f", evap_pct=".2f", Twb=".1f")))

    section(out, "T6. Quebra do jato (turbulento: Sallam et al. 2002; laminar: Grant & Middleman 1966) para bicos tipicos a 40 C")
    rows = []
    for d in (0.8e-3, 1.0e-3, 1.5e-3):
        for v in (8.0, 11.0, 17.0):
            j = TH.jet_breakup_length(d, v, 40.0)
            rows.append(dict(d=d * 1e3, v=v, We=j["We"], Re=j["Re"], L=j["L_break_m"], dd=j["d_drop_rayleigh"] * 1e3))
    out.append(md(rows, [("d", "d bico [mm]"), ("v", "v [m/s]"), ("We", "We"), ("Re", "Re"), ("L", "L quebra [m]"),
                         ("dd", "d gota [mm]")], dict(d=".1f", We=".0f", Re=".0f", L=".3f", dd=".2f")))

    # ------------------------------------------------------------ cenarios
    section(out, "T7. Cenarios (espiral): projeto no inverno (agua fria do config) e o MESMO hardware avaliado no verao")
    rows = []
    for prm, r, rs in C["t7"]:
        for x in (r, rs):
            c = x["checks"]
            rows.append(dict(lab=x["label"], ok="sim" if x["ok"] else "NAO", fail=",".join(c["failed"]) or "-",
                             pump=(f"1x {x['pump']}" if x["pump"] else "-"), pset=x["p_set_bar"] if x["p_set_bar"] else float("nan"),
                             heat=f"{x['n_heaters']}x {short(x['heater'])}", Pu=x["heater_P_util_kW"], Pr=x["P_req_kW"],
                             Qm=x["Q_micro_lpm"], Qa=x["Q_all_lpm"], Qh=x["Q_hot_lpm"], Tm=x["T_mix"], mix=f"{x['heater_setpoint_C']:.0f}",
                             dT=x["T_lock_C"], gas=x["gas_total"]["qty"], un=x["gas_total"]["unit"], cost=x["gas_total"]["cost"]))
    out.append(md(rows, [("lab", "cenario"), ("ok", "ok"), ("fail", "criterios que falham"), ("pump", "pressurizador"),
                         ("pset", "setpoint [bar]"), ("heat", "aquecedor(es)"), ("Pu", "P util inst. [kW]"), ("Pr", "P req. [kW]"),
                         ("Qm", "Q micro [L/min]"), ("Qa", "Q tudo aberto [L/min]"), ("Qh", "Q quente [L/min]"),
                         ("Tm", "T no bico [C]"), ("mix", "ajuste do aquecedor [C]"), ("dT", "trava [C]"),
                         ("gas", "gas/banho 10 min"), ("un", "un."), ("cost", "R$/banho")],
                  dict(pset=".1f", Pu=".1f", Pr=".1f", Qm=".1f", Qa=".1f", Qh=".1f", Tm=".2f", dT=".0f", gas=".3f", cost=".2f")))

    section(out, "T7b. Todas as configuracoes (gravidade, combustivel do config, inverno; verao com o mesmo hardware)")
    rows = []
    for (lay, mode), (prm, r, rs) in C["cfg"].items():
        rows.append(dict(lay=lay, mode=mode, ok="sim" if r["ok"] else "NAO", okv="sim" if rs["ok"] else "NAO",
                         pump=r["pump"] or "-", pset=r["p_set_bar"] or float("nan"), prv=r["prv"]["name"] if r["prv"] else "-",
                         heat=f"{r['n_heaters']}x {short(r['heater'])}", Pr=r["P_req_kW"], Qt=r["Q_targets"][1],
                         Qm=r["Q_micro_lpm"], Qa=r["Q_all_lpm"], mix=f"{r['heater_setpoint_C']:.0f}", gas=r["gas_total"]["qty"],
                         gasv=rs["gas_total"]["qty"], cost=r["gas_total"]["cost"]))
    out.append(md(rows, [("lay", "configuracao"), ("mode", "modo"), ("ok", "ok inverno"), ("okv", "ok verao"), ("pump", "pressurizador"),
                         ("pset", "setpoint [bar]"), ("prv", "VRP de seguranca"), ("heat", "aquecedor(es)"), ("Pr", "P req [kW]"),
                         ("Qt", "Q nominal tudo [L/min]"), ("Qm", "Q micro"), ("Qa", "Q tudo aberto"), ("mix", "ajuste [C]"),
                         ("gas", "gas/banho inverno"), ("gasv", "gas/banho verao"), ("cost", "R$/banho inverno")],
                  dict(pset=".1f", Pr=".1f", Qt=".1f", Qm=".1f", Qa=".1f", gas=".3f", gasv=".3f", cost=".2f")))

    section(out, "T7c. Furos dos bicos (um diametro por arco de microjato e um por tipo de bico de zona) e reguladores por ramo (gravidade)")
    rows = []
    for (lay, mode), (prm, r, rs) in C["cfg"].items():
        if mode != "hibrido":
            continue
        arcs = "; ".join(f"{a['zone']} z={a['z']:.2f}: {a['n']}x {a['d_mm']:.3f}" for a in r["arcs"])
        zones = "; ".join(f"{k}: {v:.3f}" for k, v in sorted(r["d_zone_mm"].items()))
        regs = "; ".join(f"{b}: " + "+".join(f"{q:g}" for q in qs) for b, qs in r["regulators"]["sets"].items())
        rows.append(dict(lay=lay, arcs=arcs, zones=zones, regs=regs))
    out.append(md(rows, [("lay", "configuracao"), ("arcs", "microjatos: arco z [m]: n x d [mm]"),
                         ("zones", "zonas zona:q [L/min]: d [mm]"), ("regs", "reguladores [L/min]")]))

    section(out, "T8. Verificacoes por cenario (inverno, combustivel do config, espiral)")
    rows = []
    for prm, r, rs in C["t7"]:
        if prm.fuel != S.Params().fuel:
            continue
        c = r["checks"]
        hm = max(c["hammer"], key=lambda h: h["dp_kPa"])
        rows.append(dict(lab=r["label"], pipes="/".join(r["pipes"].values()), v=c["v_max"], vl=c["v_max_link"],
                         vq=c["v_lines"]["linha_quente"], ph=c["p_heater_in_mca"],
                         stn=c.get("static_normal_mca", float("nan")), stf=c.get("static_failure_no_prv_mca", float("nan")),
                         stv=c.get("static_prv_fail_mca", float("nan")), sta=c.get("static_relief_mca", float("nan")),
                         pw=c.get("pump_P_hid_W", float("nan")),
                         st=c["static_max_mca"], npsh=c.get("NPSHa", float("nan")),
                         pq_=c.get("pump_q_lpm", float("nan")), pH=c.get("pump_H", float("nan")), pm=c.get("pump_margin_mca", float("nan")),
                         dpj=hm["dp_joukowsky_kPa"], dp=hm["dp_kPa"], dp1=hm["dp_1s_kPa"], dpe=hm["dp_spec_eff_kPa"], tc=hm["t_close_req_s"],
                         regm=(c["reg_dp_min_mca"] - c["reg_dh_act_mca"]) if prm.regulators else float("nan"),
                         hmin=c["h_noz_min"], umic=r["uniform_micro"]["cv"], mres=c["mass_res"]))
    out.append(md(rows, [("lab", "cenario"), ("pipes", "tubos sup/quente/dist/ramal/riser/arco/zona"), ("v", "V max [m/s]"),
                         ("vl", "trecho"), ("vq", "V linha quente"), ("ph", "p entrada aquec. [mca]"),
                         ("stn", "p estat. normal [mca]"), ("stf", "p estat. falha s/ VRP [H] [mca]"),
                         ("stv", "p estat. falha c/ VRP+lock-up [mca]"), ("sta", "p estat. abertura alivio [mca]"),
                         ("st", "p estat. max [mca]"), ("npsh", "NPSHd [m]"),
                         ("pq_", "Q bomba [L/min]"), ("pH", "H bomba [m]"), ("pm", "folga da curva [m]"), ("pw", "P hidr. [W]"),
                         ("dpj", "dp Joukowsky [kPa]"), ("dp", "dp 0,1 s [kPa]"), ("dp1", "dp 1 s Michaud [kPa]"),
                         ("dpe", "dp t_espec. x 0,2 [kPa]"), ("tc", "t fech. min c/ margem 5x [s]"),
                         ("regm", "folga min. reguladores [mca]"), ("hmin", "carga min. bicos [mca]"), ("umic", "CV micro"),
                         ("mres", "residuo massa [m3/s]")],
                  dict(v=".2f", vq=".2f", ph=".1f", stn=".1f", stf=".1f", stv=".1f", sta=".1f", st=".1f", npsh=".1f",
                       pq_=".1f", pH=".1f", pm=".1f", pw=".0f", dpj=".0f", dp=".0f", dp1=".0f", dpe=".0f", tc=".2f", regm=".2f", hmin=".2f",
                       umic=".1e", mres=".1e")))

    section(out, "T8b. Cotas de carga no SPLIT por requisito (vazoes impostas, inverno/verao); a maior define o setpoint")
    rows = []
    for (lay, mode), (prm, r, rs) in C["cfg"].items():
        rq = r["requirements"]
        rows.append(dict(lay=lay, mode=mode, by=max(rq, key=rq.get), Hreq=max(rq.values()),
                         per="; ".join(f"{k}: {v:.1f}" for k, v in rq.items()),
                         pset=r["p_set_bar"] or float("nan")))
    out.append(md(rows, [("lay", "configuracao"), ("mode", "modo"), ("per", "cotas [mca]"), ("by", "governante"),
                         ("Hreq", "H_SPLIT exigida [mca]"), ("pset", "setpoint [bar]")], dict(Hreq=".2f", pset=".1f")))

    section(out, "T9. Espera e desperdicio ate a agua quente (aquecedor -> box, linha do config + 1 m, isolada 13 mm), inverno")
    rows = []
    for prm, r, rs in C["t7"]:
        if prm.fuel != S.Params().fuel or prm.supply != "gravidade":
            continue
        w = r["warmup"]
        rows.append(dict(lab=r["label"], pipe=r["pipes"]["hot"], V=w["V_line_L"], b=w["beta"], t0=w["t_min_s"],
                         t1=w["t_max_s"], w0=w["waste_min_L"], w1=w["waste_max_L"], E=w["E_line_kJ"],
                         tau=w["tau_cool_min"], dTl=r["dT_line"], lw=r["line_loss_W"]))
    out.append(md(rows, [("lab", "cenario"), ("pipe", "tubo quente"), ("V", "V linha [L]"), ("b", "beta"),
                         ("t0", "t min [s]"), ("t1", "t max [s]"), ("w0", "desperd. min [L]"), ("w1", "desperd. max [L]"),
                         ("E", "E armaz. linha [kJ]"), ("tau", "tau resfr. [min]"), ("dTl", "queda T regime [K]"),
                         ("lw", "perda regime [W]")],
                  dict(V=".2f", b=".2f", t0=".1f", t1=".1f", w0=".1f", w1=".1f", E=".0f", tau=".0f", dTl=".2f", lw=".0f")))

    section(out, "T10. Distancia L aquecedor -> box: espera e desperdicio (1p micro: vazao, tubo quente e ajuste do projeto, isolado, + coletor)")
    prm, r, rs = _t7(C, 1, "micro", fuel=S.Params().fuel)
    Vx = S._manifold_volume_L(prm)
    rows = []
    for L in (3, 5, 8, 12, 15, 20):
        w = TH.warmup(PIPES[r["pipes"]["hot"]], L + 1.0, r["Q_all_lpm"], r["heater_setpoint_C"], 20.0, 5.0, V_extra_L=Vx, ins=TH.Insulation())
        lt = TH.line_outlet_temperature(PIPES[r["pipes"]["hot"]], TH.Insulation(), L, r["Q_hot_lpm"], r["heater_setpoint_C"], 20.0)
        rows.append(dict(L=L, t0=w["t_min_s"], t1=w["t_max_s"], w1=w["waste_max_L"], dT=lt["dT"]))
    out.append(md(rows, [("L", "L [m]"), ("t0", "t min [s]"), ("t1", "t max [s]"), ("w1", "desperd. max [L]"),
                         ("dT", "queda T regime [K]")], dict(t0=".1f", t1=".1f", w1=".1f", dT=".2f")))

    section(out, "T11. Recirculacao sob demanda (laco ida+volta, L = 8 m, Q_rec = 5 L/min, 45 C)")
    rows = []
    for n in ("PEX16", "PEX20", "CPVC15", "CU15"):
        rc = TH.recirculation(PIPES[n], 8.0, 5.0, S.T_LOCK, 20.0, TH.Insulation())
        loop = H.Series([H.Pipe.from_spec(PIPES[n], 16.0, 12 * 0.9, T=50.0), H.Heater(27.0, 4.0)])
        rows.append(dict(p=n, t=rc["t_preheat_s"], E=rc["E_cycle_kJ"], tau=rc["tau_cool_min"],
                         hl=loop.h(5.0 * LPM), Hb=6.0 * (1 - (5.0 / 25.0) ** 2)))
    out.append(md(rows, [("p", "tubo"), ("t", "t pre-aquec. [s]"), ("E", "E/ciclo [kJ]"), ("tau", "tau [min]"),
                         ("hl", "perda laco @5 L/min [mca]"), ("Hb", "H TP40 Thermo @5 L/min [mca] (curva H)")],
                  dict(t=".0f", E=".0f", tau=".0f", hl=".2f", Hb=".2f")))

    section(out, "T12. Comparacao de tubos para a linha quente (Q = 13 L/min, L = 9 m, 45 C = trava, isolamento 13 mm)")
    rows = S.pipe_table(13.0, 9.0, S.T_LOCK, 20.0, TH.Insulation())
    out.append(md(rows, [("pipe", "tubo"), ("material", "material"), ("ID_mm", "DI [mm]"), ("v", "V [m/s]"),
                         ("J_mca_m", "J [mca/m]"), ("loss_W_m", "perda [W/m]"), ("dT", "queda T [K]"),
                         ("beta", "beta"), ("t_wait_max", "espera max [s]"), ("waste_max_L", "desperd. [L]"),
                         ("tau_cool_min", "tau [min]"), ("a_wave", "a [m/s]"), ("p70", "p serv. 70 C [mca]")],
                  dict(ID_mm=".1f", v=".2f", J_mca_m=".3f", loss_W_m=".2f", dT=".2f", beta=".2f", t_wait_max=".1f",
                       waste_max_L=".1f", tau_cool_min=".0f", a_wave=".0f", p70=".0f")))

    section(out, "T13. Dois aquecedores em paralelo (2 x 35 L, 56 L/min): divisao de vazao")
    b = S.parallel_heater_balance()
    for k, v in b.items():
        out.append(f"- {k}: Q1 = {v['Q1']:.2f} L/min, Q2 = {v['Q2']:.2f} L/min, Q1/Q2 = {v['ratio']:.4f}")

    section(out, "T14. Carga minima de alimentacao SEM pressurizador (cotas lineares de pressao; espiral, inverno)")
    rows = []
    for persons in (1, 2):
        for mode in ("micro", "hibrido"):
            for supply in ("gravidade", "rede"):
                g = S.gravity_threshold(S.Params(persons=persons, mode=mode, supply=supply))
                rows.append(dict(c=f"{persons}p-{mode}-{supply}", v=g["z_tank_min"],
                                 u="z caixa [m]" if supply == "gravidade" else "p rede dinamica [mca]"))
    out.append(md(rows, [("c", "cenario"), ("v", "valor minimo"), ("u", "grandeza")], dict(v=".1f")))

    section(out, "T14b. Alternativas de aquecedor COM TRAVA de 45 C documentada (unidades iguais; P_util >= 1,05 P_req, p_min e acionamento no menor modo)")
    for prm, r, rs in C["t7"]:
        alts = []
        q_low = r["Q_targets"][0] * (1 - (r["regulators"]["tol"] if r["regulators"] else 0))
        for n in (1, 2, 3):
            for h in S.HEATERS:
                if not h.lockable:
                    continue
                Ts = h.setpoint_for(r["heater_T_req_C"])
                if Ts is None:
                    continue
                Pq = TH.power_heat(r["Q_all_lpm"], prm.T_cold, Ts, T_vol=Ts)
                if n * h.P_util(prm.fuel) >= 1.05 * Pq and h.p_min_mca <= r["checks"]["p_heater_in_mca"] and q_low / n >= h.q_ign_lpm:
                    alts.append(f"{n}x {short(h.name)} @ {Ts:.0f} C" + (f" (R$ {n*h.price:,.0f})" if h.price else ""))
            if alts:
                break
        out.append(f"- {r['label']}: P_req = {r['P_req_kW']:.1f} kW -> " + "; ".join(alts))

    section(out, "T14c. Selecao do pressurizador UNICO de pressao constante (catalogo com curva Q-H tabelada, gravidade, inverno)")
    rows = []
    for (lay, mode), (prm0, r0, _) in C["cfg"].items():
        if not lay.startswith("espiral"):
            continue
        for pump in H.CP_PUMPS:
            prm = S.Params(persons=prm0.persons, mode=mode, layout=lay, pump=pump)
            r = S.design(prm)
            c = r["checks"]
            cur = H.CP_PUMPS[pump]
            rows.append(dict(c=f"{lay}/{mode}", pump=pump, ok="sim" if r["ok"] else "NAO", pset=r["p_set_bar"],
                             q=c["pump_q_lpm"], Hm=c["pump_H_max_at_q"], marg=c["pump_margin_mca"], sf=c["static_failure_no_prv_mca"],
                             st=c["static_max_mca"], W=c["pump_P2_W"], Ph=c["pump_P_hid_W"], adopted="<-" if r0["pump"] == pump else ""))
    out.append(md(rows, [("c", "cenario"), ("pump", "modelo"), ("ok", "ok"), ("pset", "setpoint [bar]"), ("q", "Q tudo aberto [L/min]"),
                         ("Hm", "H max da curva em Q [m]"), ("marg", "folga [m]"), ("sf", "estatica falha s/ VRP [mca]"),
                         ("st", "estatica max c/ VRP e alivio [mca]"), ("W", "P2 publicada [W]"), ("Ph", "P hidr. [W]"), ("adopted", "adotado")],
                  dict(pset=".1f", q=".1f", Hm=".1f", marg=".1f", sf=".1f", st=".1f", W=".0f", Ph=".0f")))
    out.append("\nBombas de pressao constante sem curva publicada por pontos (fora da selecao, revisao N4): "
               + "; ".join(H.CP_PUMPS_REF) + ".")

    section(out, "T14d. Aquecedores: lista discreta de ajustes, trava de 45 C no proprio aparelho (fonte) e ajuste adotado (N1)")
    rows = []
    for h in S.HEATERS:
        used = sorted({f"{x['heater_setpoint_C']:.0f}" for (_, x, _) in C["cfg"].values() if x["heater"] == h.name})
        rows.append(dict(h=short(h.name), sp=", ".join(f"{t:g}" for t in h.setpoints) if h.setpoints else "nao verificada",
                         lk=h.lock45 or "NAO documentada -> excluido da selecao", us=", ".join(used) or "-"))
    out.append(md(rows, [("h", "modelo"), ("sp", "ajustes [C]"), ("lk", "trava de 45 C"), ("us", "ajuste adotado [C]")]))

    section(out, "T14e. Corte termoativado ASSE 1062 por ramal (R3, C-1): unidades, vazao, perda e sobretemperatura transitoria")
    m = H.TAFR_MODELS[S.Params().tafr_model]
    out.append(f"Modelo: {S.Params().tafr_model}; atuacao {m['T_act_C']:.1f} +- {m['T_tol_K']:.1f} C; vazao max. "
               f"{m['q_max_lpm']:.1f} L/min/un (uso <= {100 * H.TAFR_Q_USE:.0f} %); perda a vazao max. {m['dp_qmax_bar']:.2f} bar "
               f"[H-TAFR-1]; fonte {m['src']}\n")
    rows = []
    for prm, r, rs in C["t7"]:
        if prm.fuel != S.Params().fuel or not r.get("tafr"):
            continue
        tr = r["transient"]
        rows.append(dict(lab=r["label"], br="; ".join(f"{b}: {e['n']}x, {e['q_max_lpm']:.1f} L/min, {e['dp_max_mca']:.2f} mca"
                                                     for b, e in r["tafr"]["branches"].items()),
                         n=r["tafr"]["n_total"], mg=r["tafr"]["margin_K"], q1=tr["Q1_lpm"], q2=tr["Q2_lpm"],
                         tp=tr["T_peak_step_C"], vh=tr["V_hot_L"], cut="sim" if tr["T_peak_step_C"] > r["tafr"]["trip_high_C"] else "nao (< disparo)"))
    out.append(md(rows, [("lab", "cenario"), ("br", "ramal: n, Q max, perda max"), ("n", "unidades"),
                         ("mg", "margem disparo - trava [K]"), ("q1", "Q antes [L/min]"), ("q2", "Q depois [L/min]"),
                         ("tp", "T pico conservador [C]"), ("vh", "V quente 9 s [L]"), ("cut", "corte atua")],
                  dict(mg=".2f", q1=".1f", q2=".1f", tp=".1f", vh=".2f")))

    section(out, "T15. Sensibilidade (1p micro gravidade, inverno)")
    base = S.Params()
    rows = []
    for nm, attr, vals in (("perda interna aquecedor dh_n [mca]", "heater_dh_n", (2.0, 4.0, 8.0)),
                           ("T alvo no corpo [C]", "T_skin", (38.0, 40.0, 42.0)),
                           ("Cd do bico", "Cd", (0.65, 0.80, 0.95)),
                           ("vazao por microjato (x 1,0 L/min)", "q_scale_micro", (0.5, 1.0, 1.5)),
                           ("distancia aquecedor-box L [m]", "L_line", (4.0, 8.0, 15.0))):
        for v in vals:
            prm = copy.deepcopy(base)
            setattr(prm, attr, v)
            r = S.design(prm)
            rows.append(dict(par=nm, val=v, P=r["P_req_kW"], T=r["heater_setpoint_C"], d=max(r["d_nozzles_mm"]), ps=r["p_set_bar"],
                             gas=r["gas_total"]["qty"], heat=short(r["heater"]), ok="sim" if r["ok"] else "NAO",
                             f=",".join(r["checks"]["failed"]) or "-"))
    out.append(md(rows, [("par", "parametro"), ("val", "valor"), ("P", "P req [kW]"), ("T", "ajuste aquecedor [C]"),
                         ("d", "d max microjato [mm]"), ("ps", "setpoint [bar]"), ("gas", "gas/banho"), ("heat", "aquecedor"),
                         ("ok", "ok"), ("f", "falhas")],
                  dict(P=".2f", T=".0f", d=".3f", ps=".1f", gas=".3f")))

    section(out, "T16. Curvas dos pressurizadores (ajuste) e rendimento base PCI")
    rows = [dict(n=k, tipo="pressao constante, curva TABELADA (adotavel)", c0=c.c0, c1=c.c1, c2=c.c2, qmax=c.q_max_lpm, H15=c.H(15), H40=c.H(40),
                 W=c.P_W) for k, c in H.CP_PUMPS.items()]
    rows += [dict(n=k, tipo="pressao constante, so extremos (referencia)", c0=c.c0, c1=c.c1, c2=c.c2, qmax=c.q_max_lpm, H15=c.H(15), H40=c.H(40),
                  W=c.P_W) for k, c in H.CP_PUMPS_REF.items()]
    rows += [dict(n=k, tipo="rotacao fixa (so referencia)", c0=c.c0, c1=c.c1, c2=c.c2, qmax=c.q_max_lpm, H15=c.H(15), H40=c.H(40),
                  W=c.P_W) for k, c in H.PUMPS.items() if "generico" not in k]
    out.append(md(rows, [("n", "modelo"), ("tipo", "tipo"), ("c0", "c0 [m]"), ("c1", "c1 [m/(L/min)]"), ("c2", "c2 [m/(L/min)^2]"),
                         ("qmax", "Q max"), ("H15", "H@15"), ("H40", "H@40"), ("W", "P [W]")],
                  dict(c0=".2f", c1=".4f", c2=".6f", qmax=".1f", H15=".1f", H40=".1f")))
    out.append(f"\neta_PCI (GLP) = {S.eta_pci('GLP'):.4f}; eta_PCI (GN) = {S.eta_pci('GN'):.4f}")
    for h in S.HEATERS:
        out.append(f"- {h.name}: P_util GLP = {h.P_util('GLP')/1e3:.2f} kW; GN = {h.P_util('GN')/1e3:.2f} kW")

    section(out, "T17. Ramal de gas (cobre classe E, L = 10 m + 6 cotovelos + registro), consumo maximo dos aquecedores adotados")
    rows = []
    seen = set()
    for (lay, mode), (prm, r, rs) in C["cfg"].items():
        key = (r["heater"], r["n_heaters"])
        if key in seen:
            continue
        seen.add(key)
        h = next(x for x in S.HEATERS if x.name == r["heater"])
        for fuel in ("GLP", "GN"):
            cons = r["n_heaters"] * h.P_util(fuel) / (S.eta_pci(fuel) * TH.FUELS[fuel].PCI) * 3600
            for pipe in ("CU15", "CU22", "CU28"):
                g = TH.gas_line(fuel, cons, PIPES[pipe], 10.0, 6 * 0.9 + 0.2)
                rows.append(dict(a=f"{r['n_heaters']}x {short(h.name)}", f=fuel, c=cons, u=TH.FUELS[fuel].unit + "/h",
                                 p=pipe, V=g["V"], dp=g["dp_Pa"], fr=100 * g["dp_frac"], ok=g["ok"]))
    out.append(md(rows, [("a", "aquecedor(es)"), ("f", "gas"), ("c", "consumo max."), ("u", "un."), ("p", "tubo"),
                         ("V", "V [m/s]"), ("dp", "dp [Pa]"), ("fr", "dp/p [%]"), ("ok", "ok (<=10 %, <=20 m/s)")],
                  dict(c=".2f", V=".1f", dp=".0f", fr=".1f")))

    section(out, "T18. Ramal do TORSO (dosador no grafo): perdas, pressoes, faixa valida do dosador e purga 2000 -> 1 ppm (gravidade, inverno)")
    rows = []
    for (lay, mode), (prm, r, rs) in C["cfg"].items():
        if mode != "micro":
            continue
        tr = r["torso"]["micro"]
        env, ok, tol = doser_envelope(r)
        pg = r["purge"]
        pr = S.torso_purge_range(prm, r)
        rows.append(dict(Vc=pr["V_cons_L"], tp=pr["t_procedimento_s"], lay=lay, Q=r["torso"]["Q_ref_lpm"], tol=100 * tol, pn=tr["p_nozzle_bar"], pv=tr["p_venturi_in_bar"],
                         dt=r["torso"]["venturi_dt_mm"], ec=tr["dp_ec_mca"], vp=tr["dp_venturi_perm_mca"], sm=tr["dp_static_mixer_mca"],
                         avb=tr["dp_avb_mca"], rngq=f"{env['q_valid'][0]:.1f}-{env['q_valid'][1]:.1f}", ok="sim" if ok else "NAO",
                         V=pg["V_total_L"], Vl=pg["V_line_L"], t=pg["t_s"], Re=pg["Re_min"]))
    out.append(md(rows, [("lay", "configuracao"), ("Q", "Q torso regulada [L/min]"), ("tol", "tol. regulador [%]"),
                         ("pn", "p bicos [bar]"), ("pv", "p entrada venturi [bar]"), ("dt", "garganta [mm]"),
                         ("ec", "dh EC [mca]"), ("vp", "dh venturi perm. [mca]"), ("sm", "dh mist. estatico [mca]"), ("avb", "dh AVB [mca]"),
                         ("rngq", "Q valida do dosador [L/min]"), ("ok", "Q(1+-tol) dentro?"), ("V", "purga nominal [L]"),
                         ("Vc", "purga conservadora [L]"), ("tp", "enxague do procedimento [s]"),
                         ("Vl", "volume a jusante [L]"), ("t", "purga nominal [s]"), ("Re", "Re min")],
                  dict(Q=".1f", tol=".0f", pn=".3f", pv=".3f", dt=".2f", ec=".2f", vp=".2f", sm=".2f", avb=".2f", V=".2f",
                       Vl=".3f", t=".1f", Re=".0f", Vc=".2f", tp=".0f")))

    section(out, "T19. CIP por unidade de servico desconectada (carretel por ramo; citrico 0,5 %, 2 min por ramo, enxague ate 1 mg/L)")
    rows = []
    for (lay, mode), (prm, r, rs) in C["cfg"].items():
        if mode != "hibrido" or not lay.startswith("espiral"):
            continue
        for b, d in r["cip"]["ramos"].items():
            rows.append(dict(lay=lay, b=b, Q=d["Q_lpm"], H=d["H_engate_mca"], V=d["V_solucao_L"], m=d["m_acido_g"],
                             Ve=d["V_enxague_L"], Re=d["Re_min"]))
    out.append(md(rows, [("lay", "configuracao"), ("b", "ramo"), ("Q", "Q [L/min]"), ("H", "carga no engate [mca]"),
                         ("V", "solucao [L]"), ("m", "acido [g]"), ("Ve", "enxague modelo [L]"), ("Re", "Re min")],
                  dict(Q=".1f", H=".1f", V=".1f", m=".0f", Ve=".2f", Re=".0f")))
    if printing:
        print("\n".join(out))
    return out


# ------------------------------------------------------------------ numeros em prosa
def auto_values():
    C = compute()
    v = {}
    fuel = S.Params().fuel
    _, r1m, r1mv = _t7(C, 1, "micro", fuel=fuel)
    _, r1h, _ = _t7(C, 1, "hibrido", fuel=fuel)
    _, r2m, _ = _t7(C, 2, "micro", fuel=fuel)
    _, r2h, r2hv = _t7(C, 2, "hibrido", fuel=fuel)
    grav = [x[1] for x in C["t7"] if x[0].supply == "gravidade" and x[0].fuel == fuel]
    lay1 = C["cfg"][("espiral_1p", "hibrido")][0].lay
    lay2 = C["cfg"][("espiral_2p", "hibrido")][0].lay

    def nz(lay, zone):
        return sum(len(g.q) for g in (lay["micro"] if zone in S.MICRO_ZONES else lay["zones"][zone]) if g.zone == zone)
    v["n_micro_1p"] = str(sum(len(g.q) for g in lay1["micro"]))
    v["n_micro_2p"] = str(sum(len(g.q) for g in lay2["micro"]))
    v["n_zona_1p"] = str(sum(len(g.q) for gs in lay1["zones"].values() for g in gs))
    v["n_zona_2p"] = str(sum(len(g.q) for gs in lay2["zones"].values() for g in gs))
    for zn in ("pernas", "torso", "teto", "ombros", "diagonais"):
        v[f"n_{zn}_1p"] = str(nz(lay1, zn))
        v[f"n_{zn}_2p"] = str(nz(lay2, zn))
    v["n_teto_chuva_1p"] = str(sum(len(g.q) for g in lay1["zones"]["teto"] if g.sub == "teto:0.5"))
    v["n_teto_anel_1p"] = str(sum(len(g.q) for g in lay1["zones"]["teto"] if g.sub == "teto:0.8"))
    v["z_arcos_1p"] = rng(min(g.z for g in lay1["micro"]), max(g.z for g in lay1["micro"]), 3)
    v["n_arcos_1p"] = str(len(lay1["micro"]))
    v["regs_1p"] = "; ".join(f"{b}: " + " + ".join(br(q, 0) for q in qs) + " L/min" for b, qs in r1m["regulators"]["sets"].items())
    v["regs_2p"] = "; ".join(f"{b}: " + " + ".join(br(q, 0) for q in qs) + " L/min" for b, qs in r2m["regulators"]["sets"].items())
    v["Q_torso_1p"] = br(r1m["torso"]["Q_ref_lpm"], 1)
    v["Q_torso_2p"] = br(r2m["torso"]["Q_ref_lpm"], 1)
    v["Q_pernas_1p"] = br(r1m["Q_pernas_lpm"], 1)
    v["Q_pernas_2p"] = br(r2m["Q_pernas_lpm"], 1)
    v["Q_micro_1p"] = br(r1m["Q_targets"][0], 1)
    v["Q_micro_2p"] = br(r2m["Q_targets"][0], 1)
    v["Q_all_1p"] = br(r1h["Q_targets"][1], 1)
    v["Q_all_2p"] = br(r2h["Q_targets"][1], 1)
    v["reg_tol_pct"] = br(100 * r1m["regulators"]["tol"], 0)
    v["Q_micro_low_1p"] = br(r1m["Q_targets"][0] * (1 - r1m["regulators"]["tol"]), 1)
    v["Q_pernas_low_1p"] = br(r1m["Q_pernas_lpm"] * (1 - r1m["regulators"]["tol"]), 1)
    v["T_lock"] = br(S.T_LOCK, 0)
    sps = sorted({x["heater_setpoint_C"] for x in grav})
    v["T_set_range"] = rng(sps[0], sps[-1], 0, "°C")
    trq = [x["heater_T_req_C"] for x in grav]
    v["T_req_range"] = rng(min(trq), max(trq), 2, "°C")
    v["heaters_adopted"] = ", ".join(sorted({short(x["heater"]) for (_, x, _) in C["cfg"].values()}))
    v["burn_116F"] = "45 min"
    tbx = [x["T_box_C"] for x in grav]
    v["T_box_range"] = rng(min(tbx), max(tbx), 1, "°C")
    tm = [r["T_mix"] for r in grav]
    v["T_mix_range"] = rng(min(tm), max(tm), 1, "°C")
    v["T_mix_1p"] = br(r1m["T_mix"], 1)
    v["T_mix_2p"] = br(r2m["T_mix"], 1)
    th2 = r2m["thermal"]
    v["T_arr_near_2p"] = br(th2["T_arr_near"], 1)
    v["T_arr_far_2p"] = br(th2["T_arr_far"], 1)
    v["s_mean_1p"] = br(r1m["thermal"]["s_mean"], 2)
    v["s_range_2p"] = rng(th2["s_min"], th2["s_max"], 2, "m")
    v["dT_drop_range"] = rng(min(r1m["thermal"]["dT_drop"], th2["dT_drop"]), max(r1m["thermal"]["dT_drop"], th2["dT_drop"]), 1, "K")
    v["d_drop_mm"] = br(r1m["thermal"]["d_drop_mm"], 1)
    dall = [d for r in grav for d in r["d_nozzles_mm"]]
    v["d_micro_range"] = rng(min(dall), max(dall), 2, "mm")
    v["d_micro_1p_low"] = br(r1m["arcs"][0]["d_mm"], 3)
    v["d_micro_1p_top"] = br(max(a["d_mm"] for a in r1m["arcs"]), 3)
    v["v_jet"] = br(r1m["v_jet"], 1)
    v["H_noz"] = br(S.Params().H_noz_design, 1)
    v["L_break"] = br(r1m["thermal"]["L_break_m"], 2)
    v["We_jet"] = br(r1m["thermal"]["We"], 0)
    v["Re_jet"] = br(r1m["thermal"]["Re_jet"], 0)
    dzs = [d for r in grav for d in r["d_zone_mm"].values()]
    v["d_zone_range"] = rng(min(dzs), max(dzs), 2, "mm")
    # 3.5 velocidades e golpe
    vm = [r["checks"]["v_max"] for r in grav]
    v["v_max_range"] = rng(min(vm), max(vm), 2, "m/s")
    hj = [h["dp_joukowsky_kPa"] for r in grav for h in r["checks"]["hammer"]]
    h01 = [max(h["dp_kPa"] for h in r["checks"]["hammer"]) for r in grav]
    tcm = [max(h["t_close_min_s"] for h in r["checks"]["hammer"]) for r in grav]
    h1 = [max(h["dp_1s_kPa"] for h in r["checks"]["hammer"]) for r in grav]
    v["hammer_jouk"] = rng(min(hj), max(hj), 0, "kPa")
    v["hammer_01"] = rng(min(h01), max(h01), 0, "kPa")
    v["hammer_tmin"] = rng(min(tcm), max(tcm), 2, "s")
    v["hammer_1s"] = rng(min(h1), max(h1), 0, "kPa")
    h1e = [max(h["dp_1s_eff_kPa"] for h in r["checks"]["hammer"]) for r in grav]
    hse = [max(h["dp_spec_eff_kPa"] for h in r["checks"]["hammer"]) for r in grav]
    tcr = [max(h["t_close_req_s"] for h in r["checks"]["hammer"]) for r in grav]
    v["hammer_1s_eff"] = rng(min(h1e), max(h1e), 0, "kPa")
    v["hammer_spec_eff"] = rng(min(hse), max(hse), 0, "kPa")
    v["hammer_treq"] = rng(min(tcr), max(tcr), 2, "s")
    v["t_close_spec"] = br(S.Params().t_close_s, 0)
    v["michaud_factor"] = br(S.Params().michaud_factor, 1)
    v["dp_tafr_trip"] = rng(min(r["checks"]["dp_tafr_trip_kPa"] for r in grav), max(r["checks"]["dp_tafr_trip_kPa"] for r in grav), 0, "kPa")
    # R3: corte termoativado, transitorio, desligamento por vazao baixa
    tm_ = H.TAFR_MODELS[S.Params().tafr_model]
    v["tafr_model"] = S.Params().tafr_model
    v["tafr_T"] = f"{br(tm_['T_act_C'], 1)} ± {br(tm_['T_tol_K'], 1)} °C"
    v["tafr_trip_high"] = br(tm_["T_act_C"] + tm_["T_tol_K"], 1)
    v["tafr_qmax"] = br(tm_["q_max_lpm"], 1)
    v["tafr_dp_bar"] = br(tm_["dp_qmax_bar"], 2)
    v["tafr_margin"] = br(min(r["tafr"]["margin_K"] for r in grav), 1)
    nt = [r["tafr"]["n_total"] for r in grav]
    v["tafr_n_range"] = f"{min(nt)} a {max(nt)}"
    tdp = [e["dp_max_mca"] for r in grav for e in r["tafr"]["branches"].values()]
    v["tafr_dp_range"] = rng(min(tdp), max(tdp), 2, "mca")
    tpk = [r["transient"]["T_peak_step_C"] for r in grav]
    v["transient_peak_range"] = rng(min(tpk), max(tpk), 0, "°C")
    vh = [r["transient"]["V_hot_L"] for r in grav]
    v["transient_V_range"] = rng(min(vh), max(vh), 1, "L")
    v["t_stab"] = br(S.HEATER_T_STAB_S, 0)
    v["q_off"] = br(S.HEATER_Q_OFF_LPM, 1)
    qmn = [r["checks"]["heater_q_min_any_lpm"] for r in grav]
    v["q_heater_min_range"] = rng(min(qmn), max(qmn), 1, "L/min")
    v["relief_full_open_bar"] = br(S.Params().relief_set_bar * (1 + H.RELIEF_OVERPRESSURE), 2)
    # bomba / estatica
    ps = [r["p_set_bar"] for r in grav]
    v["p_set_range"] = rng(min(ps), max(ps), 1, "bar")
    stn = [r["checks"]["static_normal_mca"] for r in grav]
    v["static_normal_range"] = rng(min(stn), max(stn), 1, "mca")
    v["static_max"] = br(max(r["checks"]["static_max_mca"] for r in grav), 1)
    stf = sorted({round(r["checks"]["static_failure_no_prv_mca"], 1) for r in grav})
    v["static_fail_range"] = rng(stf[0], stf[-1], 1, "mca")
    v["prv_set_bar"] = br(S.Params().prv_set_bar, 1)
    v["relief_set_bar"] = br(S.Params().relief_set_bar, 1)
    v["static_prv_fail"] = br(max(r["checks"]["static_prv_fail_mca"] for r in grav), 1)
    v["static_relief"] = br(max(r["checks"]["static_relief_mca"] for r in grav), 1)
    dr = [r["checks"]["prv_drop_fail_bar"] for r in grav]
    v["prv_drop_fail"] = rng(min(dr), max(dr), 2, "bar")
    pw = [r["checks"]["pump_P_hid_W"] for r in grav]
    v["pump_Phid_range"] = rng(min(pw), max(pw), 0, "W")
    v["pump_P2"] = br(H.CP_PUMP_META[next(iter(H.CP_PUMPS))]["P2_W"], 0)
    v["pump_H0_est"] = br(H.CP_PUMP_META[next(iter(H.CP_PUMPS))]["H0_est"], 1)
    v["pumps_adopted"] = ", ".join(sorted({r["pump"] for r in grav}))
    npsh = [r["checks"]["NPSHa"] for r in grav]
    v["npsh_range"] = rng(min(npsh), max(npsh), 1, "m")
    thr = [S.gravity_threshold(S.Params(persons=pe, mode=m, supply=s))["z_tank_min"]
           for pe in (1, 2) for m in ("micro", "hibrido") for s in ("gravidade",)]
    thr_r = [S.gravity_threshold(S.Params(persons=pe, mode=m, supply="rede"))["z_tank_min"]
             for pe in (1, 2) for m in ("micro", "hibrido")]
    v["z_tank_min_range"] = rng(min(thr), max(thr), 1, "m")
    v["p_rede_min_range"] = rng(min(thr_r), max(thr_r), 1, "mca")
    # 4.3/4.4 termica da linha e espera
    lw = [r["line_loss_W"] for r in grav]
    ld = [r["dT_line"] for r in grav]
    v["line_loss_range"] = rng(min(lw), max(lw), 0, "W")
    v["line_dT_range"] = rng(min(ld), max(ld), 2, "K")
    w1, w2 = r1m["warmup"], r2h["warmup"]
    v["warm_1p_t"] = rng(w1["t_min_s"], w1["t_max_s"], 1, "s")
    v["warm_1p_V"] = rng(w1["waste_min_L"], w1["waste_max_L"], 1, "L")
    v["warm_2p_t"] = rng(w2["t_min_s"], w2["t_max_s"], 1, "s")
    v["warm_2p_V"] = rng(w2["waste_min_L"], w2["waste_max_L"], 1, "L")
    hp1 = PIPES[r1m["pipes"]["hot"]]
    v["hot_pipe_1p"] = r1m["pipes"]["hot"]
    a = TH.warmup(hp1, 4.0, r1m["Q_all_lpm"], r1m["heater_setpoint_C"], 20.0, 5.0, ins=TH.Insulation())["waste_max_L"]
    b = TH.warmup(hp1, 14.0, r1m["Q_all_lpm"], r1m["heater_setpoint_C"], 20.0, 5.0, ins=TH.Insulation())["waste_max_L"]
    v["waste_per_m"] = br((b - a) / 10.0, 2)
    E = [r["warmup"]["E_line_kJ"] for r in grav]
    v["E_line_range"] = rng(min(E) / 1e3, max(E) / 1e3, 1, "MJ")
    tau = [r["warmup"]["tau_cool_min"] for r in grav]
    v["tau_range"] = rng(min(tau), max(tau), 0, "min")
    # 4.6 gas
    v["eta_glp"] = br(S.eta_pci("GLP"), 3)
    v["eta_gn"] = br(S.eta_pci("GN"), 3)
    v["pcs_pci_glp"] = br(S.eta_pci("GLP") / 0.86, 3)
    v["P_E27"] = br(next(h for h in S.HEATERS if "E271" in h.name).P_util("GLP") / 1e3, 1)
    v["dPdTf"] = br((TH.power_heat(r1m["Q_all_lpm"], 16.0, r1m["T_mix"]) - TH.power_heat(r1m["Q_all_lpm"], 17.0, r1m["T_mix"])) / 1e3, 2)
    # tabela resumo de cenarios (aquecedor, bomba, potencia, gas por banho)
    rows = []
    for x in (r1m, r1h, r2m, r2h):
        rows.append(f"| {x['label']} | {x['n_heaters']}x {short(x['heater'])} @ {x['heater_setpoint_C']:.0f} °C | 1x {x['pump']} @ {br(x['p_set_bar'], 1)} bar | "
                    f"{br(x['P_req_kW'], 1)} | {br(x['gas_total']['qty'], 3)} {x['gas_total']['unit']} | R$ {br(x['gas_total']['cost'], 2)} |")
    v["__tabela_cenarios"] = "\n".join(["| cenario | aquecedor(es) | pressurizador | P req [kW] | gas/banho (inverno) | custo |",
                                         "|---|---|---|---|---|---|"] + rows)
    # dosador / torso
    D1 = doser_for(r1m)
    env1, ok1, tol = doser_envelope(r1m, D1)
    D2 = doser_for(r2m)
    env2, ok2, _ = doser_envelope(r2m, D2)
    v["dos_Q_1p"] = br(D1.d.Q_ref_Lmin, 1)
    v["dos_Q_2p"] = br(D2.d.Q_ref_Lmin, 1)
    v["dos_dt_1p"] = br(D1.v.dt * 1e3, 2)
    v["dos_dt_2p"] = br(D2.v.dt * 1e3, 2)
    v["dos_beta_1p"] = br(D1.v.beta, 3)
    v["dos_qmax_1p"] = br(DS.lmin(D1.d.q_max_ref) * 1e3, 1)
    v["dos_qmax_2p"] = br(DS.lmin(D2.d.q_max_ref) * 1e3, 0)
    v["dos_dmax_1p"] = br(D1.delta_prof[-1] * 1e3, 3)
    v["dos_dmax_2p"] = br(D2.delta_prof[-1] * 1e3, 3)
    v["dos_perm_kPa_1p"] = br(D1.v.dp_perm(D1.d.Q_ref) / 1e3, 1)
    v["dos_range_1p"] = rng(env1["q_valid"][0], env1["q_valid"][1], 1, "L/min")
    v["dos_range_2p"] = rng(env2["q_valid"][0], env2["q_valid"][1], 1, "L/min")
    v["dos_prange_1p"] = rng(env1["p_at_qlo_Pa"] / 1e5, env1["p_at_qhi_Pa"] / 1e5, 2, "bar")
    v["dos_band_1p"] = rng(D1.d.Q_ref_Lmin * (1 - tol), D1.d.Q_ref_Lmin * (1 + tol), 2, "L/min")
    v["dos_band_ok_1p"] = "sim" if ok1 else "NÃO"
    v["dos_band_ok_2p"] = "sim" if ok2 else "NÃO"
    v["dos_pn_1p"] = br(r1m["torso"]["micro"]["p_nozzle_bar"], 2)
    v["dos_pn_2p"] = br(r2m["torso"]["micro"]["p_nozzle_bar"], 2)
    v["dos_dpv_lo"] = br(D1.v.dp(env1["q_valid"][0] * DS.LMIN) / 1e3, 1)
    v["torso_z_1p"] = rng(min(g.z for g in lay1["micro"] if g.zone == "torso"), max(g.z for g in lay1["micro"] if g.zone == "torso"), 2, "m")
    v["torso_narcs_1p"] = str(len([g for g in lay1["micro"] if g.zone == "torso"]))
    tv = r1m["torso"]["micro"]
    v["torso_dh_ec"] = br(tv["dp_ec_mca"], 2)
    v["torso_dh_vent"] = br(tv["dp_venturi_perm_mca"], 2)
    v["torso_dh_smix"] = br(tv["dp_static_mixer_mca"], 2)
    v["torso_dh_avb"] = br(tv["dp_avb_mca"], 2)
    pg1, pg2 = r1m["purge"], r2m["purge"]
    pr1 = S.torso_purge_range(C["cfg"][("espiral_1p", "micro")][0], C["cfg"][("espiral_1p", "micro")][1])
    pr2 = S.torso_purge_range(C["cfg"][("espiral_2p", "micro")][0], C["cfg"][("espiral_2p", "micro")][1])
    v["purga_faixa_1p"] = rng(pr1["V_nom_L"], pr1["V_cons_L"], 1, "L")
    v["purga_faixa_2p"] = rng(pr2["V_nom_L"], pr2["V_cons_L"], 1, "L")
    v["purga_tproc_1p"] = br(pr1["t_procedimento_s"], 0)
    v["purga_tproc_2p"] = br(pr2["t_procedimento_s"], 0)
    v["purga_Vproc_1p"] = br(pr1["V_procedimento_L"], 1)
    v["purga_Recons_1p"] = br(pr1["Re_min_cons"], 0)
    v["purga_V_1p"] = br(pg1["V_total_L"], 2)
    v["purga_V_2p"] = br(pg2["V_total_L"], 2)
    v["purga_t_1p"] = br(pg1["t_s"], 0)
    v["purga_t_2p"] = br(pg2["t_s"], 0)
    v["purga_Vline_1p"] = br(pg1["V_line_L"], 3)
    v["purga_pistao_1p"] = br(pg1["V_pistao_L"], 2)
    v["purga_disp_1p"] = br(pg1["V_dispersao_L"], 2)
    v["purga_stub_1p"] = br(pg1["V_stub_L"], 2)
    v["purga_pocket_1p"] = br(pg1["V_pocket_L"], 3)
    v["purga_Lstub_mm"] = br(pg1["L_stub_mm"], 1)
    v["purga_tstub_1p"] = br(pg1["t_stub_s"], 1)
    v["purga_Re_1p"] = br(pg1["Re_min"], 0)
    v["purga_kappa"] = br(pg1["kappa"], 2)
    v["stub_diff_6cm_dias"] = br(DS.stub_diffusion_time(2000, 1, 0.06) / 86400, 0)
    v["purga_ideal"] = br(DS.flush_plan(2000, 1, 7)["V_total_L"], 2)
    v["purga_ln2N"] = br(DS.manifold_washout_factor(7), 3)
    v["purga_HN"] = br(DS.manifold_plug_factor(7), 3)
    lz = DS.ZoneLine()
    v["purga_cont_vs_disc"] = br(math.log(2) - 0.5772156649, 3)
    # CIP
    c1, c2 = C["cfg"][("espiral_1p", "hibrido")][1]["cip"], C["cfg"][("espiral_2p", "hibrido")][1]["cip"]
    v["cip_V_1p"] = br(c1["V_solucao_total_L"], 0)
    v["cip_m_1p"] = br(c1["m_acido_total_g"], 0)
    v["cip_CaCO3_1p"] = br(c1["CaCO3_capacity_g"], 0)
    v["cip_V_2p"] = br(c2["V_solucao_total_L"], 0)
    v["cip_m_2p"] = br(c2["m_acido_total_g"], 0)
    v["cip_balde_1p"] = br(c1["V_balde_L"], 0)
    v["cip_balde_2p"] = br(c2["V_balde_L"], 0)
    v["cip_Q_bomba"] = rng(c1["Q_bomba_servico_lpm"], c2["Q_bomba_servico_lpm"], 0, "L/min")
    v["cip_H_bomba"] = rng(c1["H_bomba_servico_mca"], c2["H_bomba_servico_mca"], 0, "mca")
    v["cip_enx_1p"] = br(c1["V_enxague_total_L"], 1)
    v["cip_pH"] = br(c1["pH"], 2)
    # T3: razao anel1/serie (mesma grandeza, M2)
    rows = [r for r in S.manifold_study(Ns=(16,)) if r["N"] == 16]
    ob = [r["anel1_dH"] / r["serie_dH"] for r in rows]
    of = [r["anel1_dHf"] / r["serie_dHf"] for r in rows]
    v["t3_obs_bicos"] = rng(min(ob), max(ob), 3)
    v["t3_obs_alim"] = rng(min(of), max(of), 3)
    v["t3_teo_bicos_m2"] = br(sum(j**2 for j in range(1, 8)) / sum(j**2 for j in range(1, 16)), 3)
    v["t3_teo_bicos_m175"] = br(sum(j**1.75 for j in range(1, 8)) / sum(j**1.75 for j in range(1, 16)), 3)
    v["t3_teo_alim_m2"] = br(H.manifold_dH_discrete(16, "anel1") / H.manifold_dH_discrete(16, "serie"), 3)
    v["t3_teo_alim_m175"] = br(H.manifold_dH_discrete(16, "anel1", 1.75) / H.manifold_dH_discrete(16, "serie", 1.75), 3)
    # M1: divisao entre arcos com a tolerancia dos reguladores (mesmo hardware)
    p1 = C["cfg"][("espiral_1p", "micro")][0]
    sens = max(S.arc_split_sensitivity(p1, r1m), S.arc_split_sensitivity(C["cfg"][("espiral_2p", "micro")][0], r2m))
    tol = r1m["regulators"]["tol"]
    v["arc_split_pct"] = br(100 * sens * tol, 1)
    return v


def blocks():
    """Tabelas da memoria do dosador geradas do modelo (blocos <!-- b:... -->)."""
    C = compute()
    fuel = S.Params().fuel
    _, r1m, _ = _t7(C, 1, "micro", fuel=fuel)
    _, r2m, _ = _t7(C, 2, "micro", fuel=fuel)
    D = doser_for(r1m)
    d = D.d
    b = {}
    # 1.4 c(theta, Q)
    Qs = (3, 5, 7, 10, 14, 20)
    lines = ["| θ \\ Q [L/min] | " + " | ".join(str(q) for q in Qs) + " |", "|---|" + "---|" * len(Qs)]
    for th in (10, 20, 34, 47, 60):
        lines.append(f"| {th}° | " + " | ".join(f"{D.c_ppm_Lmin(th, q):.0f}" for q in Qs) + " |")
    b["dose_tabela"] = "\n".join(lines)
    # 1.3 projeto numerico
    env, ok, tol = doser_envelope(r1m, D)
    D2 = doser_for(r2m)
    rows = [("$Q_\\text{ref}$ (vazão REGULADA do torso)", f"{br(d.Q_ref_Lmin, 1)} L/min (±{br(100*tol, 0)} % do regulador)", "scenarios.py"),
            ("Venturi", f"DN15 (D₁ = 15 mm), garganta **Ø{br(D.v.dt*1e3, 2)} mm**, β = {br(D.v.beta, 3)}, $C_v$ = {br(D.v.Cv, 3)}", "[CALC]"),
            ("$\\Delta p_v$", f"{br(D.v.dp(d.Q_ref)/1e3, 1)} kPa em $Q_\\text{{ref}}$; {br(D.v.dp(3*DS.LMIN)/1e3, 2)} kPa a 3 L/min", "[CALC]"),
            ("Perda permanente (no grafo hidráulico)", f"{br(D.v.dp_perm(d.Q_ref)/1e3, 2)} kPa em $Q_\\text{{ref}}$", "[CALC/HIPÓTESE λ = 0,15]"),
            ("Pressão nos bicos do torso (hidráulica)", f"{br(r1m['torso']['micro']['p_nozzle_bar'], 2)} bar; entrada do venturi {br(r1m['torso']['micro']['p_venturi_in_bar'], 2)} bar", "[CALC, scenarios]"),
            ("$q_\\text{max}$", f"{br(DS.lmin(d.q_max_ref)*1e3, 1)} mL/min de diluído para {br(d.c_max_ppm, 0)} ppm", "[CALC]"),
            ("Agulha", f"Ø4 h5, ranhura V 90°, curso útil {br(d.stroke*1e3, 1)} mm, $\\delta_\\text{{max}}$ = **{br(D.delta_prof[-1]*1e3, 3)} mm**", "[CALC]"),
            ("Came", f"arquimediano, $z = {br(d.k_cam()*1e3, 4)}\\,\\text{{mm/°}}\\,(\\theta-{br(d.theta_0, 0)}°)$", "[CALC]"),
            ("$Re$ na agulha", f"{D.Re_needle(10, d.Q_ref):.0f} (θ = 10°) a {D.Re_needle(60, d.Q_ref):.0f} (θ = 60°) em $Q_\\text{{ref}}$", "[CALC]"),
            ("Configuração 2p", f"Q_ref = {br(D2.d.Q_ref_Lmin, 1)} L/min: garganta Ø{br(D2.v.dt*1e3, 2)} mm, $q_\\text{{max}}$ = {br(DS.lmin(D2.d.q_max_ref)*1e3, 0)} mL/min, δ_max = {br(D2.delta_prof[-1]*1e3, 3)} mm (outro inserto e outra agulha)", "[CALC]")]
    b["dos_projeto"] = "\n".join(["| Grandeza | Valor | Rótulo |", "|---|---|---|"] + [f"| {a} | {c} | {e} |" for a, c, e in rows])
    # 8.3 faixa valida
    env2, ok2, _ = doser_envelope(r2m, D2)
    rows = [("Vazão do torso (1p)", f"**{rng(env['q_valid'][0], env['q_valid'][1], 1, 'L/min')}** (dose: erro ≤ 6 % em todos os detentes; limite superior: 2 bar nos bicos). O regulador entrega {br(d.Q_ref_Lmin, 1)} L/min ± {br(100*tol, 0)} % = {rng(d.Q_ref_Lmin*(1-tol), d.Q_ref_Lmin*(1+tol), 2, 'L/min')}: dentro da faixa? **{'sim' if ok else 'NÃO'}**", "[CALC, `zone_dose_envelope`; vazão e pressão de `scenarios.design()['torso']`]"),
            ("Pressão nos bicos do torso", f"{rng(env['p_at_qlo_Pa']/1e5, env['p_at_qhi_Pa']/1e5, 2, 'bar')} na faixa acima ({br(r1m['torso']['micro']['p_nozzle_bar'], 2)} bar na vazão regulada; lei p ∝ Q²)", "[CALC]"),
            ("Vazão do torso (2p, outro inserto e agulha)", f"{rng(env2['q_valid'][0], env2['q_valid'][1], 1, 'L/min')}; regulada {br(D2.d.Q_ref_Lmin, 1)} L/min a {br(r2m['torso']['micro']['p_nozzle_bar'], 2)} bar; dentro? **{'sim' if ok2 else 'NÃO'}**", "[CALC]"),
            ("Δp do venturi no limite inferior", f"{br(D.v.dp(env['q_valid'][0]*DS.LMIN)/1e3, 1)} kPa", "[CALC]")]
    b["dos_faixa"] = "\n".join(["| Grandeza | Faixa | Rótulo |", "|---|---|---|"] + [f"| {a} | {c} | {e} |" for a, c, e in rows])
    # 8.5 tabela de verificacao
    lines = ["| Detente | θ | c esperado [ppm de produto] | q [mL/min de diluído] | consumo em 120 s [g] (Q_ref) |", "|---|---|---|---|---|"]
    rho_a = DS.rho_additive(d.phi, d.T_add_ref, d.prod)
    for i, th in enumerate(DS.detents(d)):
        q = D.q(th, d.Q_ref)
        lab = str(i + 1) if th < d.theta_max else "máx."
        lines.append(f"| {lab} | {th:.0f}° | {D.c_ppm(th, d.Q_ref):.0f} | {br(DS.lmin(q)*1e3, 1)} | {br(DS.lmin(q)*2*rho_a, 1)} |")
    b["dos_campo"] = "\n".join(lines)
    # 2.3 jatos (rho_ar de BH)
    lines = ["| p_bico [bar] | v [m/s] | d [mm] | We_l | We_g (ρ_ar BH) | Re | Oh | regime | D_gota [mm] | We_gota → quebra 2ª? |",
             "|---|---|---|---|---|---|---|---|---|---|"]
    for pb in (0.2, 0.5, 1.0, 2.0, 3.0, 4.0):
        a = FO.assess(1000, 1.0, pb * 1e5)
        sec = a["secondary"]
        lines.append(f"| {br(pb, 1)} | {br(a['v'], 1)} | {br(a['d_jet']*1e3, 2)} | {a['We_l']:.0f} | {br(a['We_g'], 1)} | {a['Re']:.0f} | "
                     f"{br(a['Oh'], 4)} | {a['regime']} | {br(a['D_drop']*1e3, 2)} | {br(sec['We_d'], 1)}, {'**sim**' if sec['breaks'] else 'não'} |")
    b["jatos"] = "\n".join(lines)
    return b


# ------------------------------------------------------------------ injecao nos documentos
MARK_A = re.compile(r"<!-- a:([\w\-]+) -->(.*?)<!-- /a -->", re.S)
MARK_B = re.compile(r"<!-- b:([\w\-]+) -->\n(.*?)\n<!-- /b -->", re.S)
ANEXO = "## Anexo A: tabelas geradas por `model/report.py`"


def render_markers(txt: str, vals: dict, blks: dict) -> str:
    def fa(m):
        k = m.group(1)
        if k not in vals:
            raise KeyError(f"marcador desconhecido a:{k}")
        return f"<!-- a:{k} -->{vals[k]}<!-- /a -->"

    def fb(m):
        k = m.group(1)
        src = blks if k in blks else {kk[2:]: vv for kk, vv in vals.items() if kk.startswith("__")}
        if k not in src:
            raise KeyError(f"bloco desconhecido b:{k}")
        return f"<!-- b:{k} -->\n{src[k]}\n<!-- /b -->"
    return MARK_B.sub(fb, MARK_A.sub(fa, txt))


def doc_paths(root=None):
    root = root or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    return sorted(glob.glob(os.path.join(root, "docs", "*.md"))) + [os.path.join(root, "README.md")]


def annex_text() -> str:
    return "\n".join(main(out=[])).lstrip("\n")


def inject(doc_path: str, marker: str = ANEXO):
    """Regenera o Anexo A de doc_path e todos os marcadores de docs/*.md e README.md."""
    with open(doc_path, encoding="utf-8") as fh:
        txt = fh.read()
    head = txt[: txt.index(marker)]
    annex = annex_text()            # calcula ANTES de abrir para escrita (falha nao trunca o documento)
    vals, blks = auto_values(), blocks()
    new = render_markers(head, vals, blks) + marker + "\n\n" + annex + "\n"
    with open(doc_path, "w", encoding="utf-8") as fh:
        fh.write(new)
    for pth in doc_paths(os.path.dirname(os.path.dirname(os.path.abspath(doc_path)))):
        with open(pth, encoding="utf-8") as fh:
            t = fh.read()
        n = render_markers(t, vals, blks)
        if n != t:
            with open(pth, "w", encoding="utf-8") as fh:
                fh.write(n)


def configure_from_toml(path=None):
    """Le o config.toml (mesma traducao do CLI) e configura os cenarios."""
    import chuveiro_cli
    cfg = chuveiro_cli.load_config(path)
    S.configure({k: v for k, v in cfg.items() if not k.startswith("_")})
    return cfg


if __name__ == "__main__":
    import sys
    configure_from_toml()
    if len(sys.argv) > 2 and sys.argv[1] == "--inject":
        inject(sys.argv[2])
    else:
        main()

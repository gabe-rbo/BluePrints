"""
draw_hidraulico.py - esquema hidraulico (SVG) por configuracao: drawings/hidraulico_<config>.svg

Mostra: caixa/rede -> pressurizador de pressao constante -> VRP + alivio -> aquecedor(es) travado(s) em 45 C
(sem misturador, revisao N1) -> registro geral -> DIST (linha principal) -> ramais PERNAS e TORSO (reguladores a montante do carretel de CIP;
no torso: registro de servico, EC, venturi do dosador, misturador estatico, AVB no ponto alto) e zonas do hibrido;
unidade de CIP desconectada da rede e a rede de gas. Os rotulos (modelos, vazoes, diametros) vem do
projeto do cenario HIBRIDO (`scenarios.design`), entao o desenho muda com o config.toml.

Uso: python draw_hidraulico.py [pasta_saida]
"""
from __future__ import annotations

import os
import re
from xml.sax.saxutils import escape

import scenarios as S

CONFIGS = ("espiral_1p", "espiral_2p", "cilindro_porta_1p", "cilindro_porta_2p")
W, Hh = 1500, 1000
C = dict(cold="#1f6fb5", hot="#c0392b", mix="#7b4fa0", gas="#d4a017", cip="#2e8b57", dos="#e67e22", ink="#222", box="#f4f6f8")


class Svg:
    def __init__(self):
        self.o = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {Hh}" font-family="Helvetica,Arial,sans-serif" font-size="12">',
                  '<defs><marker id="a" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">'
                  '<path d="M0 0L10 5L0 10z" fill="context-stroke"/></marker></defs>',
                  f'<rect width="{W}" height="{Hh}" fill="white"/>']

    def box(self, x, y, w, h, lines, fill=None, stroke=None, bold=True):
        self.o.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="6" fill="{fill or C["box"]}" stroke="{stroke or C["ink"]}" stroke-width="1.4"/>')
        for i, t in enumerate(lines):
            wt = ' font-weight="bold"' if (i == 0 and bold) else ""
            self.o.append(f'<text x="{x + w/2}" y="{y + 18 + 15*i}" text-anchor="middle"{wt}>{escape(t)}</text>')

    def line(self, pts, color, w=3, arrow=True, dash=None, label=None):
        d = " ".join(f"{x},{y}" for x, y in pts)
        da = f' stroke-dasharray="{dash}"' if dash else ""
        mk = ' marker-end="url(#a)"' if arrow else ""
        self.o.append(f'<polyline points="{d}" fill="none" stroke="{color}" stroke-width="{w}"{da}{mk}/>')
        if label:
            x, y = pts[len(pts)//2 - 1] if len(pts) > 2 else ((pts[0][0] + pts[-1][0]) / 2, (pts[0][1] + pts[-1][1]) / 2)
            self.text((pts[0][0] + pts[-1][0]) / 2, (pts[0][1] + pts[-1][1]) / 2 - 5, label, color)

    def text(self, x, y, t, color=None, size=11, anchor="middle", bold=False):
        wt = ' font-weight="bold"' if bold else ""
        self.o.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" fill="{color or C["ink"]}"{wt}>{escape(t)}</text>')

    def done(self):
        return "\n".join(self.o + ["</svg>"])


def draw(cfg: str, outdir: str):
    persons = 2 if cfg.endswith("2p") else 1
    p = S.Params(persons=persons, mode="hibrido", layout=cfg)
    r = S.design(p)
    lay = p.lay
    c = r["checks"]
    g = Svg()
    g.text(W/2, 26, f"Esquema hidraulico - {cfg} (hibrido; modo micro = zonas fechadas)  |  {p.fuel}, "
                    f"{'caixa a %.1f m' % p.z_tank if p.supply == 'gravidade' else 'rede %.0f mca' % p.p_rede_mca}, linha {p.L_line:g} m, reguladores {p.reg_type}",
           size=15, bold=True)
    g.text(W/2, 46, f"projeto {'OK' if r['ok'] else 'NAO ATENDE: ' + ','.join(c['failed'])}: Q micro {r['Q_micro_lpm']:.1f} / tudo aberto {r['Q_all_lpm']:.1f} L/min; "
                    f"aquecedor ajustado em {r['heater_setpoint_C']:.0f} C, TRAVADO em {p.T_lock:.0f} C no proprio aparelho; sem misturador central", size=12)
    # --- fonte, bomba, VRP
    g.box(20, 380, 130, 70, ["Caixa d'agua" if p.supply == "gravidade" else "Rede publica", f"nivel {p.z_tank:g} m" if p.supply == "gravidade" else f"{p.p_rede_mca:g} mca din."])
    g.line([(150, 415), (180, 415)], C["cold"])
    g.box(180, 380, 120, 70, ["Filtro Y", "registro", "retencao EA"], fill="#eef5fb")
    g.line([(300, 415), (330, 415)], C["cold"])
    pump = f"1x {r['pump']}" if r["pump"] else "sem bomba"
    g.box(330, 365, 190, 100, ["Pressurizador (inversor)", pump, f"pressao constante {r['p_set_bar']:.1f} bar" if r["p_set_bar"] else "-",
                               "area de servico"], fill="#e8f1fb")
    g.line([(520, 415), (550, 415)], C["cold"])
    prv = r["prv"]
    g.box(550, 375, 120, 80, ["VRP + alivio", prv["name"].replace("Resideo ", "") if prv else "-",
                              f"{prv['set_bar']:.1f} / {prv['relief_bar']:.1f} bar" if prv else "",
                              f"estatica <= {c['static_max_mca']:.1f} mca"], fill="#eef5fb")
    # --- derivacao fria/quente
    g.line([(670, 415), (700, 415)], C["cold"])
    g.line([(700, 415), (700, 250), (730, 250)], C["hot"])
    g.text(708, 340, "ramal quente", C["hot"], anchor="start")
    n, hn = r["n_heaters"], r["heater"].split(" (")[0]
    g.box(730, 210, 230, 80, [f"{n}x Aquecedor a gas", hn, f"{r['heater_P_util_kW']:.0f} kW uteis; ajuste {r['heater_setpoint_C']:.0f} C, trava {p.T_lock:.0f} C", "area de servico; painel sob tampa"],
          fill="#fbeaea", stroke=C["hot"])
    g.line([(960, 250), (1000, 250), (1000, 380)], C["hot"])
    g.text(1010, 320, f"linha quente isolada {r['pipes']['hot']} 13 mm, L={p.L_line:g} m", C["hot"], anchor="start", size=10)
    # --- gas
    g.box(730, 70, 230, 70, ["Rede de gas", f"{p.fuel}: regulador 2o estagio + registro", "ramal cobre + flexivel + ventilacao"], fill="#fff8e1", stroke=C["gas"])
    g.line([(845, 140), (845, 210)], C["gas"])
    g.box(1000, 70, 200, 60, ["Central de gas", "P45/granel ou GN (Gasmig)"], fill="#fff8e1", stroke=C["gas"])
    g.line([(1000, 100), (960, 100)], C["gas"])
    # --- misturador + registro geral + DIST (linha principal)
    g.box(1000, 380, 210, 70, ["Nicho tecnico (sem misturador)", f"ajuste travado {p.T_lock:.0f} C",
                               f"chega a {r['T_box_C']:.1f} C"], fill="#fbeaea", stroke=C["hot"])
    g.line([(1210, 415), (1250, 415)], C["mix"])
    g.box(1250, 380, 120, 70, ["Registro geral", "gaveta multivoltas", f">= {p.t_close_s:g} s; amortecedor"], fill="#f7f7f7")
    tf = (r.get("tafr") or {}).get("branches", {})
    tfn = lambda b: f"{tf[b]['n']}x corte ASSE 1062" if b in tf else ""
    if tf:
        g.text(1080, 352, f"cortes termoativados ASSE 1062 ({r['tafr']['model']},", C["hot"], size=10, anchor="start")
        g.text(1080, 366, f"{r['tafr']['trip_low_C']:.1f}-{r['tafr']['trip_high_C']:.1f} C) na entrada de cada ramal, independentes do aquecedor",
               C["hot"], size=10, anchor="start")
    g.line([(1370, 415), (1440, 415), (1440, 495)], C["mix"], arrow=False)
    g.box(1100, 495, 380, 40, [f"DIST - linha principal, inox 316L {r['pipes']['dist']} (dreno no ponto baixo)"], fill="#eef3f7", stroke=C["mix"])
    # --- zonas fortes (registro -> carretel de CIP -> bicos)
    zl = [("Teto", "teto"), ("Ombros", "ombros"), ("Diagonais", "diagonais")]
    for i, (nm, zn) in enumerate(zl):
        x = 1100 + i * 128
        g.line([(x + 60, 535), (x + 60, 560)], C["mix"], dash="6 3")
        ds = "/".join(f"{v:.2f}" for k, v in sorted(r["d_zone_mm"].items()) if k.startswith(zn))
        g.box(x, 560, 120, 75, [f"Reg. {nm}", tfn(zn), "carretel CIP", f"furo {ds} mm"], fill="#f7f7f7", bold=True)
    # --- ramais de microjatos
    regs = r["regulators"]["sets"]
    y0 = 660
    g.line([(1100, 515), (1060, 515), (1060, y0 + 10)], C["mix"], arrow=False)
    arcs = r["arcs"]
    # pernas
    g.box(880, y0 - 8, 170, 64, ["Ramal PERNAS", tfn("pernas"), "reg. " + "+".join(f"{q:g}" for q in regs["pernas"]) + " L/min", "-> carretel CIP"], fill="#e9f7ef", stroke=C["cip"], bold=True)
    g.line([(1060, y0 + 25), (1050, y0 + 25)], C["mix"])
    legs = [a for a in arcs if a["zone"] == "pernas"]
    for j, a in enumerate(sorted(legs, key=lambda a: -a["z"])):
        y = y0 + 60 + j * 30
        g.box(640, y, 230, 24, [f"pernas z={a['z']:.2f} m: {a['n']} bicos {a['d_mm']:.2f} mm"], fill="#f7f7f7", bold=False)
    g.line([(880, y0 + 25), (870, y0 + 25), (870, y0 + 60 + 30 * len(legs) - 18)], C["mix"], w=2, arrow=False)
    # torso
    ty = y0 + 60 + 30 * len(legs) + 10
    tq = r["torso"]["micro"]
    g.line([(1060, y0 + 10), (1060, ty + 30), (1050, ty + 30)], C["mix"])
    g.box(880, ty - 8, 170, 80, ["Ramal TORSO", "registro gaveta (servico)", tfn("torso"), "EC + reg. " + "+".join(f"{q:g}" for q in regs["torso"]) + " L/min", "-> carretel CIP"],
          fill="#fdf2e9", stroke=C["dos"], bold=True)
    g.line([(880, ty + 32), (840, ty + 32)], C["dos"])
    g.box(560, ty - 6, 280, 76, [f"Venturi do dosador (garganta {r['torso']['venturi_dt_mm']:.2f} mm)", f"perdas: EC {tq['dp_ec_mca']:.2f}; venturi {tq['dp_venturi_perm_mca']:.2f};",
                                 f"mist. estatico {tq['dp_static_mixer_mca']:.2f}; AVB {tq['dp_avb_mca']:.2f} mca", f"AVB no ponto alto (+{p.avb_rise:.2f} m)"],
          fill="#fdf2e9", stroke=C["dos"], bold=True)
    torso = [a for a in arcs if a["zone"] == "torso"]
    for j, a in enumerate(sorted(torso, key=lambda a: -a["z"])):
        y = ty + 80 + j * 30
        g.box(560, y, 280, 24, [f"TORSO z={a['z']:.2f} m: {a['n']} bicos {a['d_mm']:.2f} mm ({tq['p_nozzle_bar']:.2f} bar)"], fill="#fdf2e9",
              stroke=C["dos"], bold=False)
    # --- dosador e CIP desconectado
    g.box(250, ty - 6, 280, 76, ["Dosador mecanico (so no TORSO)", "keg 1,5 L + agulha ranhurada; sem eletricidade",
                                 f"Q regulada {r['torso']['Q_ref_lpm']:g} L/min; purga {r['purge']['V_total_L']:.1f}-{S.torso_purge_range(p, r)['V_cons_L']:.1f} L", "retencao dupla de injecao"],
          fill="#fdf2e9", stroke=C["dos"])
    g.line([(530, ty + 32), (560, ty + 32)], C["dos"])
    cip = r["cip"]
    g.box(20, 620, 360, 110, ["CIP: unidade de servico DESCONECTADA", f"balde {cip['V_balde_L']:.0f} L + bomba portatil {cip['Q_bomba_servico_lpm']:.0f} L/min @ {cip['H_bomba_servico_mca']:.0f} mca",
                              "plugue CHAVEADO + retencao: so acopla no soquete do ramo", "lado potavel = rosca G1/2 (nao acopla): sem ligacao possivel",
                              f"citrico 0,5 %: {cip['m_acido_total_g']:.0f} g/ciclo; enxague ate pH da entrada"], fill="#eaf6ee", stroke=C["cip"])
    g.line([(380, 675), (870, 675)], C["cip"], dash="8 4", label="mangueira de CIP (so durante o servico)")
    # --- legenda
    lg = [(C["cold"], "agua fria"), (C["hot"], f"agua aquecida (<= {p.T_lock:.0f} C)"), (C["mix"], "agua do banho (box)"), (C["gas"], "gas"),
          (C["dos"], "torso/dosador/AVB"), (C["cip"], "reguladores / CIP")]
    for i, (col, nm) in enumerate(lg):
        g.o.append(f'<rect x="{30 + i*170}" y="{Hh-25}" width="22" height="6" fill="{col}"/>')
        g.text(58 + i * 170, Hh - 18, nm, anchor="start", size=11)
    os.makedirs(outdir, exist_ok=True)
    path = os.path.join(outdir, f"hidraulico_{cfg}.svg")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(g.done())
    return path


def H_flow(q):
    return f"{q:g} L/min"


def draw_all(outdir="../drawings"):
    return [draw(c, outdir) for c in CONFIGS]


if __name__ == "__main__":
    import sys
    for pth in draw_all(sys.argv[1] if len(sys.argv) > 1 else "../drawings"):
        print(pth)

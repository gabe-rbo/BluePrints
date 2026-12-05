"""
bom.py - Lista de materiais consolidada (BOM), calculada por script a partir do projeto.

Todas as quantidades saem do resultado de `scenarios.design()` (bombas, aquecedores, tubos,
reguladores, bicos) e do layout de `geometry.build()` (comprimentos de arco, numero de bicos).
Nenhum total e digitado a mao: `build_all()` gera, por configuracao
(espiral_1p, espiral_2p, cilindro_porta_1p, cilindro_porta_2p) e por cenario (micro / hibrido):
    bom/bom.csv, bom/bom.json, bom/bom_<config>.csv

A ESTRUTURA ARQUITETONICA (vidro, alvenaria, laje, porta) fica FORA: aparece so como linha de
"interface" com os requisitos que ela precisa atender.

Precos: unitarios estimados em R$ (dez/2026). `fonte` traz a URL quando o preco foi lido numa
loja ou no catalogo do modelo; caso contrario vale "estimativa" (ordem de grandeza, a cotar).

Uso: python bom.py [pasta_saida]
"""
from __future__ import annotations

import csv
import json
import math
import os
import re
from typing import Dict, List

import hydraulics as H
import scenarios as S
import thermal as TH
from hydraulics import PIPES

CONFIGS = ("espiral_1p", "espiral_2p", "cilindro_porta_1p", "cilindro_porta_2p")
MODES = ("micro", "hibrido")
EST = "estimativa"
URL_TP820 = "https://www.lojadomecanico.com.br/produto/140205/33/619/pressurizador-de-agua-automatico-g2-180w-bivolt-komeco-tp820"

# preco de pressurizadores de pressao constante [R$] (estimativa: a cotar)
PUMP_PRICE = {"Schneider Subdrive Inline 1100": (4500.0, EST)}
PRV_PRICE = {"Resideo D06F DN20": (650.0, EST), "Resideo D06F DN25": (800.0, EST), "Resideo D06F DN40": (1500.0, EST)}

# preco de tubo inox 316L por metro, por nome do catalogo [R$/m] (estimativa)
SS_PRICE = {"SS10": 55.0, "SS12": 65.0, "SS15": 80.0, "SS18": 95.0, "SS22": 120.0, "SS28": 170.0}
PEX_PRICE = {"PEX16": 7.0, "PEX20": 10.0, "PEX25": 16.0, "PEX32": 26.0, "PEX40": 40.0}   # R$/m (estimativa)
CIP_CYCLES_PER_YEAR = 4      # trimestral (memoria do dosador 4.3)


class Ctx:
    """Contexto de um (configuracao, cenario): Params, resultado do projeto e quantidades derivadas."""

    def __init__(self, layout: str, mode: str, **kw):
        persons = 2 if layout.endswith("2p") else 1
        self.layout, self.mode = layout, mode
        self.p = S.Params(persons=persons, mode=mode, layout=layout, **kw)
        self.r = S.design(self.p)
        lay = self.p.lay
        self.lay = lay
        self.hyb = mode == "hibrido"
        self.n_arcs = len(lay["micro"])
        self.n_micro = sum(len(g.s) for g in lay["micro"])
        self.L_arcs = sum(max(g.s) - min(g.s) for g in lay["micro"])
        z_top_legs = max(g.z for g in lay["micro"] if g.zone == "pernas")
        z_top_torso = max(g.z for g in lay["micro"] if g.zone == "torso")
        # riser das pernas (piso -> arco mais alto) + pescoco do torso ate o AVB + descida ate o arco mais baixo do torso
        self.L_riser_legs = z_top_legs + 0.6
        self.L_torso_neck = 2 * (z_top_torso + self.p.avb_rise) - min(g.z for g in lay["micro"] if g.zone == "torso") + 0.6
        zg = lay["zones"]
        self.n_rain = sum(len(g.q) for g in zg["teto"] if g.sub == "teto:0.5")
        self.n_ring = sum(len(g.q) for g in zg["teto"] if g.sub == "teto:0.8")
        self.n_teto_disc = len({g.name.split(":")[0] for g in zg["teto"]})
        self.n_ombros = sum(len(g.q) for g in zg["ombros"])
        self.n_diag = sum(len(g.q) for g in zg["diagonais"])
        self.n_zone_arcs = len(zg["ombros"]) + len(zg["diagonais"])
        self.L_zone_arcs = sum(max(g.s) - min(g.s) for z in ("ombros", "diagonais") for g in zg[z])
        self.pump = self.r["pump"]
        self.n_pump = 1 if self.pump else 0
        self.n_heat = self.r["n_heaters"]
        self.heater = next(h for h in S.HEATERS if h.name == self.r["heater"])
        fuel = self.p.fuel
        self.gas_max = self.n_heat * self.heater.P_util(fuel) / (S.eta_pci(fuel) * TH.FUELS[fuel].PCI) * 3600  # kg/h ou m3/h
        self.reg_sets = self.r["regulators"]["sets"] if self.r["regulators"] else {}
        self.pipes = self.r["pipes"]
        # furos dos microjatos: um diametro por arco, agrupados (0,01 mm)
        self.d_micro = {}
        for a in self.r["arcs"]:
            k = round(a["d_mm"], 2)
            self.d_micro[k] = self.d_micro.get(k, 0) + a["n"]
        self.branches = ["pernas", "torso"] + (["teto", "ombros", "diagonais"] if self.hyb else [])


def cut(L, f=1.10):
    return math.ceil(L * f * 10) / 10.0


# ---------------------------------------------------------------- definicao dos itens
def items(c: Ctx) -> List[Dict]:
    p, r = c.p, c.r
    I: List[Dict] = []

    def add(id_, sub, item, spec, mat, qty, un, price, src=EST, obs="", hyb=False, nonzero=True):
        if qty is None or (nonzero and qty == 0):
            return
        I.append(dict(id=id_, subsistema=sub, item=item, especificacao=spec, material=mat, quantidade=qty, unidade=un,
                      solo_hibrido=hyb, preco_unit_brl=price, preco_fonte=src, observacao=obs))

    pk = c.pipes
    dz = r["d_zone_mm"]
    # ------------------------------------------------------- estrutura, arcos, bicos (inox) - a jusante do CIP: so inox/silicone/EPDM
    add("E01", "estrutura/arcos", "Arco de microjatos (tubo)", f"inox 316L Ø12,7x1,0 (DI 10,7), {c.n_arcs} alturas, +10 % de corte", "Inox 316L",
        cut(c.L_arcs), "m", SS_PRICE["SS12"], obs="comprimento desenvolvido dos arcos (geometry.py)")
    add("E02", "estrutura/arcos", "Arco das zonas ombros+diagonais (tubo)", "inox 316L Ø12,7x1,0, alimentado pelo centro", "Inox 316L",
        cut(c.L_zone_arcs), "m", SS_PRICE["SS12"], hyb=True)
    add("E03", "estrutura/arcos", "Distribuidor DIST (linha principal)", f"inox 316L {pk['dist']}, {p.L_dist} m + 10 %", "Inox 316L", cut(p.L_dist), "m",
        SS_PRICE[pk["dist"]], obs="dreno no ponto baixo (item H20)")
    add("E04", "estrutura/arcos", "Riser do ramal das pernas", f"inox 316L {pk['riser']}, alimentacao no centro dos arcos", "Inox 316L",
        cut(c.L_riser_legs), "m", SS_PRICE[pk["riser"]])
    add("E04b", "estrutura/arcos", "Pescoco + descida do ramal do torso (ate o AVB e de volta aos arcos)",
        f"inox 316L {pk['riser']}; ponto alto {p.avb_rise:.2f} m acima do bico mais alto do torso", "Inox 316L",
        cut(c.L_torso_neck), "m", SS_PRICE[pk["riser"]])
    for i, (d, n) in enumerate(sorted(c.d_micro.items())):
        add(f"E05{chr(97 + i)}", "estrutura/arcos", f"Ponta de microjato Ø{d:.2f} mm",
            f"furo Ø{d:.2f} mm (um diametro por arco, T7c), l/d ~ 2, Cd medido em bancada [P-3]", "Inox 316 (ou ponta de silicone)",
            n, "un", 6.0, obs=f"{p.q_scale_micro:.2f} L/min nominal por bico (vazao do ramal fixada pelos reguladores)")
    add("E06", "estrutura/arcos", "Bico de chuva do teto (disco)", f"furo Ø{dz.get('teto:0.5', 0):.3f} mm, 0,5 L/min, cone 30 graus", "Inox 316",
        c.n_rain, "un", 6.0, hyb=True)
    add("E06b", "estrutura/arcos", "Bico do anel do teto (ombros)", f"furo Ø{dz.get('teto:0.8', 0):.3f} mm, 0,8 L/min, cone 40 graus", "Inox 316",
        c.n_ring, "un", 6.0, hyb=True)
    add("E07", "estrutura/arcos", "Disco/coletor de chuva do teto", "inox 316L, perda interna desprezivel [H-HID-2]", "Inox 316L", c.n_teto_disc, "un", 350.0, hyb=True)
    add("E08", "estrutura/arcos", "Bico de ombros", f"furo Ø{dz.get('ombros:1', 0):.3f} mm, 1,0 L/min", "Inox 316", c.n_ombros, "un", 6.0, hyb=True)
    add("E09", "estrutura/arcos", "Bico de diagonais", f"furo Ø{dz.get('diagonais:1', 0):.3f} mm, 1,0 L/min", "Inox 316", c.n_diag, "un", 6.0, hyb=True)
    add("E10", "estrutura/arcos", "Te de compressao no riser (1 por arco de microjato)", "inox 316, Ø12,7 / Ø" + pk["riser"][2:], "Inox 316", c.n_arcs, "un", 38.0)
    add("E11", "estrutura/arcos", "Tampao de ponta de arco", "inox 316 Ø12,7; face a <= 0,5 DI do eixo do ultimo furo (purga, I6)", "Inox 316",
        2 * c.n_arcs, "un", 12.0)
    add("E12", "estrutura/arcos", "Te + tampoes dos arcos de zona", "inox 316 Ø12,7 (1 te + 2 tampoes por arco)", "Inox 316", c.n_zone_arcs, "conj", 62.0, hyb=True)
    add("E13", "estrutura/arcos", "Abracadeira/suporte de arco", "inox 316, 1 a cada 0,5 m, com isolador elastomerico", "Inox 316 + EPDM",
        math.ceil((c.L_arcs + c.L_zone_arcs * c.hyb) / 0.5), "un", 9.0, obs="fixacao na estrutura (ver interface)")
    # ------------------------------------------------------- reguladores de vazao (A MONTANTE do carretel de CIP: nunca veem citrico)
    rt = r["regulators"]
    for b, qs in c.reg_sets.items():
        for q in sorted(set(qs)):
            add(f"R{b[0].upper()}{int(q*10):03d}", "reguladores", f"Regulador de vazao autocompensado {q:g} L/min (ramal {b})",
                f"Neoperl {rt['type']} (cartucho elastomerico), faixa 0,2-6 bar, +-{100*rt['tol']:.0f} %, <= 65 C; ativacao de projeto {rt['dh_act_mca']:.2f} mca",
                "POM + EPDM (cartucho)", qs.count(q), "un", 22.0,
                obs="em paralelo no inicio do ramal, A MONTANTE do carretel de CIP (nao ve citrico); vazao de catalogo PCR-E: https://cdn.shopify.com/s/files/1/0829/4323/files/PCRE_1.pdf")
    nreg = sum(len(qs) for qs in c.reg_sets.values())
    add("R95", "reguladores", "Cartuchos de reposicao dos reguladores (manutencao, revisao N6)",
        f"troca a cada {S.REG_CARTRIDGE_MONTHS} meses [H-REG-4]; conferencia trimestral da vazao de cada ramal pelo carretel (balde, agua fria)",
        "POM + EPDM", nreg * 12 / S.REG_CARTRIDGE_MONTHS, "un/ano", 22.0, obs="consumivel; cartucho nunca passa por citrico (fica a montante do carretel)")
    add("R90", "reguladores", "Corpo/uniao do regulador (alojamento do cartucho)", "uniao G1/2 com sede para o cartucho", "Latao DZR CW602N", nreg, "un", 45.0,
        obs="a montante do CIP: latao DZR basta (o conector PCR-E de CW617N comum nao)")
    # ------------------------------------------------------- pressurizacao: UMA bomba de pressao constante + VRP de seguranca
    if c.pump:
        price, src = PUMP_PRICE.get(c.pump, (3000.0, EST))
        cur = H.CP_PUMPS[c.pump]
        add("P01", "pressurizacao", f"Pressurizador com inversor (pressao constante) {c.pump}",
            f"setpoint {r['p_set_bar']:.1f} bar; Q tudo aberto {r['checks']['pump_q_lpm']:.1f} L/min; Hmax {cur.c0:.1f} m; {cur.P_W:.0f} W",
            "Conjunto comercial", 1, "un", price, src, obs=f"area de servico (fora do banheiro); curva: {cur.source.split(' ;')[0]}")
        prv = r["prv"]
        pp, ps = PRV_PRICE.get(prv["name"], (900.0, EST))
        add("P01b", "pressurizacao", f"Valvula redutora de pressao de seguranca {prv['name']}",
            f"ajuste {prv['set_bar']:.1f} bar (aberta em operacao normal; >= 1 bar de queda se o inversor falhar); kvs {prv['kvs']}",
            "Latao DZR + EPDM", 1, "un", pp, ps, obs=H.PRV_SRC)
        add("P01c", "pressurizacao", "Valvula de alivio de pressao (protecao exigida pela ficha da VRP)",
            f"agua fria potavel, ajuste {prv['relief_bar']:.1f} bar ({prv['relief_mca']:.1f} mca), a jusante da VRP; VRP >= 20 % abaixo da abertura",
            "Latao DZR + EPDM", 1, "un", 220.0, obs="modelo a confirmar [P-PRV-2]; descarga em funil visivel no ralo da area de servico")
        add("P02", "pressurizacao", "Retencao na saida da bomba", "mola, 1\"", "Latao DZR", 1, "un", 45.0)
        add("P03", "pressurizacao", "Mangote flexivel antivibracao", "trancado inox, 1\"", "Inox 304", 2, "un", 55.0)
    add("P04", "pressurizacao", "Filtro Y na succao", "1\", malha <= 0,5 mm", "Latao DZR/inox", 1, "un", 90.0)
    add("P05", "pressurizacao", "Registro de gaveta (bloqueio) caixa/bomba/aquecedores", "3/4\"-1\", multivoltas", "Latao DZR", 1 + c.n_pump + 2 * c.n_heat, "un", 48.0)
    # ------------------------------------------------------- tubulacao PEX
    sup, hot = pk["supply"], pk["hot"]
    add("T01", "tubulacao PEX", f"Tubo PEX-b alimentacao fria ({sup})", "caixa -> area de servico", "PEX-b SDR 7.4", cut(p.L_supply + 1), "m", PEX_PRICE[sup])
    add("T02", "tubulacao PEX", f"Tubo PEX-b linha quente ({hot})", "aquecedor -> nicho tecnico do box (leva TODA a vazao)", "PEX-b SDR 7.4", cut(p.L_line + 2), "m", PEX_PRICE[hot])
    add("T04", "tubulacao PEX", f"Tubo PEX-b ramais das zonas fortes ({pk['zone']})", "ramais de zona (teto, ombros, diagonais)", "PEX-b SDR 7.4",
        cut(3 * p.L_zone + 3), "m", PEX_PRICE[pk["zone"]], hyb=True, obs="a jusante do carretel de CIP: PEX-b e A no citrico 0,5 %")
    add("T05", "tubulacao PEX", "Isolamento elastomerico da linha quente", "13 mm, k = 0,037 W/mK", "Espuma elastomerica", cut(p.L_line + 2), "m", 14.0)
    add("T06", "tubulacao PEX", "Conexoes PEX (crimpagem/press) da linha principal", "cotovelos, tes e adaptadores de rosca", "Latao DZR/PPSU", 12 + 3 * c.n_heat + 2 * c.n_pump, "un", 14.0)
    add("T07", "tubulacao PEX", "Conexoes PEX dos ramais de zona", "a jusante do carretel: so PPSU ou inox (sem latao)", "PPSU/inox 316", 12, "un", 18.0, hyb=True)
    # ------------------------------------------------------- aquecimento e linha principal
    h = c.heater
    add("A01", "aquecimento", f"Aquecedor a gas de passagem {h.name}", f"{c.n_heat} unidade(s) iguais{'' if c.n_heat == 1 else ', em paralelo com retorno reverso (Tichelmann)'}; Putil {h.P_util(p.fuel)/1e3:.1f} kW cada; "
        f"ajuste {r['heater_setpoint_C']:.0f} C (lista do fabricante); TRAVA do maximo em {p.T_lock:.0f} C",
        "Conjunto comercial", c.n_heat, "un", h.price or 3200.0, "catalogo do modelo (scenarios.HEATERS)" if h.price else EST,
        obs=f"exaustao {h.exhaust}; fora do banheiro (NBR 13103; IT 24 CBMMG vale para GN); trava: {h.lock45}")
    add("A02", "aquecimento", "Chamine/duto de exaustao", "Ø60-100 mm conforme o fabricante, >= 200 C, declive 2 graus, terminal externo", "Aco inox/aluminio", c.n_heat, "kit", 380.0)
    add("A03", "aquecimento", "Configuracao da trava de 45 C pelo instalador + registro no laudo",
        f"{h.lock45}; a trava limita o AJUSTE (nao o transitorio) e, no E27/E33, e reversivel pelo painel: ver A03b e A07 (corte termoativado); "
        f"conferir com termometro no bico (<= {p.T_lock:.0f} C em regime com o controle no maximo)", "-",
        c.n_heat, "svc", 250.0, obs="o misturador termostatico central foi excluido na revisao N1")
    add("A03b", "aquecimento", "Painel do aquecedor inacessivel ao usuario",
        "aquecedor na area de servico (fora do box); tampa de policarbonato com parafuso de seguranca sobre o painel; "
        "instrucao escrita ao instalador: nao instalar controle remoto no banheiro", "Policarbonato/inox", c.n_heat, "un", 120.0)
    tf = r.get("tafr") or {}
    if tf:
        tm_ = H.TAFR_MODELS[tf["model"]]
        for b, e in tf["branches"].items():
            add(f"A07{b[:2]}", "aquecimento", f"Corte termoativado ASSE 1062 ({tf['model']}) - ramal {b}",
                f"atuacao {tm_['T_act_C']:.1f} +- {tm_['T_tol_K']:.1f} C (reduz a < {tm_['q_trip_lpm']:.1f} L/min); "
                f"{e['n']} un em paralelo, {e['q_max_lpm']:.1f} L/min no ramal (<= {100*H.TAFR_Q_USE:.0f} % de {tm_['q_max_lpm']:.1f} L/min/un); "
                f"1/2\" NPT; perda {e['dp_max_mca']:.2f} mca [H-TAFR-1]; na entrada do ramal, a montante do carretel de CIP",
                "Latao sem chumbo", e["n"], "un", tm_["price"], obs=f"protecao independente do aquecedor (revisao R3, C-1); {tm_['src'].split(' ;')[0]}",
                hyb=b not in ("pernas", "torso"))
    t_req = max(hh["t_close_req_s"] for hh in r["checks"]["hammer"])
    add("A04", "aquecimento", "Registro geral do box",
        f"multivoltas (gaveta) 3/4\"-1\", fechamento >= {p.t_close_s:.0f} s (golpe: Michaud com margem 5x exige >= {t_req:.2f} s)", "Latao DZR", 1, "un", 120.0)
    add("A05", "aquecimento", "Registros de zona (teto, ombros, diagonais)", f"gaveta multivoltas 1/2\", fechamento >= {p.t_close_s:.0f} s", "Latao DZR", 3, "un", 75.0, hyb=True)
    add("A06", "aquecimento", "Amortecedor de golpe (OBRIGATORIO, nicho tecnico, a montante dos cortes termoativados)",
        f"ASSE 1010, camara 1/2\"; o disparo simultaneo dos cortes e um fechamento rapido (Joukowsky {r['checks']['dp_tafr_trip_kPa']:.0f} kPa)",
        "Inox/EPDM", 1, "un", 180.0)
    add("A09", "aquecimento", "Retencao na entrada fria (EA)", "DN20", "Latao DZR", 1, "un", 90.0)
    add("H20", "aquecimento", "Dreno no ponto baixo do DIST", "registro de esfera 1/2\" (so manutencao)", "Inox 316", 1, "un", 85.0)
    # ------------------------------------------------------- gas
    fuel = p.fuel
    add("G01", "rede de gas", "Ramal de gas em cobre classe E", f"NBR 13206, soldado (NBR 15345); {'GLP Ø22' if fuel == 'GLP' or c.n_heat < 2 else 'GN Ø28'}; 10 m + 3 m por aquecedor extra",
        "Cobre", cut(10 + 3 * (c.n_heat - 1), 1.05), "m", 48.0 if fuel == "GLP" or c.n_heat < 2 else 70.0)
    add("G02", "rede de gas", "Registro de esfera para gas", "3/4\", um por aparelho", "Latao", c.n_heat, "un", 70.0)
    add("G03", "rede de gas", "Flexivel metalico do aparelho", "certificado para gas, <= 0,8 m", "Inox", c.n_heat, "un", 95.0, obs="verificar NBR 14177")
    if fuel == "GLP":
        add("G04", "rede de gas", "Regulador de 2o estagio (GLP)", f"saida 2,8 kPa; vazao >= {c.gas_max:.1f} kg/h", "Latao/aluminio", 1, "un", 160.0)
        add("G05", "rede de gas", "Cilindros P45 (central de GLP)", f"capacidade de vaporizacao >= {c.gas_max:.1f} kg/h (1,0 kg/h por P45, hipotese) [P-8]", "Aco", math.ceil(c.gas_max / 1.0), "un", 520.0,
            obs="ou granel; caucao/comodato do cilindro nao incluso")
    else:
        add("G04", "rede de gas", "Regulador/medidor de GN (rede Gasmig)", f"vazao >= {c.gas_max:.2f} m3/h", "-", 1, "un", 0.0, obs="fornecido pela concessionaria")
    add("G06", "rede de gas", "Ventilacao permanente do ambiente do aquecedor", "inferior >= 200 cm2 e superior >= 400 cm2 (ou conforme o manual)", "Grelha aluminio", 2, "un", 55.0)
    add("G07", "rede de gas", "Ensaio de estanqueidade + laudo + ART", "NBR 15526, instalador habilitado", "-", 1, "svc", 900.0)
    # ------------------------------------------------------- ramal do torso + dosador (memoria do dosador, 6.1)
    two = c.layout.endswith("2p")
    tq = r["torso"]
    D = lambda i, item, spec, mat, q, un, pr, obs="": add(f"D{i:02d}", "dosador / ramal do torso", item, spec, mat, q, un, pr, obs=obs)
    D(21, "Registro do ramal do torso", "gaveta 1/2\" MULTIVOLTAS (fechamento >= 1 s, golpe <= 200 kPa); volante removivel: registro de SERVICO",
      "Latao DZR CW602N", 1, "un", 75.0, "a montante do carretel de CIP (I1)")
    D(24, "Retencao dupla controlavel EC DN15 no ramal do torso", "EN 13959, a montante dos reguladores do torso; parte da protecao cat. 3 (com o AVB)",
      "Latao DZR", 1, "un", 260.0)
    D(1, "Tampa baioneta + purgador", "PP-H; parafuso inox 316; O-ring FKM; baioneta Ø100, purgador M5", "PP-H/inox 316/FKM", 1, "un", 90.0)
    D(2, "Casco", "tubo Ø90x1,5x280 mm, PN6", "Inox 316L", 1, "un", 380.0)
    D(3, "Bolsa (liner) 1,5 L", "LLDPE/EVA, bocal Ø20, descartavel", "LLDPE/EVA", 6, "un/ano", 14.0, "consumivel")
    D(4, "Flange-bloco", "150x60x40 mm, canais Ø4", "PP-H ou PVDF", 1, "un", 260.0)
    D(5, "Retencao de entrada do casco", "esfera PTFE Ø4, sede 316L Ø3", "PTFE/316L", 1, "un", 40.0)
    D(6, "Obturador + O-ring de face", "O-ring FKM 4x1", "316L/FKM", 1, "un", 90.0)
    D(7, "Lamina-sede", "shim 0,10 mm, furo Ø4,00 H6 (eletroerosao)", "Inox 316L", 2, "un", 120.0, "1 reserva")
    D(8, "Agulha ranhurada", "Ø4 h5 x 70 mm, ranhura V 90 graus perfilada", "Inox 316L", 1, "un", 420.0,
      f"perfil para Q_ref = {tq['Q_ref_lpm']:g} L/min (vazao regulada do torso)")
    D(9, "Mola de fechamento", "compressao, F0 ~ 12 N, k ~ 1 N/mm", "Inox 302/316", 1, "un", 12.0)
    D(10, "Vedacao da haste", "O-rings FKM 4x1,5 em serie", "FKM", 2, "un", 6.0)
    D(11, "Came arquimediano", "0,1154 mm/grau, 0-60 graus, lobulo FLUSH", "POM-C (SECO, fora do escoamento)", 1, "un", 140.0)
    D(12, "Alavanca + mola torsional", "raio 60 mm, punho madeira/PP", "Inox 316L", 1, "un", 160.0)
    D(13, "Catraca + lingueta + pistao de trava", "pistao Ø16, O-ring FKM", "Inox 316L/FKM", 1, "un", 320.0)
    D(14, "Lancadeira FLUSH", "3 vias, retorno por mola", "Inox 316L/FKM", 1, "un", 240.0)
    D(15, "Linha de injecao", "tubo 4x6 mm, 0,25 m", "PFA/PTFE", 1, "un", 35.0)
    D(16, "Retencao dupla de injecao", "2 esferas PTFE Ø4, sem mola (complemento; a protecao normativa e o AVB + EC)", "PTFE/316L", 1, "conj", 60.0)
    D(17, "Venturi", f"DN15, garganta Ø{tq['venturi_dt_mm']:.2f} mm (Q ref {tq['Q_ref_lpm']:g} L/min), cone 21 graus; perda permanente no grafo (T18)",
      "Inox 316L", 1, "un", 380.0)
    D(18, "Tomada de alta pressao", "PFA 4x6 + valvula 1/4 de volta mini inox (so isolamento do casco)", "PFA/316", 1, "un", 95.0)
    D(19, "Misturador estatico", f"Ø{p.D_static_mixer*1e3:.0f}, 6 elementos (K = {p.K_static_mixer:g} [H-K-2])", "PP", 1, "un", 45.0)
    D(20, "Quebra-vacuo atmosferico (AVB) DN15", f"no ponto alto do ramal do torso, {p.avb_rise:.2f} m acima do bico mais alto; corpo latao DZR CW602N ou inox; "
      "obturador/flutuador e vedacoes SEM POM (inox, EPDM ou silicone)", "Latao DZR ou inox 316 + EPDM", 1, "un", 160.0,
      "a jusante do carretel de CIP: modelo a confirmar sem POM [P-AVB-1]")
    D(23, "Filtro do bocal da bolsa", "tela inox 316, 50 micra", "Inox 316", 3, "un", 22.0, "1 + 2 reserva")
    D(22, "Suportes e parede do dosador", "-", "Inox 316L", 1, "conj", 150.0)
    # ------------------------------------------------------- CIP por unidade de servico desconectada (decisao C3)
    cip = r["cip"]
    T = lambda i, item, spec, mat, q, un, pr, obs="": add(f"C{i:02d}", "CIP (servico, desconectado da rede)", item, spec, mat, q, un, pr, obs=obs)
    nsp = len(c.branches)
    ci = S.CIP_INTERFACES
    T(1, "Carretel removivel de CIP (um por ramo), acoplamentos NAO intercambiaveis",
      f"lado potavel: {ci['lado_potavel']}; lado do ramo: {ci['lado_ramo']}; carretel: {ci['carretel_montante']} x {ci['carretel_jusante']}",
      "Inox 316", nsp, "un", 320.0, "ramos: " + ", ".join(c.branches) + "; perfil chaveado a definir com o fornecedor [P-CIP-2]")
    T(2, "Bomba de servico portatil (CIP)", f">= {cip['Q_bomba_servico_lpm']:.0f} L/min a {cip['H_bomba_servico_mca']:.0f} mca; partes molhadas PP/EPDM/inox (citrico 0,5 %)",
      "Conjunto comercial", 1, "un", 650.0, "modelo a escolher [P-CIP-1]; ligada so na area de servico")
    T(3, "Balde graduado + mangueira + plugue de CIP", f"balde >= {cip['V_balde_L']:.0f} L; mangueira PVC cristal 1/2\" 3 m; {ci['mangueira_acido']}; "
      "etiqueta fixa 'ACIDO - SO NO LADO DO RAMO'", "PP/PVC/inox", 1, "conj", 260.0)
    T(6, "Acido citrico anidro", f"grau alimenticio, {cip['m_acido_total_g']:.0f} g por ciclo, {CIP_CYCLES_PER_YEAR} ciclos/ano", "-",
      round(cip["m_acido_total_g"] * CIP_CYCLES_PER_YEAR / 1000, 2), "kg/ano", 38.0, "consumivel")
    T(8, "Valvulas de servico do aquecedor", "V_H1, V_H2, V_BP (DN15/20) - descalcificacao do aquecedor e tarefa separada", "Latao DZR", 3 * c.n_heat, "un", 95.0)
    T(9, "Tiras de pH 6-8 + kit de dureza EDTA", "-", "-", 1, "kit", 70.0)
    T(10, "EPIs do CIP", "luvas nitrilicas, oculos", "-", 1, "kit", 45.0)
    # ------------------------------------------------------- filtros adicionais
    add("F01", "filtros", "Filtro de sedimentos de linha (opcional) a montante do misturador", "50 micra, 3/4\", cartucho lavavel", "PP/inox", 1, "un", 160.0, obs="protege reguladores e bicos")
    # ------------------------------------------------------- interface (fora do BOM)
    Lc = r["Q_all_lpm"]
    add("X01", "interface (FORA do BOM)", "Interface com a estrutura arquitetonica",
        (f"(1) fixacao dos arcos: cada arco cheio pesa ~{1000*math.pi/4*0.0107**2*3.0:.1f} kg/m + tubo; apoio a cada <= 0,5 m, chapa/parede com >= 5 kg/m; "
         f"(2) passagem de tubos: nicho tecnico (registros, cortes termoativados e {nsp} carreteis de CIP (acesso frontal) + furos para os 2 ramais de microjatos Ø{PIPES[pk['riser']].OD*1e3:.0f} mm e DIST {pk['dist']}; "
         f"(3) caimento do piso >= 1 % (1,5 % recomendado) para o ralo; (4) ralo com vazao >= {Lc:.0f} L/min (+ margem 50 %) e fecho hidraulico; "
         f"(5) ventilacao/exaustao do box ~100-200 m3/h (pendencia P-11) e aberturas permanentes do compartimento do aquecedor (200/400 cm2); "
         f"(6) tomada eletrica na area de servico para o pressurizador e para a bomba de servico do CIP"),
        "vidro/alvenaria/laje (fora)", 0, "-", 0.0, "-", obs="estrutura arquitetonica NAO consta do BOM", nonzero=False)
    return I


def config_bom(layout: str) -> Dict:
    out = {}
    ctxs = {m: Ctx(layout, m) for m in MODES}
    rows = {m: items(ctxs[m]) for m in MODES}
    # junta: mesmo id com solo_hibrido -> so no hibrido; ids com quantidade diferente entre modos -> linhas por cenario
    by_id: Dict[str, Dict] = {}
    for m in MODES:
        for it in rows[m]:
            if it["solo_hibrido"] and m == "micro":
                continue
            by_id.setdefault(it["id"], {})[m] = it
    final = []
    for id_, d in by_id.items():
        if len(d) == 2 and d["micro"]["quantidade"] == d["hibrido"]["quantidade"] and d["micro"]["especificacao"] == d["hibrido"]["especificacao"] \
                and d["micro"]["item"] == d["hibrido"]["item"]:
            row = dict(d["micro"])
            row["cenario"] = "ambos"
            final.append(row)
        else:
            for m, it in d.items():
                row = dict(it)
                row["cenario"] = m if not it["solo_hibrido"] else "hibrido"
                final.append(row)
    for row in final:
        row["configuracao"] = layout
        row["total_brl"] = round(row["quantidade"] * row["preco_unit_brl"], 2)
        row.pop("solo_hibrido")
    totals = {m: round(sum(r_["total_brl"] for r_ in final if r_["cenario"] in ("ambos", m)
                           and r_["subsistema"] not in ("interface (FORA do BOM)",) and "/ano" not in r_["unidade"]), 2) for m in MODES}
    summary = {m: dict(ok=ctxs[m].r["ok"], pump=ctxs[m].r["pump"], p_set_bar=round(ctxs[m].r["p_set_bar"], 1) if ctxs[m].r["p_set_bar"] else None,
                       heater=f"{ctxs[m].n_heat}x {ctxs[m].heater.name}", P_req_kW=round(ctxs[m].r["P_req_kW"], 1),
                       gas_banho=round(ctxs[m].r["gas_total"]["qty"], 3), gas_un=ctxs[m].r["gas_total"]["unit"],
                       ajuste_C=ctxs[m].r["heater_setpoint_C"], Q_all_lpm=round(ctxs[m].r["Q_all_lpm"], 1),
                       purga_L=round(ctxs[m].r["purge"]["V_total_L"], 2),
                       purga_cons_L=round(S.torso_purge_range(ctxs[m].p, ctxs[m].r)["V_cons_L"], 2),
                       cortes_termicos=(ctxs[m].r["tafr"] or {}).get("n_total", 0)) for m in MODES}
    return dict(configuracao=layout, itens=final, total_brl=totals, projeto=summary)


COLS = ["id", "subsistema", "item", "especificacao", "material", "quantidade", "unidade", "configuracao", "cenario",
        "preco_unit_brl", "preco_fonte", "total_brl", "observacao"]


def build_all(outdir: str = "../bom", verbose=True) -> Dict:
    os.makedirs(outdir, exist_ok=True)
    allb = {}
    for cfg in CONFIGS:
        allb[cfg] = config_bom(cfg)
        with open(os.path.join(outdir, f"bom_{cfg}.csv"), "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=COLS)
            w.writeheader()
            for row in allb[cfg]["itens"]:
                w.writerow({k: row[k] for k in COLS})
            for m in MODES:
                w.writerow({"id": "TOTAL", "subsistema": "total", "item": f"TOTAL {cfg} / {m} (sem consumiveis anuais)", "quantidade": "",
                            "unidade": "R$", "configuracao": cfg, "cenario": m, "total_brl": allb[cfg]["total_brl"][m],
                            "preco_fonte": "calculado por bom.py"})
        if verbose:
            print(cfg, allb[cfg]["total_brl"], {m: v["pump"] for m, v in allb[cfg]["projeto"].items()})
    with open(os.path.join(outdir, "bom.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS)
        w.writeheader()
        for cfg in CONFIGS:
            for row in allb[cfg]["itens"]:
                w.writerow({k: row[k] for k in COLS})
    with open(os.path.join(outdir, "bom.json"), "w", encoding="utf-8") as fh:
        json.dump(allb, fh, indent=1, ensure_ascii=False, default=float)
    return allb


if __name__ == "__main__":
    import sys
    build_all(sys.argv[1] if len(sys.argv) > 1 else "../bom")

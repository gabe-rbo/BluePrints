"""
scenarios.py - integra hidraulica + termica, dimensiona e seleciona aquecedor(es),
UM pressurizador de pressao constante (inversor) e tubos para (sem misturador: aquecedor travado em 45 C, revisao N1)
cada cenario:  pessoas {1, 2} x modo {micro, hibrido} x alimentacao {gravidade, rede} x gas {GLP, GN}

Topologia (revisao 2026-12-05, achados C2/C3/C4/I2/I8 da revisao independente):

  caixa -> succao -> PRESSURIZADOR (pressao constante) -> VRP 3,0 bar + alivio -> SPLIT
     SPLIT -> aquecedor(es) travado(s) em 45 C + linha quente (toda a vazao) -> MIX   [revisao N1]
     MIX -> registro geral -> DIST (linha principal)
     DIST -> ramal PERNAS : regulador(es) de vazao -> carretel de CIP -> riser -> arcos das pernas
     DIST -> ramal TORSO  : registro multivoltas -> retencao EC -> regulador(es) -> carretel de CIP
                             -> venturi do dosador -> misturador estatico -> pescoco ate o AVB
                             -> descida -> arcos do torso (alimentados pelo centro)
     DIST -> [hibrido] ramais teto / ombros / diagonais: registro -> carretel de CIP -> PEX -> bicos

Nomenclatura: "torso" = zona de bicos entre o quadril e 0,80 H; "linha principal" = tubulacao
SPLIT -> MIX -> DIST. O termo "tronco" nao e mais usado.

Todas as grandezas geometricas sao PARAMETROS (dataclass Params). Os default sao HIPOTESES de
projeto (ver docs/memoria_hidraulica_termica.md, secao 10).

Metodo de dimensionamento (`design`): com os ramos de microjatos regulados e as zonas no alvo,
as vazoes sao IMPOSTAS. A rede e resolvida uma vez com os bicos como consumos fixos (carga de
referencia 0 no SPLIT) e cada requisito de pressao vira uma cota inferior linear para a carga
no SPLIT. O setpoint da bomba e o maximo dessas cotas (arredondado para cima em 0,1 bar). A
rede REAL (orificios, reguladores, bomba com inversor) e entao resolvida em todos os modos de
uso e verificada (`verify`).
"""
from __future__ import annotations

import copy
import json
import math
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.special import erfcinv

import props as P
import hydraulics as H
import thermal as TH
import dosing as DS
from hydraulics import LPM, PIPES, K_FIT


# ===================================================================== aquecedores
@dataclass(frozen=True)
class HeaterModel:
    name: str
    q20_glp: float       # L/min @ dT20 (GLP)
    q20_gn: float        # L/min @ dT20 (GN)
    p_min_mca: float     # pressao minima de funcionamento
    q_ign_lpm: float     # vazao minima de acionamento
    gas_glp_kgh: Optional[float]   # consumo maximo (ficha); None = estimar
    gas_gn_m3h: Optional[float]
    price: Optional[float]
    exhaust: str
    src: str
    setpoints: Optional[Tuple[float, ...]] = None   # lista DISCRETA de ajustes do controle [F]
    lock45: Optional[str] = None                    # como o PROPRIO aparelho trava o maximo em 45 C [F] (None = nao documentado)

    def q20(self, fuel):
        return self.q20_glp if fuel == "GLP" else self.q20_gn

    def P_util(self, fuel):
        """Potencia util = vazao@dT20 * rho * int cp dT (20 -> 40 C) [W]."""
        return TH.power_heat(self.q20(fuel), 20.0, 40.0, T_vol=40.0)

    @property
    def lockable(self) -> bool:
        return bool(self.lock45 and self.setpoints)

    def setpoint_for(self, T_req: float, T_lock: float = 45.0) -> Optional[float]:
        """Menor ajuste da lista discreta >= T_req e <= trava; None se nao existe."""
        if not self.setpoints:
            return None
        ok = [t for t in self.setpoints if T_req - 1e-9 <= t <= T_lock + 1e-9]
        return min(ok) if ok else None


_RIN = "https://product-hub-prd.madeiramadeira.com.br/925124/documents/ea63868a-e655-4d20-8695-b59d43015d56ManualFinal925124.pdf"
_RIN35 = "https://product-hub-prd.madeiramadeira.com.br/983431/documents/952bd9ab-a81b-43d3-812c-2396949de561ManualFinal983431.pdf"
# manual E27/E33 (925124) sec. 8a: "35, 36, ..., 46, 48, 50, 55 e 60 C"; sec. 8: "Pode-se limitar a temperatura maxima do
# controle em 45 C ... aparecera no painel H0, alterar para H1"; sec. 8b: ajuste em uso limitado a 45 C [F].
_SP_E27 = tuple(range(35, 47)) + (48, 50, 55, 60)
_LOCK_E27 = "manual REU-E271/331 (madeiramadeira 925124), sec. 8: trava do maximo em 45 C pelo menu H0 -> H1"
# manual E35 (983431) sec. 8a: "35, 37, 38, ..., 48, 50, 55 e 60 C"; "Pode-se limitar a temperatura maxima do controle em
# 45 C atraves do chaveamento do DIPSW (Consulte Assistencia Tecnica)" [F].
_SP_E35 = (35,) + tuple(range(37, 49)) + (50, 55, 60)
_LOCK_E35 = "manual REU-E351 FEA (madeiramadeira 983431), sec. 8a: trava do maximo em 45 C por chave DIP (assistencia tecnica Rinnai)"
HEATERS: List[HeaterModel] = [
    HeaterModel("Rinnai REU-E151 FEH (15 L)", 15, 15, 1.0, 3.5, None, None, 2299.90, "B22", "rel. 01 / manual E150 (trava nao verificada)"),
    HeaterModel("Komeco KO 20 DI (20 L)", 19, 20.5, 1.0, 3.0, None, None, None, "forcada", "rel. 01 (sem trava documentada)"),
    HeaterModel("Rinnai REU-E211 FEH (21 L)", 21, 21, 4.0, 4.0, None, None, 3199.90, "forcada", "rel. 01 (trava nao verificada; H-AQ-2)"),
    HeaterModel("Rinnai REU-E271 FEH (27 L)", 27, 27, 4.0, 4.0, 3.18, 3.96, 4399.90, "B23", _RIN, _SP_E27, _LOCK_E27),
    HeaterModel("Komeco KO 31 DI (31 L)", 30, 31, 1.0, 3.3, None, None, None, "forcada",
                "rel. 01 / manual Komeco 31: ajuste 35-60 C a qualquer instante, mesmo em uso; sem trava documentada"),
    HeaterModel("Rinnai REU-E331 FEH (32,5 L)", 32.5, 32.5, 4.0, 4.0, 3.82, 4.76, 5599.90, "B23", _RIN, _SP_E27, _LOCK_E27),
    HeaterModel("Rinnai REU-E351 FEA (35 L)", 35, 35, 4.0, 4.0, 4.15, 5.16, 6449.90, "B23", _RIN35, _SP_E35, _LOCK_E35),
    HeaterModel("Komeco KO 36 Home (36 L)", 36, 36, 1.0, 3.0, None, None, 3674.77, "forcada", "datasheet KO 36 (faixa e trava nao publicadas)"),
]
REG_CARTRIDGE_MONTHS = 12   # [H-REG-4] troca dos cartuchos POM/EPDM (agua clorada a ~41 C: POM "C" na tab. 4.4; dureza nao medida)
T_LOCK = 45.0   # trava de temperatura maxima no proprio aquecedor (decisao N1)
HEATER_Q_OFF_LPM = 2.7      # desliga abaixo de 2,7 L/min [F manual Rinnai 925124 sec. 11b; E35: H-AQ-4 mesmo valor]
HEATER_T_STAB_S = 9.0       # "tempo para estabilizacao da temperatura ... aproximadamente 9 segundos" [F 925124]
HEATER_T_CUTOFF_C = 97.0    # erro 16, corte por alta temperatura da agua [F 925124]


def scald_transient(p, Q1_lpm: float, Q2_lpm: float, T_set: float) -> Dict:
    """Sobretemperatura transitoria (manual Rinnai: "podera sair agua com alta temperatura por alguns
    instantes") [H-T-6]: limite CONSERVADOR com o queimador mantendo a potencia do regime anterior durante
    todo o tempo de estabilizacao (9 s [F]) e SEM diluicao na linha:
        T_pico = min(T_f + (T_ajuste - T_f) Q1/Q2, 97 C),   V_quente = Q2 t_estab.
    Reabertura apos parada (calor residual do trocador): sem dado -> limitado pelo corte de 97 C [H]."""
    T_peak_step = min(p.T_cold + (T_set - p.T_cold) * Q1_lpm / max(Q2_lpm, 1e-9), HEATER_T_CUTOFF_C)
    return dict(Q1_lpm=Q1_lpm, Q2_lpm=Q2_lpm, T_peak_step_C=T_peak_step, T_peak_restart_C=HEATER_T_CUTOFF_C,
                t_s=HEATER_T_STAB_S, V_hot_L=Q2_lpm * HEATER_T_STAB_S / 60.0)


def eta_pci(fuel: str) -> float:
    """Rendimento base PCI implicito na ficha Rinnai E27 (P_util@dT20 / (consumo x PCI ANP)).
    Usado para TODOS os modelos (H-GAS-2: classe A Inmetro 84-86 % base PCS, mesma familia)."""
    e27 = next(h for h in HEATERS if "E271" in h.name)
    cons = e27.gas_glp_kgh if fuel == "GLP" else e27.gas_gn_m3h
    return TH.heater_eta_pci(e27.P_util(fuel), cons, TH.FUELS[fuel])


# Revisao N1: SEM misturador termostatico central. A agua sai do aquecedor travado em 45 C, ajustado
# no menor valor da sua lista que entrega T_pele no corpo (~41 C). Queimadura: 46,7 C (116 F) leva
# 45 min para lesao permanente (CPSC/Moritz & Henriques, A. O. Smith Bulletin 34) [F].
BURN_SRC = "https://hotwater.com/info-center/technical-bulletins/bulletin-34.html"


# ===================================================================== layout (geometria)
import geometry as GEO

MICRO_ZONES = ("pernas", "torso")                 # microjatos (ramais regulados)
STRONG_ZONES = ("teto", "ombros", "diagonais")    # zonas com registro (modo hibrido)


@dataclass
class Group:
    """Grupo hidraulico de bicos: arco de parede (posicoes s ao longo da chapa) ou
    disco/anel do teto (sem s; perda interna desprezada [H-HID-2]). `sub` = zona:vazao do bico
    (um diametro de furo por `sub`)."""
    name: str
    zone: str
    z: float
    s: List[float]
    q: List[float]                 # vazao alvo de cada bico [L/min]
    dist: List[float]              # percurso do jato ate a pele [m]
    kind: str = "arc"              # arc | disc
    sub: str = ""


def load_layout(name: str, r_body: float = 0.20, head_top: float = 1.90, **geo_overrides) -> Dict:
    """Le o layout de bicos de geometry.build(name).
    dist = distancia horizontal bico -> eixo da estacao - r_body (parede) ou
    z_teto - topo da cabeca (chuva). r_body [H-T-5] = meia-profundidade media do torso."""
    p, wall, noz = GEO.build(name, **geo_overrides)
    st = GEO.stations(p, wall)
    groups: Dict[Tuple, Group] = {}
    for n in noz:
        z = round(float(n.pos[2]), 3)
        q = round(float(n.q), 4)
        key = (n.zone, z, n.station if n.zone == "teto" else -1, q if n.zone == "teto" else -1)
        if key not in groups:
            sub = f"{n.zone}:{q:g}"
            nm = f"{n.zone}@{z:.2f}" + (f"#P{n.station}:{q:g}" if n.zone == "teto" else "")
            groups[key] = Group(nm, n.zone, z, [], [], [], "disc" if n.zone == "teto" else "arc", sub)
        g = groups[key]
        g.s.append(float(n.s_dev) if n.s_dev is not None else 0.0)
        g.q.append(float(n.q))
        if n.zone == "teto":
            g.dist.append(max(z - head_top, 0.05))
        else:
            c = st[n.station]
            g.dist.append(float(np.hypot(n.pos[0] - c[0], n.pos[1] - c[1])) - r_body)
    gl = sorted(groups.values(), key=lambda g: (g.z, g.name))
    micro = [g for g in gl if g.zone in MICRO_ZONES]
    zones = {zn: [g for g in gl if g.zone == zn] for zn in STRONG_ZONES}
    smin = min(min(g.s) for g in micro)
    smax = max(max(g.s) for g in micro)
    return dict(name=name, R=float(p.R), n_people=int(p.n_people), micro=micro, zones=zones,
                s_min=smin, s_max=smax, s_c=0.5 * (smin + smax), stations=st, ceiling_z=float(p.ceiling_z))


# ===================================================================== configuracao de instalacao
_CFG: Dict = {}


def configure(cfg: Optional[Dict] = None) -> Dict:
    """Define os parametros de instalacao (chaves: z_tank, p_rede_mca, fuel, L_line, supply,
    T_cold_inverno, T_cold_verao, regulators, reg_type, R). `configure(None)` volta aos defaults."""
    _CFG.clear()
    _CFG.update(cfg or {})
    return _CFG


def _c(key, default):
    return field(default_factory=lambda: _CFG.get(key, default))


# ===================================================================== parametros
@dataclass
class Params:
    persons: int = 1
    mode: str = "micro"            # micro | hibrido
    supply: str = _c("supply", "gravidade")      # gravidade | rede
    fuel: str = _c("fuel", "GLP")
    season: str = "inverno"        # inverno | verao
    layout: Optional[str] = None   # default: f"espiral_{persons}p" (geometry.build)
    geo: Dict = field(default_factory=lambda: ({"R": _CFG["R"]} if _CFG.get("R") else {}))
    # --- alimentacao
    z_tank: float = _c("z_tank", 3.5)            # nivel d'agua da caixa acima do piso do box [m]
    p_rede_mca: float = _c("p_rede_mca", 15.0)   # carga de pressao dinamica disponivel na entrada (rede) [mca]
    z_entry: float = 0.5
    L_supply: float = 6.0
    supply_pipe: str = "PEX32"
    K_supply: float = K_FIT["entrada_reservatorio"] + 4 * K_FIT["cotovelo90"] + K_FIT["registro_gaveta"] + K_FIT["filtro_Y"]
    pump: Optional[object] = "auto"   # None | 'auto' | nome de hydraulics.CP_PUMPS
    z_pump: float = 0.3
    z_low: float = 0.0             # ponto mais baixo da tubulacao pressurizada (piso) [m]
    prv_set_bar: float = 2.9       # VRP (N3/R3): >= 1 bar abaixo da entrada em falha e >= 20 % abaixo da alivio [F ficha D06F]
    relief_set_bar: float = 3.5    # alivio (R3): abertura plena = 1,10 x ajuste <= 40 mca [H-PRV-1, H-PRV-3]
    tafr_model: Optional[str] = "Heatguard ShowerSafe 24718"   # corte termoativado ASSE 1062 por ramal (R3, C-1)
    t_close_s: float = 2.0         # tempo minimo de fechamento especificado p/ o registro geral (multivoltas) [H-GOLPE-1]
    michaud_factor: float = 0.2    # t_efetivo = 0,2 t_fechamento (desaceleracao concentrada no fim do curso) [H-GOLPE-2]
    prv_dp_max_mca: float = 1.0    # perda maxima aceita na VRP aberta com tudo aberto (escolhe o DN) [H-PRV-1]
    p_set_step_bar: float = 0.1    # resolucao de ajuste do setpoint
    p_set_margin_bar: float = 0.2  # banda de controle do inversor (queda de pressao antes de religar/acelerar) [H-PUMP-4]
    # --- aquecedor e linhas
    z_heater: float = 1.5
    L_line: float = _c("L_line", 8.0)
    hot_pipe: str = "PEX25"
    K_line: float = 6 * K_FIT["cotovelo90"] + 2 * K_FIT["te_passagem"] + K_FIT["registro_gaveta"]
    heater_dh_n: float = 4.0       # perda interna do aquecedor na vazao nominal [mca] (H-AQ-1)
    insulation: TH.Insulation = field(default_factory=TH.Insulation)
    T_amb_line: float = 20.0
    # --- aquecedor travado em 45 C, sem misturador central (N1)
    T_lock: float = T_LOCK         # trava do maximo no proprio aparelho [F manuais]
    z_box_in: float = 1.1          # entrada da linha no nicho tecnico do box
    # --- distribuicao no box
    L_dist: float = 1.5
    dist_pipe: str = "SS18"
    riser_pipe: str = "SS15"
    branch_pipe: str = "SS15"
    ring_pipe: str = "SS12"
    topology: str = "centro"       # alimentacao dos arcos: centro (unica suportada nos ramais)
    q_scale_micro: float = 1.0
    q_scale_zone: float = 1.0
    Cd: float = 0.80               # bico tubular curto (l/d ~ 1-2) [H-CD-1]
    H_jet_min: float = 5.0         # carga minima no bico (jato coerente) [H-JET-1]
    H_noz_design: float = 6.0      # carga de projeto dos microjatos (bico mais desfavorecido do ramo) [H-REG-3]
    zone_pipe: str = "PEX16"
    L_zone: float = 2.5
    # --- ramal do torso (dosador dentro do grafo, I2)
    doser_dP_ref: float = 10e3     # diferencial do venturi do dosador na vazao do torso [Pa] (memoria do dosador 1.3)
    K_static_mixer: float = 9.0    # misturador estatico 6 elementos helicoidais, ref. DI 12 mm [H-K-2]
    D_static_mixer: float = 0.012
    K_avb: float = 3.0             # quebra-vacuo atmosferico DN15 [H-K-2]
    ec_crack_mca: float = 0.5      # retencao dupla EC DN15: abertura total [H-K-2]
    ec_K: float = 5.0
    K_spool: float = 2 * K_FIT["uniao"]   # carretel de CIP (2 unioes) [H-K-1]
    avb_rise: float = 0.20         # AVB >= 150 mm acima do bico mais alto do torso + corpo [H-AVB-1]
    L_stub_frac: float = 0.5       # tampao do arco a <= 0,5 DI do eixo do ultimo furo (especificacao)
    # --- termica do banho
    T_skin: float = 40.0           # temperatura desejada no corpo [H-T-2]
    t_bath_s: float = 600.0
    z_site: float = 850.0
    # --- reguladores de vazao (um conjunto por RAMAL de microjatos, a montante do carretel de CIP)
    regulators: bool = _c("regulators", True)
    reg_type: str = _c("reg_type", "E-LP")
    reg_margin_bar: float = 0.05
    reg_flow_factor: float = 1.0   # so para sensibilidade: vazao real/nominal dos reguladores (tolerancia de fabricacao)
    T_cold_inverno: float = _c("T_cold_inverno", 17.0)
    T_cold_verao: float = _c("T_cold_verao", 25.0)
    fixed: Optional[dict] = None   # hardware fixo (avaliacao de verao)
    _lay: Optional[dict] = field(default=None, repr=False)

    @property
    def lay(self) -> Dict:
        if self._lay is None:
            self._lay = load_layout(self.layout or f"espiral_{self.persons}p", **self.geo)
        return self._lay

    @property
    def T_cold(self):
        return self.T_cold_inverno if self.season == "inverno" else self.T_cold_verao

    def micro_groups(self) -> List[Group]:
        return self.lay["micro"]

    def branch_groups(self, branch: str) -> List[Group]:
        return [g for g in self.lay["micro"] if g.zone == branch]

    def zone_groups(self) -> Dict[str, List[Group]]:
        return self.lay["zones"] if self.mode == "hibrido" else {}

    @property
    def reg_tol(self) -> float:
        return H.REGULATOR_TYPES[self.reg_type]["tol"] if self.regulators else 0.0

    def reg_set(self, branch: str) -> List[float]:
        """Vazoes de catalogo dos reguladores em paralelo do ramo (soma = alvo do ramo)."""
        q = sum(g.q[i] for g in self.branch_groups(branch) for i in range(len(g.q))) * self.q_scale_micro
        return regulator_combo(q, self.reg_type)

    def q_targets_group(self, g: Group) -> np.ndarray:
        """Vazao alvo por bico; nos ramos regulados, reescalada para a soma do catalogo."""
        if g.zone in MICRO_ZONES:
            q = np.array(g.q) * self.q_scale_micro
            if self.regulators:
                tot = sum(sum(x.q) for x in self.branch_groups(g.zone)) * self.q_scale_micro
                q = q * (sum(self.reg_set(g.zone)) / tot)
            return q
        return np.array(g.q) * self.q_scale_zone

    def Q_branch(self, branch: str) -> float:
        return float(sum(self.q_targets_group(g).sum() for g in self.branch_groups(branch)))

    def Q_targets(self) -> Tuple[float, float]:
        qm = sum(self.Q_branch(b) for b in MICRO_ZONES)
        qz = sum(self.q_targets_group(g).sum() for gs in self.zone_groups().values() for g in gs)
        return float(qm), float(qm + qz)

    def label(self):
        return f"{self.persons}p-{self.mode}-{self.supply}-{self.fuel}-{self.season}"


def regulator_combo(q_lpm: float, rtype: str = "E-LP") -> List[float]:
    """Menor conjunto de reguladores de catalogo (PCR-E) em paralelo cuja soma e a mais
    proxima de q (desempate: vazoes mais iguais). Respeita a faixa da familia."""
    lo, hi = H.REGULATOR_TYPES[rtype]["q_range_lpm"]
    cat = [c for c in H.REGULATOR_FLOWS_LPM if lo <= c <= hi]
    best = None
    for n in range(1, 5):
        def rec(start, k, acc):
            if k == 0:
                yield list(acc)
                return
            for i in range(start, len(cat)):
                acc.append(cat[i])
                yield from rec(i, k - 1, acc)
                acc.pop()
        for combo in rec(0, n, []):
            key = (round(abs(sum(combo) - q_lpm), 9), max(combo) - min(combo))
            if best is None or key < best[0]:
                best = (key, combo)
        if best and best[0][0] < 1e-9:
            break
    return sorted(best[1], reverse=True)


# ===================================================================== construcao da rede
def _arc(net, prefix, s_noz, feeds, D, eps, items, z, T, tag, design, demand_nodes):
    """Arco (coletor) com bicos em s_noz alimentado em `feeds` [(s, no)]. Em modo `design` os bicos
    viram consumos fixos (items = vazoes alvo em m3/s); senao items = elementos-bico."""
    pts = [(float(si), "noz", i) for i, si in enumerate(s_noz)] + [(float(sf), "feed", n) for sf, n in feeds]
    pts.sort(key=lambda t: t[0])
    outs, names = [], []
    for si, kind, ref in pts:
        if kind == "noz":
            nn = f"{prefix}_n{ref}"
            if design:
                net.add_node(nn, z=z, demand=items[ref])
                demand_nodes.append(nn)
                outs.append(nn)
            else:
                net.add_node(nn, z=z)
                outs.append(net.add_outlet(f"{prefix}_b{ref}", nn, items[ref], z=z, tag=tag))
            names.append(nn)
        else:
            names.append(ref)
    for k in range(len(pts) - 1):
        L = max(pts[k + 1][0] - pts[k][0], 0.01)
        net.add_link(f"{prefix}_s{k}", names[k], names[k + 1], H.Pipe(D=D, L=L, eps=eps, T=T), tag="tubo")
    key = (lambda o: int(o.rsplit("_b", 1)[1])) if not design else (lambda o: int(o.rsplit("_n", 1)[1]))
    outs.sort(key=key)
    return outs


def torso_doser_venturi(p: Params) -> DS.Venturi:
    """Venturi do dosador projetado para a vazao REGULADA do torso (Q_ref = soma do catalogo)."""
    return DS.Venturi.design(p.Q_branch("torso") * LPM, p.doser_dP_ref)


def build_network(p: Params, hw: Dict, mode: str = "tudo", design: bool = False):
    """Grafo da rede. hw: heater, n, T_mix, T_hot (ajuste do aquecedor), pump, p_set, prv, d_micro{arco}, d_zone{sub}.
    mode: 'pernas' (servico: so pernas), 'micro' (pernas + torso), 'tudo' (+ zonas do hibrido).
    design=True: bicos = consumos fixos, reguladores = queda igual a ativacao, carga 0 no SPLIT."""
    net = H.Network()
    T_mix, T_hot = hw["T_mix"], hw["T_hot"]
    rho = float(P.rho_w(T_mix))
    ids = dict(micro={}, zones={}, demand_nodes=[], branch_in={}, spool={}, regs={})
    if design:
        net.add_node("SPLIT", z=p.z_pump, head=0.0)
    else:
        sp = PIPES[p.supply_pipe]
        succ = H.Pipe.from_spec(sp, p.L_supply, p.K_supply, T=p.T_cold)
        if p.supply == "gravidade":
            H_src = p.z_tank
            net.add_node("SRC", z=p.z_tank, head=H_src)
            z_in = p.z_pump
        else:
            H_src = p.z_entry + p.p_rede_mca
            net.add_node("SRC", z=p.z_entry, head=H_src)
            z_in = p.z_entry
        net.add_node("PUMP_IN", z=z_in)
        net.add_link("succao", "SRC", "PUMP_IN", succ, tag="tubo")
        net.add_node("PUMP_OUT", z=p.z_pump)
        if hw["pump"]:
            net.add_link("bomba", "PUMP_IN", "PUMP_OUT",
                         H.ConstantPressurePump(H.CP_PUMPS[hw["pump"]], hw.get("p_set_eff", hw["p_set"]), H_src, p.z_pump, succ), tag="bomba")
        else:
            net.add_link("bomba", "PUMP_IN", "PUMP_OUT", H.Pipe.from_spec(sp, 0.5, 0.0, T=p.T_cold), tag="tubo")
        net.add_node("SPLIT", z=p.z_pump)
        if hw.get("prv"):
            net.add_link("vrp", "PUMP_OUT", "SPLIT", H.KvValve(hw["prv"][2], T=p.T_cold), tag="vrp")
        else:
            net.add_link("vrp", "PUMP_OUT", "SPLIT", H.Pipe.from_spec(sp, 0.2, 0.0, T=p.T_cold), tag="tubo")
    # ---- aquecedor(es) travado(s) em 45 C e linha quente ate o box: TODA a vazao passa por ele (N1)
    hp = PIPES[p.hot_pipe]
    hot = H.Series([H.Pipe.from_spec(hp, 1.0, 2 * K_FIT["cotovelo90"], T=p.T_cold),
                    H.Heater(hw["heater"].q20(p.fuel) * hw["n"], p.heater_dh_n),
                    H.Pipe.from_spec(hp, p.L_line, p.K_line, T=T_hot)])
    net.add_node("MIX", z=p.z_box_in)
    net.add_link("aquecedor", "SPLIT", "MIX", hot, tag="aquecedor")
    net.add_node("DIST", z=0.3)
    net.add_link("dist", "MIX", "DIST", H.Pipe.from_spec(PIPES[p.dist_pipe], p.L_dist,
                                                         2 * K_FIT["cotovelo90"] + K_FIT["registro_gaveta"], T=T_mix), tag="tubo")
    rg, bp = PIPES[p.ring_pipe], PIPES[p.branch_pipe]
    sc = p.lay["s_c"]

    def regs_and_spool(b, n_from):
        """registro(s) de vazao em paralelo + carretel de CIP; devolve o no a jusante do carretel."""
        n_reg = f"{b}_REG"
        net.add_node(n_reg, z=0.3)
        flows = p.reg_set(b) if p.regulators else []
        if flows:
            for j, q in enumerate(flows):
                el = (H.KLoss(K=0.0, D=bp.ID, h0=H.make_regulator(q, p.reg_type, p.reg_margin_bar, rho).dh_act) if design
                      else H.make_regulator(q * p.reg_flow_factor, p.reg_type, p.reg_margin_bar, rho))
                net.add_link(f"reg_{b}{j}", n_from, n_reg, el, tag="regulador")
        else:
            net.add_link(f"reg_{b}0", n_from, n_reg, H.Pipe.from_spec(bp, 0.1, 0.0, T=T_mix), tag="tubo")
        ids["regs"][b] = [f"reg_{b}{j}" for j in range(max(1, len(flows)))]
        n_sp = f"{b}_CIP"
        net.add_node(n_sp, z=0.3)
        net.add_link(f"carretel_{b}", n_reg, n_sp, H.KLoss(K=p.K_spool, D=bp.ID), tag="carretel")
        ids["spool"][b] = n_sp
        return n_sp

    def arc_items(k, g):
        q = p.q_targets_group(g)
        if design:
            return [qi * LPM for qi in q]
        return [H.Orifice(d=hw["d_micro"][k], Cd=p.Cd, T=T_mix) for _ in g.s]

    groups = p.micro_groups()
    ids["tafr"] = {}

    def tafr(b, n_from, q_lpm):
        """corte termoativado ASSE 1062 na entrada do ramal (R3, C-1); devolve o no a jusante."""
        if not p.tafr_model:
            return n_from
        n = H.tafr_count(p.tafr_model, q_lpm)
        nt = f"{n_from}_TAFR"
        net.add_node(nt, z=0.3)
        net.add_link(f"tafr_{b}", n_from, nt, H.tafr_element(p.tafr_model, n), tag="tafr")
        ids["tafr"][b] = dict(n=n, Q_lpm=q_lpm)
        return nt

    def branch_q(b):
        if p.regulators and p.reg_set(b):
            return float(sum(p.reg_set(b))) * (1 + p.reg_tol)
        return float(sum(p.q_targets_group(g).sum() for g in groups if g.zone == b))
    # ---- ramal PERNAS: corte termico -> reguladores -> carretel -> riser ascendente -> arcos
    net.add_node("PERNAS_IN", z=0.3)
    net.add_link("te_pernas", "DIST", "PERNAS_IN", H.Pipe.from_spec(bp, 0.3, K_FIT["te_ramal"], T=T_mix), tag="tubo")
    ids["branch_in"]["pernas"] = "PERNAS_IN"
    n0 = regs_and_spool("pernas", tafr("pernas", "PERNAS_IN", branch_q("pernas")))
    prev, zprev = n0, 0.3
    for k, g in enumerate(groups):
        if g.zone != "pernas":
            continue
        rn = f"RP_{k}"
        net.add_node(rn, z=g.z)
        net.add_link(f"riser_p{k}", prev, rn, H.Pipe.from_spec(PIPES[p.riser_pipe], g.z - zprev + (0.3 if prev == n0 else 0.0),
                                                                K_FIT["te_passagem"] + (K_FIT["cotovelo90"] if prev == n0 else 0.0), T=T_mix), tag="tubo")
        ids["micro"][k] = _arc(net, f"A{k}", g.s, [(sc, rn)], rg.ID, rg.eps, arc_items(k, g), g.z, T_mix, "bico", design,
                               ids["demand_nodes"])
        prev, zprev = rn, g.z
    # ---- ramal TORSO (dosador no grafo)
    if mode in ("micro", "tudo"):
        tg = [(k, g) for k, g in enumerate(groups) if g.zone == "torso"]
        net.add_node("TORSO_IN", z=0.3)
        net.add_link("registro_torso", "DIST", "TORSO_IN",
                     H.Pipe.from_spec(bp, 0.3, K_FIT["te_ramal"] + K_FIT["registro_gaveta"], T=T_mix), tag="tubo")
        net.add_node("TORSO_EC", z=0.3)
        n_t = tafr("torso", "TORSO_IN", branch_q("torso"))
        net.add_link("ec_torso", n_t, "TORSO_EC", H.KLoss(K=p.ec_K, D=bp.ID, h0=p.ec_crack_mca), tag="retencao")
        ids["branch_in"]["torso"] = "TORSO_IN"
        n0 = regs_and_spool("torso", "TORSO_EC")
        v = torso_doser_venturi(p)
        K_v = v.loss_frac * (1 - v.beta**4) / (v.Cv**2 * v.beta**4)
        net.add_node("VENTURI_OUT", z=0.3)
        net.add_link("venturi", n0, "VENTURI_OUT", H.Series([H.Pipe(D=v.D1, L=0.12, eps=15e-6, T=T_mix), H.KLoss(K=K_v, D=v.D1)]),
                     tag="venturi")
        net.add_node("SMIX_OUT", z=0.3)
        net.add_link("misturador_estatico", "VENTURI_OUT", "SMIX_OUT",
                     H.Series([H.Pipe(D=p.D_static_mixer, L=0.10, eps=7e-6, T=T_mix), H.KLoss(K=p.K_static_mixer, D=p.D_static_mixer)]),
                     tag="misturador_estatico")
        z_top = max(g.z for _, g in tg)
        z_avb = z_top + p.avb_rise
        net.add_node("AVB_IN", z=z_avb)
        net.add_link("pescoco_avb", "SMIX_OUT", "AVB_IN", H.Pipe.from_spec(PIPES[p.riser_pipe], z_avb - 0.3 + 0.3,
                                                                           2 * K_FIT["cotovelo90"], T=T_mix), tag="tubo")
        net.add_node("AVB_OUT", z=z_avb)
        net.add_link("avb", "AVB_IN", "AVB_OUT", H.KLoss(K=p.K_avb, D=bp.ID), tag="avb")
        prev, zprev = "AVB_OUT", z_avb
        for k, g in sorted(tg, key=lambda kg: -kg[1].z):      # descida: arco mais alto primeiro
            rn = f"RT_{k}"
            net.add_node(rn, z=g.z)
            net.add_link(f"descida_t{k}", prev, rn, H.Pipe.from_spec(PIPES[p.riser_pipe], zprev - g.z + (0.1 if prev == "AVB_OUT" else 0.0),
                                                                     K_FIT["te_passagem"] + (K_FIT["curva90"] if prev == "AVB_OUT" else 0.0),
                                                                     T=T_mix), tag="tubo")
            ids["micro"][k] = _arc(net, f"A{k}", g.s, [(sc, rn)], rg.ID, rg.eps, arc_items(k, g), g.z, T_mix, "bico", design,
                                   ids["demand_nodes"])
            prev, zprev = rn, g.z
    # ---- zonas fortes (hibrido)
    if mode == "tudo":
        zpipe = PIPES[p.zone_pipe]
        for zn, gs in p.zone_groups().items():
            zr = f"Z_{zn}"
            net.add_node(zr, z=0.3)
            net.add_link(f"reg_{zn}", "DIST", zr, H.Pipe.from_spec(zpipe, 0.3, K_FIT["registro_gaveta"] + K_FIT["te_ramal"], T=T_mix),
                         tag="tubo")
            zs = f"{zn}_CIP"
            net.add_node(zs, z=0.3)
            zt = tafr(zn, zr, float(sum(p.q_targets_group(g).sum() for g in gs)))
            net.add_link(f"carretel_{zn}", zt, zs, H.KLoss(K=p.K_spool, D=zpipe.ID), tag="carretel")
            ids["spool"][zn] = zs
            ids["zones"][zn] = []
            heads = {}
            for j, g in enumerate(gs):
                hkey = (zn, g.z, g.name.split("#")[1].split(":")[0] if "#" in g.name else j)
                if hkey not in heads:          # um ramal PEX por disco do teto (chuva + anel juntos) ou por arco
                    head = f"ZH_{zn}{len(heads)}"
                    net.add_node(head, z=g.z)
                    net.add_link(f"zp_{zn}{len(heads)}", zs, head,
                                 H.Pipe.from_spec(zpipe, p.L_zone + g.z - 0.3, 3 * K_FIT["cotovelo90"], T=T_mix), tag="tubo")
                    heads[hkey] = head
                head = heads[hkey]
                q = p.q_targets_group(g)
                gn = f"{zn}{j}"
                if g.kind == "disc":
                    for i, qi in enumerate(q):
                        if design:     # bicos do disco/anel na mesma carga do no (perda interna desprezada, H-HID-2)
                            net.nodes[head].demand += qi * LPM
                            ids["zones"][zn].append(head)
                        else:
                            ids["zones"][zn].append(net.add_outlet(f"{gn}_b{i}", head, H.Orifice(d=hw["d_zone"][g.sub], Cd=p.Cd, T=T_mix),
                                                                   z=g.z, tag="forte"))
                else:
                    sc_ = 0.5 * (min(g.s) + max(g.s))
                    items = [qi * LPM for qi in q] if design else [H.Orifice(d=hw["d_zone"][g.sub], Cd=p.Cd, T=T_mix) for _ in q]
                    ids["zones"][zn] += _arc(net, f"Zarc_{gn}", g.s, [(sc_, head)], rg.ID, rg.eps, items, g.z, T_mix, "forte", design,
                                             ids["demand_nodes"])
    return net, ids


# ===================================================================== termica
def thermal_targets(p: Params, d_nozzle: float, v_jet: float) -> Dict:
    """Temperatura de saida necessaria: gota de Rayleigh (1.89 d_bico) voando a distancia
    MEDIA bico-pele dos microjatos; ambiente do inicio do banho (22 C, UR 60 %) [H-T-5]."""
    amb = TH.Ambient(T=22.0, RH=0.60, z_site=p.z_site)
    jb = TH.jet_breakup_length(d_nozzle, v_jet, p.T_skin)
    d_drop = jb["d_drop_rayleigh"]
    dists = np.concatenate([g.dist for g in p.micro_groups()])
    s_mean = float(dists.mean())
    req = TH.required_outlet_temperature(p.T_skin, d_drop, v_jet, s_mean, amb, angle_deg=5.0)
    T0 = req["T0"]
    near = TH.droplet_flight(d_drop, T0, v_jet, float(dists.min()), amb, 5.0)["T_arrival"]
    far = TH.droplet_flight(d_drop, T0, v_jet, float(dists.max()), amb, 5.0)["T_arrival"]
    return dict(T_mix_nozzle=T0, dT_drop=T0 - p.T_skin, d_drop_mm=d_drop * 1e3, L_break_m=jb["L_break_m"],
                We=jb["We"], Re_jet=jb["Re"], s_mean=s_mean, s_min=float(dists.min()), s_max=float(dists.max()),
                T_arr_near=near, T_arr_far=far)


def _thermal_state(p: Params, Q_all: float, Q_min_user: float, heater=None, n_heat=None, T_mix0=None):
    """Sem misturador (N1): toda a agua passa pelo aquecedor. T exigida na saida do aquecedor =
    T_mist no bico (gota) + perda na distribuicao + perda na linha; o ajuste e o MENOR valor da lista
    discreta do modelo que atende, limitado pela trava de 45 C. Seleciona o aquecedor se heater=None."""
    d_ref = H.nozzle_diameter(1.0 * p.q_scale_micro, p.H_noz_design, p.Cd)
    v_jet = p.Cd * math.sqrt(2 * P.G * p.H_noz_design)
    tt = thermal_targets(p, d_ref, v_jet)
    dist_loss = TH.line_outlet_temperature(PIPES[p.dist_pipe], None, p.L_dist + 1.5, Q_all, tt["T_mix_nozzle"] + 0.1, 24.0)
    T_need_box = tt["T_mix_nozzle"] + dist_loss["dT"]
    line0 = TH.line_outlet_temperature(PIPES[p.hot_pipe], p.insulation, p.L_line, Q_all, T_need_box + 0.1, p.T_amb_line)
    T_req = T_need_box + line0["dT"]

    def state(h, n):
        Ts = h.setpoint_for(T_req, p.T_lock) if h.lockable else None
        if Ts is None:
            return None
        line = TH.line_outlet_temperature(PIPES[p.hot_pipe], p.insulation, p.L_line, Q_all, Ts, p.T_amb_line)
        P_req = TH.power_heat(Q_all, p.T_cold, Ts, T_vol=Ts)       # o aquecedor leva TODA a vazao de T_fria a T_ajuste
        return dict(T_set=Ts, T_req=T_req, T_mix=line["T_out"] - dist_loss["dT"], T_box=line["T_out"], x_hot=1.0, P_req=P_req,
                    line=line, T_hot_arr=line["T_out"], thermal=tt, v_jet=v_jet, d_ref=d_ref, heater=h, n=n)
    if heater:
        st = state(heater, n_heat)
        if st is None:
            raise ValueError(f"{heater.name}: sem ajuste <= {p.T_lock} C que atenda {T_req:.2f} C")
        return st
    cands = sorted([h for h in HEATERS if h.lockable], key=lambda h: h.P_util(p.fuel))
    for n in (1, 2, 3):
        for h in cands:
            st = state(h, n)
            if st and n * h.P_util(p.fuel) >= 1.05 * st["P_req"] and Q_min_user * (1 - p.reg_tol) / n >= h.q_ign_lpm:
                return st
    raise ValueError("nenhum arranjo de aquecedores com trava de 45 C atende")


def select_heater(p: Params, Q_all: float, Q_min_user: float) -> Dict:
    """Menor arranjo (n unidades iguais) de aquecedores COM TRAVA DE 45 C documentada que atende
    P_util >= 1,05 P_req e Q_menor_modo(1-tol)/n >= vazao de acionamento."""
    st = _thermal_state(p, Q_all, Q_min_user)
    return dict(model=st["heater"], n=st["n"])


# ===================================================================== tubos
PIPE_FAMILIES = {
    "supply": ["PEX20", "PEX25", "PEX32", "PEX40"],
    "hot": ["PEX16", "PEX20", "PEX25", "PEX32", "PEX40"],
    "cold": ["PEX16", "PEX20", "PEX25", "PEX32", "PEX40"],
    "dist": ["SS15", "SS18", "SS22", "SS28"],
    "riser": ["SS12", "SS15", "SS18", "SS22", "SS28"],
    "ring": ["SS10", "SS12", "SS15", "SS18"],
    "zone": ["PEX16", "PEX20", "PEX25"],
}


def size_pipes(p: Params, v_lim: float = 2.0, ring_min: str = "SS12", x_hot: Optional[Tuple[float, float]] = None,
               margin: float = 0.97):
    """Menor diametro de cada familia com V <= margin*v_lim na vazao de projeto (H-VEL-1; a margem
    de 3 % cobre a deriva dos reguladores). Fracao quente: estimada ou a real nas DUAS estacoes
    (`x_hot` = (x_verao, x_inverno)): a linha quente usa a maior e a fria a menor."""
    q_micro, q_all = p.Q_targets()
    x_hi = 1.0                       # sem misturador: a linha quente leva toda a vazao (N1)
    vl = v_lim * margin

    def pick(fam, q_lpm, start=None):
        names = PIPE_FAMILIES[fam]
        if start:
            names = names[names.index(start):]
        for n in names:
            if q_lpm * LPM / PIPES[n].A <= vl:
                return n
        return names[-1]
    p.supply_pipe = pick("supply", q_all)
    p.hot_pipe = pick("hot", x_hi * q_all)
    p.dist_pipe = pick("dist", q_all)
    qb = max(p.Q_branch(b) for b in MICRO_ZONES)
    p.branch_pipe = pick("riser", qb)
    p.riser_pipe = pick("riser", qb)
    q_ring = max(p.q_targets_group(g).sum() for g in p.micro_groups())
    p.ring_pipe = pick("ring", 0.5 * q_ring, start=ring_min)
    qz_tot = [sum(p.q_targets_group(g).sum() for g in gs) for gs in p.zone_groups().values()]
    p.zone_pipe = pick("zone", max(qz_tot or [0]))
    return p


def _manifold_volume_L(p: Params) -> float:
    rg, rp = PIPES[p.ring_pipe], PIPES[p.riser_pipe]
    L_arc = sum(max(g.s) - min(g.s) for g in p.micro_groups())
    L_ris = 2 * max(g.z for g in p.micro_groups()) + 2 * p.avb_rise
    return 1e3 * (L_arc * rg.A + L_ris * rp.A + p.L_dist * PIPES[p.dist_pipe].A)


# ===================================================================== projeto
def _hw_base(p, th, mixer, pump, p_set, prv, d_micro, d_zone):
    return dict(heater=th["heater"], n=th["n"], x_hot=1.0, T_mix=th["T_mix"], T_hot=th["T_set"], T_set=th["T_set"],
                pump=pump, p_set=p_set, prv=prv, d_micro=d_micro, d_zone=d_zone)


def _requirements(p: Params, hw: Dict, mode: str):
    """Resolve a rede com vazoes impostas (carga 0 no SPLIT) e devolve as cotas inferiores da carga no
    SPLIT para cada requisito, as cargas relativas nos bicos e a perda total ate cada ramo."""
    net, ids = build_network(p, hw, mode, design=True)
    sol = net.solve()
    heads = sol.H
    nodes = net.nodes
    req = {}
    # microjatos: o bico mais desfavorecido de cada ramo regulado recebe H_noz_design
    for b in MICRO_ZONES:
        nn = [n for k, outs in ids["micro"].items() if p.micro_groups()[k].zone == b for n in outs]
        if nn:
            req[f"bicos_{b}"] = max(nodes[n].z + p.H_noz_design - heads[n] for n in nn)
    for zn, nn in ids["zones"].items():
        req[f"bicos_{zn}"] = max(nodes[n].z + p.H_jet_min - heads[n] for n in nn)
    # aquecedor: p_entrada >= p_min (toda a vazao passa por ele)
    Q = sol.Q["aquecedor"]
    hl = next(l.el for l in net.links if l.name == "aquecedor")
    req["aquecedor_p_min"] = hw["heater"].p_min_mca + p.z_heater + hl.parts[0].h(Q)
    return req, sol, ids, net


def design(p: Params, verbose=False) -> Dict:
    """Dimensionamento completo de um cenario: termica -> aquecedor -> misturador -> cotas de pressao
    (vazoes impostas) -> diametros dos furos -> UMA bomba de pressao constante (setpoint minimo) ->
    verificacao na rede real (modos pernas/micro/tudo)."""
    size_pipes(p)
    Qm, Qa = p.Q_targets()
    th = _thermal_state(p, Qa, Qm)
    ps = _season(p, "verao" if p.season == "inverno" else "inverno")
    th_s = _thermal_state(ps, Qa, Qm, heater=th["heater"], n_heat=th["n"])
    th["other_season"] = (ps, th_s)
    mixer = None
    if p.supply == "rede":
        pumps = [None]
    elif p.pump == "auto":
        pumps = sorted(H.CP_PUMPS, key=lambda k: (H.CP_PUMPS[k].P_W, H.CP_PUMPS[k].c0))
    else:
        pumps = [p.pump]
    res = None
    for pump in pumps:
        try:
            res = _design_with(p, th, mixer, pump, verbose)
        except (RuntimeError, ValueError, np.linalg.LinAlgError) as e:
            if verbose:
                print("falhou", pump, e)
            continue
        if res["ok"]:
            break
    return res


def _design_with(p: Params, th: Dict, mixer, pump, verbose=False, fixed: Optional[Dict] = None):
    groups = p.micro_groups()
    zg = p.zone_groups()
    mode_all = "tudo" if zg else "micro"
    Qm, Qa = p.Q_targets()
    rho_c = float(P.rho_w(p.T_cold))
    bar = 1e5 / (rho_c * P.G)
    if fixed:
        d_micro, d_zone, p_set, prv = dict(fixed["d_micro"]), dict(fixed["d_zone"]), fixed["p_set"], fixed["prv"]
        hw = _hw_base(p, th, mixer, pump, p_set, prv, d_micro, d_zone)
        req, sol_d, ids_d, net_d = _requirements(p, hw, mode_all)
        H_split_req = max(req.values())
    else:
        hw = _hw_base(p, th, mixer, pump, None, None, {}, {})
        req, sol_d, ids_d, net_d = _requirements(p, hw, mode_all)
        req_own = dict(req)             # cotas na estacao de projeto: definem os furos dos ramos regulados
        if th.get("other_season"):      # mesma bomba e furos devem atender a outra estacao (fracao quente diferente)
            ps, th_s = th["other_season"]
            req_s, *_ = _requirements(ps, _hw_base(ps, th_s, mixer, pump, None, None, {}, {}), mode_all)
            req = {k: max(v, req_s[k]) for k, v in req.items()}
        H_split_req = max(req.values())
        crit = max(req, key=req.get)
        # ---- VRP de seguranca (so com bomba): menor DN com perda <= prv_dp_max na vazao total
        prv = None
        if pump:
            for nm, D, kvs in H.PRV_MODELS:
                if H.KvValve(kvs, T=p.T_cold).h(Qa * LPM) <= p.prv_dp_max_mca:
                    prv = (nm, D, kvs)
                    break
            prv = prv or H.PRV_MODELS[-1]
            h_prv = H.KvValve(prv[2], T=p.T_cold).h(Qa * LPM)
            p_set_bar = math.ceil(((H_split_req + h_prv - p.z_pump) / bar + p.p_set_margin_bar) / p.p_set_step_bar - 1e-9) * p.p_set_step_bar
            p_set_bar = max(p_set_bar, H.CP_SETPOINT_RANGE_BAR[0])
            p_set = p_set_bar * bar
            H_split = p.z_pump + p_set - p.p_set_margin_bar * bar - h_prv   # zonas no fundo da banda de controle
        else:
            p_set = None
            H_split = None   # depende da fonte; definido na solucao real
        # ---- diametros: ramos regulados no ponto em que o proprio ramo e critico
        d_micro = {}
        for b in MICRO_ZONES:
            ks = [k for k, g in enumerate(groups) if g.zone == b]
            if not ks:
                continue
            # com regulador o ramo absorve o excesso: furo dimensionado no ponto critico do proprio ramo;
            # sem regulador o furo e dimensionado na carga real (fundo da banda de controle), como as zonas
            Hs_b = req_own[f"bicos_{b}"] if p.regulators else (H_split if H_split is not None else _source_split_head(p, Qa))
            for k in ks:
                hk = [sol_d.H[n] + Hs_b - net_d.nodes[n].z for n in ids_d["micro"][k]]
                d_micro[k] = H.nozzle_diameter(float(p.q_targets_group(groups[k]).mean()), float(np.mean(hk)), p.Cd)
        # ---- zonas (nao reguladas): furo que da a vazao alvo na carga REAL com tudo aberto
        d_zone = {}
        if zg:
            Hs = H_split if H_split is not None else _source_split_head(p, Qa)
            subs = {}
            for zn, gs in zg.items():
                nn = iter(ids_d["zones"][zn])
                for g in gs:
                    for qi in p.q_targets_group(g):
                        n = next(nn)
                        subs.setdefault(g.sub, []).append((qi, sol_d.H[n] + Hs - net_d.nodes[n].z))
            for sub, lst in subs.items():
                hmean = float(np.mean([h for _, h in lst]))
                d_zone[sub] = H.nozzle_diameter(float(np.mean([q for q, _ in lst])), max(hmean, 1e-3), p.Cd)
        hw = _hw_base(p, th, mixer, pump, p_set, prv, d_micro, d_zone)
    # ---- rede REAL nos modos de uso; a bomba e verificada no PIOR ponto da banda de controle
    if hw["p_set"]:
        hw["p_set_eff"] = hw["p_set"] - p.p_set_margin_bar * bar
    sols = {}
    for mode in (("pernas", "micro", "tudo") if zg else ("pernas", "micro")):
        net, ids = build_network(p, hw, mode)
        sols[mode] = (net.solve(), ids)
    if "tudo" not in sols:
        sols["tudo"] = sols["micro"]
    # balanco termico final na vazao RESOLVIDA (inclui a deriva dos reguladores), mesmo aquecedor
    Q_solved = sols["tudo"][0].Q["aquecedor"] / LPM
    th = dict(_thermal_state(p, Q_solved, Qm, heater=th["heater"], n_heat=th["n"]),
              other_season=th.get("other_season"))
    checks = verify(p, sols, hw, th, req)
    sol_m, ids_m = sols["micro"]
    sol_a, ids_a = sols["tudo"]
    sol_l, ids_l = sols["pernas"]
    Q_all = sol_a.Q["aquecedor"] / LPM
    Q_mic = sol_m.Q["aquecedor"] / LPM
    th_hot_arr = th["T_hot_arr"]
    gas = TH.gas_per_bath(th["P_req"], p.t_bath_s, eta_pci(p.fuel), TH.FUELS[p.fuel])
    w = TH.warmup(PIPES[p.hot_pipe], p.L_line + 1.0, Q_all, th["T_set"], p.T_amb_line, 5.0,
                  V_extra_L=_manifold_volume_L(p), ins=p.insulation)
    gas_tot = TH.gas_per_bath(th["P_req"], p.t_bath_s, eta_pci(p.fuel), TH.FUELS[p.fuel], E_extra_J=w["E_line_kJ"] * 1e3)
    allk = sorted(ids_m["micro"])
    q_micro = np.array([sol_m.Q[o] for k in allk for o in ids_m["micro"][k]])
    q_micro_all = np.array([sol_a.Q[o] for k in allk for o in ids_a["micro"][k]])
    q_zone_all = {zn: H.uniformity([sol_a.Q[o] for o in ids_a["zones"][zn]]) for zn in zg}
    purge = torso_purge(p, sol_m, ids_m)
    cip = cip_plan(p, sols)
    return dict(
        label=p.label(), layout=p.lay["name"], ok=checks["ok"],
        pump=pump, n_pumps=1 if pump else 0,
        p_set_bar=(hw["p_set"] / bar if hw["p_set"] else None), p_set_mca=hw["p_set"],
        prv=(dict(name=hw["prv"][0], kvs=hw["prv"][2], set_bar=p.prv_set_bar, set_mca=p.prv_set_bar * bar,
                  relief_bar=p.relief_set_bar, relief_mca=p.relief_set_bar * bar) if hw["prv"] else None),
        pipes=dict(supply=p.supply_pipe, hot=p.hot_pipe, dist=p.dist_pipe, branch=p.branch_pipe,
                   riser=p.riser_pipe, ring=p.ring_pipe, zone=p.zone_pipe),
        heater=th["heater"].name, n_heaters=th["n"], heater_P_util_kW=th["n"] * th["heater"].P_util(p.fuel) / 1e3,
        P_req_kW=th["P_req"] / 1e3, Q_micro_lpm=Q_mic, Q_all_lpm=Q_all, Q_pernas_lpm=sol_l.Q["aquecedor"] / LPM,
        Q_targets=p.Q_targets(), Q_hot_lpm=Q_all, x_hot=1.0, T_cold=p.T_cold, T_hot=th["T_set"],
        heater_setpoint_C=th["T_set"], heater_T_req_C=th["T_req"], T_lock_C=p.T_lock, heater_lock=th["heater"].lock45,
        T_box_C=th["T_box"],
        T_hot_arrival=th_hot_arr, T_mix=th["T_mix"], dT_line=th["line"]["dT"], line_loss_W=th["line"]["loss_W"],
        thermal=th["thermal"],
        tafr=(dict(model=p.tafr_model, branches=checks.get("tafr", {}), trip_low_C=checks.get("tafr_trip_low_C"),
                   trip_high_C=checks.get("tafr_trip_high_C"), margin_K=checks.get("tafr_margin_K"),
                   n_total=sum(e["n"] for e in checks.get("tafr", {}).values())) if p.tafr_model else None),
        transient=checks.get("transient"),
        torso=dict(micro=_torso_stats(p, sol_m, ids_m, th["T_mix"]), all=_torso_stats(p, sol_a, ids_a, th["T_mix"]),
                   Q_ref_lpm=p.Q_branch("torso"), venturi_dt_mm=torso_doser_venturi(p).dt * 1e3),
        regulators=(dict(type=p.reg_type, tol=p.reg_tol, sets={b: p.reg_set(b) for b in MICRO_ZONES},
                         flows_lpm=[float(p.q_targets_group(g).sum()) for g in groups],   # vazao por ARCO (z crescente), ramais regulados
                         dh_act_mca=checks.get("reg_dh_act_mca"), dp_min_mca=checks.get("reg_dp_min_mca"),
                         q_ratio_min=checks.get("reg_q_ratio_min")) if p.regulators else None),
        arcs=[dict(k=k, zone=groups[k].zone, z=groups[k].z, n=len(groups[k].s), d_mm=hw["d_micro"][k] * 1e3,
                   q_lpm=float(p.q_targets_group(groups[k]).mean())) for k in allk],
        d_nozzles_mm=[round(hw["d_micro"][k] * 1e3, 4) for k in allk],
        d_zone_mm={k: round(v * 1e3, 4) for k, v in hw["d_zone"].items()},
        requirements=req, v_jet=th["v_jet"], n_micro=len(q_micro),
        uniform_micro=H.uniformity(q_micro), uniform_micro_allopen=H.uniformity(q_micro_all), uniform_zones=q_zone_all,
        warmup=w, gas=gas, gas_total=gas_tot, checks=checks, purge=purge, cip=cip,
        _hw=dict(heater=th["heater"], n=th["n"], d_micro=hw["d_micro"], d_zone=hw["d_zone"], pump=pump, p_set=hw["p_set"],
                 prv=hw["prv"], mixer=None,
                 pipes={a: getattr(p, a) for a in ("supply_pipe", "hot_pipe", "dist_pipe", "branch_pipe",
                                                   "riser_pipe", "ring_pipe", "zone_pipe")}),
    )


def _season(p: Params, season: str) -> Params:
    q = copy.copy(p)
    q.season = season
    return q


def _source_split_head(p: Params, Q_lpm: float) -> float:
    """Carga no SPLIT sem bomba (rede/gravidade direta) na vazao Q."""
    sp = PIPES[p.supply_pipe]
    H_src = p.z_tank if p.supply == "gravidade" else p.z_entry + p.p_rede_mca
    Q = Q_lpm * LPM
    return (H_src - H.Pipe.from_spec(sp, p.L_supply, p.K_supply, T=p.T_cold).h(Q)
            - H.Pipe.from_spec(sp, 0.5, 0.0, T=p.T_cold).h(Q) - H.Pipe.from_spec(sp, 0.2, 0.0, T=p.T_cold).h(Q))


def _torso_stats(p: Params, sol, ids, T: float) -> Dict:
    """Vazao e pressoes do ramo do TORSO (onde injeta o dosador)."""
    ks = [k for k, g in enumerate(p.micro_groups()) if g.zone == "torso"]
    if not ks or not all(k in ids["micro"] for k in ks):
        return dict(Q_lpm=0.0, n_nozzles=0)
    lk = {l.name: l for l in sol.net.links}
    f = float(P.rho_w(T)) * P.G / 1e5
    q = sum(sol.Q[o] for k in ks for o in ids["micro"][k]) / LPM
    pn = [sol.p_mca(lk[o].n1) * f for k in ks for o in ids["micro"][k]]
    v_in = sol.p_mca(lk["venturi"].n1) * f
    return dict(Q_lpm=q, p_nozzle_bar=float(np.mean(pn)), p_nozzle_bar_min=float(min(pn)), p_nozzle_bar_max=float(max(pn)),
                p_venturi_in_bar=v_in, dp_venturi_perm_mca=lk["venturi"].el.h(sol.Q["venturi"]),
                dp_static_mixer_mca=lk["misturador_estatico"].el.h(sol.Q["misturador_estatico"]),
                dp_avb_mca=lk["avb"].el.h(sol.Q["avb"]), dp_ec_mca=lk["ec_torso"].el.h(sol.Q["ec_torso"]),
                n_nozzles=len(pn))


# ===================================================================== purga (I6) na geometria real
def branch_flush_paths(sol, start: str, c0_ppm: float, c1_ppm: float, T: float = 38.0, L_stub: float = 0.0,
                       kappa: float = 0.03, Dm: float = 7e-10, D_mult_transition: float = 1.0) -> Dict:
    """Purga de um ramo em ARVORE a partir do no `start` (ponto de injecao), na solucao `sol`.

    Para cada caminho start -> bico (soma sobre os trechos j de comprimento L_j, area A_j, vazao Q_j):
        t_pistao = sum A_j L_j / Q_j                     (frente de agua limpa, escoamento pistonado)
        s_t^2    = sum 2 D_j L_j / U_j^3                 (variancia do tempo de chegada, Taylor por trecho)
        t_c      = dosing.front_time(t_pistao, s_t^2, eta),  eta = erfcinv(2 c1/c0)
    que reproduz exatamente a solucao erfc de um tubo uniforme (dosing.plug_dispersion_flush_volume)
    e generaliza ln(2N) do coletor: num coletor de N bicos iguais alimentado na ponta, t_pistao =
    (V/Q)(H_{N-1} + 1/(2N)) (H = numero harmonico; limite continuo ln 2N).
    Trecho cego depois do ULTIMO bico de cada ponta de arco (comprimento L_stub, sem vazao liquida):
    bolsao bem misturado trocando Q_ex = kappa U A com o escoamento que sai pelo ultimo furo [H-PURGA-2];
    a concentracao no jato do ultimo bico e kappa c_bolsao, logo
        t_stub = (L_stub / (kappa U)) ln(kappa c0 / c1)   (0 se kappa c0 <= c1).
    Somente difusao (L_stub >> DI) daria t ~ 4 L^2 ln(4 c0/(pi c1)) / (pi^2 D_m): dias. Por isso o tampao
    e especificado rente ao ultimo furo. Retorna o pior caminho."""
    eta = float(erfcinv(2 * c1_ppm / c0_ppm))
    nu = float(P.nu_w(T))
    out_links: Dict[str, List] = {}
    for l in sol.net.links:
        q = sol.Q[l.name]
        a, b = (l.n1, l.n2) if q >= 0 else (l.n2, l.n1)
        out_links.setdefault(a, []).append((l, b, abs(q)))
    paths = []
    Re_min = [1e99]

    def pipes_of(el):
        if isinstance(el, H.Pipe):
            return [el]
        if isinstance(el, H.Series):
            return [x for e in el.parts for x in pipes_of(e)]
        return []

    def walk(node, t, s2, V):
        for l, nxt, q in out_links.get(node, []):
            if q <= 0:
                continue
            if l.tag in ("bico", "forte"):
                # ponta de arco: o no do bico tem so a chegada e o bico
                n_in = sum(1 for x in sol.net.links if x.n2 == node or x.n1 == node)
                t_stub = 0.0
                if n_in == 2 and L_stub > 0 and kappa * c0_ppm > c1_ppm:
                    arr = [x for x in sol.net.links if (x.n1 == node or x.n2 == node) and x.tag == "tubo"]
                    U_last = q / arr[0].el.A if arr else 0.0
                    t_stub = L_stub / (kappa * U_last) * math.log(kappa * c0_ppm / c1_ppm) if U_last > 0 else 0.0
                paths.append(dict(outlet=l.name, t_plug=t, sigma=math.sqrt(s2), t_stub=t_stub,
                                  t=DS.front_time(t, s2, eta) + t_stub))
                continue
            dt, ds2, dV = 0.0, 0.0, 0.0
            for pp in pipes_of(l.el):
                A = pp.A
                U = q / A
                Re = U * pp.D / nu
                Re_min[0] = min(Re_min[0], Re)
                dt += A * pp.L / q
                if Re < 2300:      # laminar: cota conveccao pura (dosing.laminar_segment_extra) [H-PURGA-3]
                    dt += DS.laminar_segment_extra(A * pp.L / q, c0_ppm, c1_ppm)
                else:      # transicao (Re < 1e4): Taylor turbulento subestima a dispersao (N5) -> fator de sensibilidade
                    fD = D_mult_transition if Re < 1e4 else 1.0
                    ds2 += 2 * fD * DS.dispersion_coeff(U, pp.D, nu, Dm) * pp.L / U**3
                dV += A * pp.L
            walk(nxt, t + dt, s2 + ds2, V + dV)
    walk(start, 0.0, 0.0, 0.0)
    worst = max(paths, key=lambda d: d["t"])
    return dict(paths=paths, worst=worst, Re_min=Re_min[0], eta=eta)


def torso_purge(p: Params, sol, ids, c0_ppm: float = 2000.0, c1_ppm: float = 1.0, T: float = 38.0,
                kappa: float = 0.03, V_pocket: float = 0.5e-6, eps_exchange: float = 0.05, D_mult_transition: float = 1.0) -> Dict:
    """Purga pos-sabonete do ramo do torso (2000 -> 1 ppm), a partir da garganta do venturi,
    com a geometria e as vazoes REAIS da solucao hidraulica (modo so-micro)."""
    if "torso" not in ids["spool"]:
        return None
    lk = {l.name: l for l in sol.net.links}
    Q = sol.Q["venturi"]
    st = branch_flush_paths(sol, "VENTURI_OUT", c0_ppm, c1_ppm, T, p.L_stub_frac * PIPES[p.ring_pipe].ID, kappa,
                            D_mult_transition=D_mult_transition)
    t_inj = DS.dead_volume_washout(c0_ppm, c1_ppm, V_pocket, eps_exchange * Q)
    # meio venturi (garganta -> saida) entra no caminho: volume do trecho
    v_el = lk["venturi"].el.parts[0]
    t_v = 0.5 * v_el.A * v_el.L / Q
    w = st["worst"]
    t_tot = t_inj + t_v + w["t"]
    # volume da linha a jusante da injecao
    V_line = 0.5 * v_el.A * v_el.L
    seen = set()

    def vol(node):
        nonlocal V_line
        for l in sol.net.links:
            if l.n1 == node and l.name not in seen and sol.Q[l.name] > 0 and l.tag not in ("bico", "forte"):
                seen.add(l.name)
                el = l.el
                parts = el.parts if isinstance(el, H.Series) else [el]
                V_line += sum(x.A * x.L for x in parts if isinstance(x, H.Pipe))
                vol(l.n2)
    vol("VENTURI_OUT")
    L_stub = p.L_stub_frac * PIPES[p.ring_pipe].ID
    n_ends = 2 * len([g for g in p.micro_groups() if g.zone == "torso"])
    return dict(Q_lpm=Q / LPM, V_total_L=Q * t_tot * 1e3, t_s=t_tot, V_line_L=V_line * 1e3,
                V_pistao_L=Q * (t_v + w["t_plug"]) * 1e3, V_dispersao_L=Q * (w["t"] - w["t_stub"] - w["t_plug"]) * 1e3,
                V_stub_L=Q * w["t_stub"] * 1e3, V_pocket_L=Q * t_inj * 1e3, worst_outlet=w["outlet"], Re_min=st["Re_min"],
                L_stub_mm=L_stub * 1e3, V_stubs_mL=n_ends * L_stub * PIPES[p.ring_pipe].A * 1e6, kappa=kappa,
                t_stub_s=w["t_stub"])


def cip_plan(p: Params, sols: Dict, c_acid_gL: float = 5.0, t_contact_min: float = 2.0, c_rinse_mgL: float = 1.0,
             T: float = 30.0) -> Dict:
    """CIP por unidade de servico DESCONECTADA (C3): um ramo por vez, pelo carretel do ramo, na vazao
    nominal do ramo (a dos reguladores, que ficam a MONTANTE do carretel e nao veem acido).
    Por ramo: vazao, carga manometrica exigida no engate (solucao hidraulica real), volume de solucao,
    acido e enxague ate c_rinse (caminhos reais; `branch_flush_paths`)."""
    rows = {}
    for mode in ("tudo", "micro"):
        sol, ids = sols[mode]
        for b, node in ids["spool"].items():
            if b in rows:
                continue
            link = next(l for l in sol.net.links if l.name == f"carretel_{b}")
            Q = sol.Q[link.name] / LPM
            fl = branch_flush_paths(sol, node, c_acid_gL * 1e3, c_rinse_mgL, T)
            w = fl["worst"]
            rows[b] = dict(Q_lpm=Q, H_engate_mca=sol.p_mca(node), V_solucao_L=Q * t_contact_min, m_acido_g=Q * t_contact_min * c_acid_gL,
                           V_enxague_L=Q * w["t"] / 60.0, Re_min=fl["Re_min"], laminar=fl["Re_min"] < 2300)
    tot_V = sum(r["V_solucao_L"] for r in rows.values())
    return dict(ramos=rows, V_solucao_total_L=tot_V, m_acido_total_g=tot_V * c_acid_gL,
                Q_bomba_servico_lpm=max(r["Q_lpm"] for r in rows.values()),
                H_bomba_servico_mca=max(r["H_engate_mca"] for r in rows.values()),
                V_balde_L=1.25 * max(r["V_solucao_L"] for r in rows.values()),
                V_enxague_total_L=sum(r["V_enxague_L"] for r in rows.values()),
                pH=DS.citric_pH(c_acid_gL), CaCO3_capacity_g=DS.citric_capacity_caco3(tot_V * c_acid_gL))


# ===================================================================== verificacoes
def verify(p: Params, sols: Dict, hw: Dict, th: Dict, req: Dict) -> Dict:
    c = {}
    sol_m, ids_m = sols["micro"]
    sol_a, ids_a = sols["tudo"]
    sol_l, ids_l = sols["pernas"]
    heater, n_heat = hw["heater"], hw["n"]
    hp = PIPES[p.hot_pipe]
    Q_all = sol_a.Q["aquecedor"] / LPM
    Q_mic = sol_m.Q["aquecedor"] / LPM
    Qm_nom, Qa_nom = p.Q_targets()
    # ---- aquecedor: pressao, acionamento (toda a vazao passa por ele), trava e ajuste discreto (N1)
    H_in = sol_a.H["SPLIT"] - H.Pipe.from_spec(hp, 1.0, 2 * K_FIT["cotovelo90"], T=p.T_cold).h(Q_all * LPM)
    c["p_heater_in_mca"] = H_in - p.z_heater
    c["heater_p_ok"] = c["p_heater_in_mca"] >= heater.p_min_mca - 1e-6
    q_low = Qm_nom * (1 - p.reg_tol)
    c["heater_q_hot_min_lpm"] = q_low / n_heat
    c["heater_ign_ok"] = c["heater_q_hot_min_lpm"] >= heater.q_ign_lpm
    c["heater_ign_verao_ok"] = c["heater_ign_ok"]          # sem misturador, a vazao no aquecedor nao muda no verao
    c["Q_pernas_servico_lpm"] = sol_l.Q["aquecedor"] / LPM
    c["pernas_servico_ign_ok"] = c["Q_pernas_servico_lpm"] * (1 - p.reg_tol) / n_heat >= heater.q_ign_lpm
    c["heater_setpoint_C"] = th["T_set"]
    c["heater_lock_ok"] = heater.lockable and th["T_set"] <= p.T_lock + 1e-9 and th["T_set"] in heater.setpoints
    c["T_box_C"] = th["T_box"]
    # desligamento por vazao baixa: "Se o fluxo de agua diminuir para menos de 2,7 L/min, o aquecedor desligara" [F 925124 sec. 11b]
    q_modes = [c["heater_q_hot_min_lpm"], c["Q_pernas_servico_lpm"] * (1 - p.reg_tol) / n_heat]
    c["heater_q_min_any_lpm"] = min(q_modes)
    c["heater_off_ok"] = c["heater_q_min_any_lpm"] >= HEATER_Q_OFF_LPM
    # R3 (C-1): a trava limita o AJUSTE, nao o transitorio; o limite fisico no box e o corte termoativado
    c["T_max_box_C"] = p.T_lock                              # regime permanente (ajuste travado)
    tr = scald_transient(p, Q_all, min(Qm_nom * (1 - p.reg_tol), c["Q_pernas_servico_lpm"]), th["T_set"])
    c["transient"] = tr
    c["tafr"] = {}
    c["tafr_ok"] = True
    if p.tafr_model:
        m = H.TAFR_MODELS[p.tafr_model]
        for mname, (s_, ids) in sols.items():
            for b, d in ids.get("tafr", {}).items():
                q = abs(s_.Q[f"tafr_{b}"]) / LPM
                lkt = next(x for x in s_.net.links if x.name == f"tafr_{b}")
                e = c["tafr"].setdefault(b, dict(n=d["n"], q_max_lpm=0.0, dp_max_mca=0.0, cap_lpm=d["n"] * H.TAFR_Q_USE * m["q_max_lpm"]))
                e["q_max_lpm"] = max(e["q_max_lpm"], q)
                e["dp_max_mca"] = max(e["dp_max_mca"], lkt.el.h(q * LPM))
        c["tafr_trip_low_C"] = m["T_act_C"] - m["T_tol_K"]
        c["tafr_trip_high_C"] = m["T_act_C"] + m["T_tol_K"]
        c["tafr_margin_K"] = c["tafr_trip_low_C"] - p.T_lock          # sem disparo indevido com o ajuste no maximo travado
        c["tafr_ok"] = (all(e["q_max_lpm"] <= e["cap_lpm"] + 1e-6 for e in c["tafr"].values())
                        and c["tafr_margin_K"] > 0 and m["p_max_bar"] * 1e5 / (float(P.rho_w(p.T_cold)) * P.G) >= 40.0)
    c["T_skin_ok"] = th["T_mix"] >= th["thermal"]["T_mix_nozzle"] - 1e-6   # entrega pelo menos a T exigida no bico
    # ---- cargas nos bicos
    def ring_heads(sol, ids):
        lk = {l.name: l for l in sol.net.links}
        return {k: [sol.p_mca(lk[o].n1) for o in outs] for k, outs in ids["micro"].items()}
    rh_m, rh_a = ring_heads(sol_m, ids_m), ring_heads(sol_a, ids_a)
    ks = sorted(rh_m)
    c["dh_rings_micro"] = [float(np.mean(rh_m[k])) for k in ks]
    c["dh_rings_all"] = [float(np.mean(rh_a[k])) for k in ks]
    lk = {l.name: l for l in sol_a.net.links}
    c["dh_zones_all"] = {zn: min(sol_a.p_mca(lk[o].n1) for o in outs) for zn, outs in ids_a["zones"].items()}
    hmin = min(min(min(v) for v in rh_m.values()), min(min(v) for v in rh_a.values()))
    c["h_noz_min"] = min([hmin] + list(c["dh_zones_all"].values()))
    c["jet_ok"] = c["h_noz_min"] >= p.H_jet_min - 1e-6
    # ---- reguladores (todos os modos)
    c["reg_ok"] = True
    if p.regulators:
        rows = []
        for m, (s_, ids) in sols.items():
            for b, names in ids["regs"].items():
                for nm in names:
                    l = next(x for x in s_.net.links if x.name == nm)
                    rows.append((s_.H[l.n1] - s_.H[l.n2], s_.Q[nm] / l.el.Q_nom, l.el.dh_act))
        c["reg_dp_min_mca"] = min(r[0] for r in rows)
        c["reg_q_ratio_min"] = min(r[1] for r in rows)
        c["reg_dh_act_mca"] = rows[0][2]
        c["reg_ok"] = c["reg_q_ratio_min"] >= 0.99
    # ---- velocidades (I9: inclui a linha quente, que agora leva toda a vazao)
    vmax = {}
    for m, (s_, ids) in sols.items():
        for l in s_.net.links:
            if isinstance(l.el, H.Pipe):
                vmax[l.name] = max(vmax.get(l.name, 0), l.el.velocity(s_.Q[l.name]))
        hl = next(l.el for l in s_.net.links if l.name == "aquecedor")
        Qx = s_.Q["aquecedor"]
        for nm, el in (("linha_quente", hl.parts[2]), ("linha_quente_entrada", hl.parts[0])):
            vmax[nm] = max(vmax.get(nm, 0), el.velocity(Qx))
    c["v_max"] = max(vmax.values())
    c["v_max_link"] = max(vmax, key=vmax.get)
    c["v_lines"] = {k: vmax[k] for k in ("linha_quente", "linha_quente_entrada")}
    c["v_ok"] = c["v_max"] <= 2.0 + 1e-9
    # ---- bomba de pressao constante e VRP
    H_src = p.z_tank if p.supply == "gravidade" else p.z_entry + p.p_rede_mca
    if hw["pump"]:
        cur = H.CP_PUMPS[hw["pump"]]
        meta = H.CP_PUMP_META.get(hw["pump"], {})
        bar = 1e5 / (float(P.rho_w(p.T_cold)) * P.G)
        pe = next(l.el for l in sol_a.net.links if l.name == "bomba")
        c["pump_q_lpm"] = sol_a.Q["bomba"] / LPM
        c["pump_q_micro_lpm"] = sol_m.Q["bomba"] / LPM
        c["pump_H"] = -pe.h(sol_a.Q["bomba"])
        c["pump_H_max_at_q"] = cur.H(c["pump_q_lpm"])
        c["pump_margin_mca"] = c["pump_H_max_at_q"] - pe.H_req(sol_a.Q["bomba"])
        # potencia (N4): P_hid / eta_min <= P2 publicada
        c["pump_P_hid_W"] = float(P.rho_w(p.T_cold)) * P.G * c["pump_H"] * sol_a.Q["bomba"]
        c["pump_P2_W"] = meta.get("P2_W", cur.P_W)
        c["pump_power_ok"] = c["pump_P_hid_W"] / H.PUMP_ETA_MIN <= c["pump_P2_W"]
        c["pump_range_ok"] = (c["pump_margin_mca"] >= 0.5 and c["pump_power_ok"]
                              and c["pump_q_micro_lpm"] >= cur.q_min_lpm and p.T_cold_verao <= cur.T_max
                              and H.CP_SETPOINT_RANGE_BAR[0] <= hw["p_set"] / bar <= H.CP_SETPOINT_RANGE_BAR[1])
        # estatica (N3): normal = setpoint; inversor em falha: VRP regula (ajuste + lock-up) e precisa de >= 1 bar de queda;
        # VRP tambem em falha: a valvula de alivio limita. Shut-off da bomba: estimado [H-PUMP-6].
        H0 = meta.get("H0_est", cur.c0)
        c["static_normal_mca"] = p.z_pump + hw["p_set"] - p.z_low
        c["static_failure_no_prv_mca"] = H_src + H0 - p.z_low
        p_in_fail_bar = (H_src + H0 - p.z_pump) / bar
        c["prv_drop_fail_bar"] = p_in_fail_bar - p.prv_set_bar
        c["prv_drop_ok"] = c["prv_drop_fail_bar"] >= H.PRV_MIN_DROP_BAR - 1e-9
        c["static_prv_fail_mca"] = (p.prv_set_bar + H.PRV_LOCKUP_BAR) * bar + p.z_pump - p.z_low
        c["static_relief_mca"] = p.relief_set_bar * (1 + H.RELIEF_OVERPRESSURE) * bar + p.z_pump - p.z_low   # abertura plena
        c["relief_ratio_ok"] = p.relief_set_bar >= 1.2 * p.prv_set_bar - 1e-9      # ficha D06F: VRP >= 20 % abaixo [F]
        c["static_max_mca"] = (max(c["static_prv_fail_mca"], c["static_relief_mca"]) if hw["prv"]
                               else c["static_failure_no_prv_mca"])
        c["prv_open_ok"] = hw["p_set"] <= p.prv_set_bar * bar - 2.0 if hw["prv"] else True
        c["static_ok"] = (c["static_max_mca"] <= 40.0 + 1e-9 and c["prv_open_ok"] and c["relief_ratio_ok"]
                          and (c["prv_drop_ok"] or c["static_relief_mca"] <= 40.0))
        if p.supply == "gravidade":
            hs = next(l.el for l in sol_a.net.links if l.name == "succao").h(sol_a.Q["succao"])
            c["NPSHa"] = H.npsh_available(p.z_tank, p.z_pump, hs, p.T_cold, p.z_site)
    else:
        c["pump_range_ok"] = True
        c["static_max_mca"] = H_src - p.z_low
        c["static_ok"] = c["static_max_mca"] <= 40.0 + 1e-9
        c["prv_open_ok"] = True
    c["H_split_req"] = max(req.values())
    c["H_split_req_by"] = max(req, key=req.get)
    c["H_src_min_sem_bomba"] = c["H_split_req"] + (H_src - _source_split_head(p, Qa_nom))
    # ---- golpe de ariete (fechamento do registro geral do box)
    hammer = []
    for nm, frac, spec in (("quente", 1.0, PIPES[p.hot_pipe]),):
        V = frac * Q_all * LPM / spec.A
        L = p.L_line + 1.0 + p.L_dist
        wh = H.water_hammer(spec, L, V, 0.1, T=th["T_set"])
        rho = float(P.rho_w(p.T_cold))
        wh.update(line=nm, pipe=spec.name, V=V, L=L,
                  t_close_min_s=max(wh["t_crit"], 2 * rho * L * V / 200e3) if wh["dp_joukowsky_kPa"] > 200 else 0.0,
                  dp_1s_kPa=H.water_hammer(spec, L, V, 1.0, T=p.T_cold)["dp_kPa"])
        # Michaud supoe desaceleracao linear; registros reais concentram o fechamento no fim do curso:
        # t_efetivo = 0,2 t (margem de 5x) [H-GOLPE-2]
        wh["dp_1s_eff_kPa"] = H.water_hammer(spec, L, V, p.michaud_factor * 1.0, T=p.T_cold)["dp_kPa"]
        wh["t_close_spec_s"] = p.t_close_s
        wh["dp_spec_eff_kPa"] = H.water_hammer(spec, L, V, p.michaud_factor * p.t_close_s, T=p.T_cold)["dp_kPa"]
        wh["t_close_req_s"] = max(wh["t_crit"], 2 * rho * L * V / 200e3) / p.michaud_factor
        hammer.append(wh)
    c["hammer"] = hammer
    c["dp_tafr_trip_kPa"] = max(h["dp_joukowsky_kPa"] for h in hammer)   # disparo simultaneo dos cortes = fechamento rapido
    c["hammer_ok"] = all(h["dp_spec_eff_kPa"] <= 200.0 for h in hammer)   # registro geral fechado em >= t_close_s
    c["mass_res"] = max(max(abs(v) for v in s_.node_balance().values()) for s_, _ in sols.values())
    keys = ("heater_p_ok", "heater_ign_ok", "heater_ign_verao_ok", "heater_lock_ok", "T_skin_ok",
            "jet_ok", "pump_range_ok", "static_ok", "v_ok", "reg_ok", "hammer_ok", "heater_off_ok", "tafr_ok")
    c["failed"] = [k for k in keys if not c[k]]
    c["ok"] = not c["failed"]
    return c


def evaluate_summer(p_winter: Params, r_winter: Dict) -> Dict:
    """Avalia o MESMO hardware do projeto de inverno com agua a 25 C (verao)."""
    q = copy.deepcopy(p_winter)
    q.season = "verao"
    hw = r_winter["_hw"]
    for a, v in hw["pipes"].items():
        setattr(q, a, v)
    Qm, Qa = q.Q_targets()
    th = _thermal_state(q, Qa, Qm, heater=hw["heater"], n_heat=hw["n"])
    return _design_with(q, th, None, hw["pump"], fixed=hw)


# ===================================================================== estudos auxiliares
def manifold_study(Ns=(6, 10, 16), Ds=("SS10", "SS12", "SS15"), perim=3.14, dh_noz=8.0, q=0.5, Cd=0.8, T=40.0):
    """Coletor serie x anel(1) x anel(2): uniformidade com carga de alimentacao fixa.
    dH = (max - min) das cargas nos BICOS e dH_feed = carga no no de alimentacao - minima nos bicos."""
    rows = []
    for N in Ns:
        d = H.nozzle_diameter(q, dh_noz, Cd)
        for ds in Ds:
            spec = PIPES[ds]
            res = {}
            for topo in ("serie", "anel1", "anel2"):
                if topo == "anel2" and N % 2:
                    continue
                net = H.Network()
                net.add_node("S", z=1.0, head=1.0 + dh_noz)
                net.add_node("S2", z=1.0)
                net.add_link("eq", "S", "S2", H.Pipe(D=0.05, L=0.01))
                feeds = ["S2", "S2"]
                outs = H.build_manifold(net, "m", feeds, N, perim, spec.ID, spec.eps,
                                        H.Orifice(d=d, Cd=Cd, T=T), 1.0, topo, T=T)
                sol = net.solve()
                qv = [sol.Q[o] for o in outs]
                u = H.uniformity(qv)
                heads = [sol.p_mca(f"m_n{i}") for i in range(N)]
                res[topo] = dict(cv=u["cv"], min_max=u["min_max"], dH=max(heads) - min(heads),
                                 dHf=sol.p_mca("S2") - min(heads), mean=u["mean_lpm"])
            rows.append(dict(N=N, tube=ds, ID_mm=spec.ID * 1e3, **{f"{t}_{k}": v for t, r in res.items() for k, v in r.items()}))
    return rows


def droplet_table(d_list_um=(50, 100, 200, 500, 1000, 1500, 2000), s_list=(0.25, 0.35, 0.5, 0.9),
                  T0=41.0, v0=11.0, ambs=((22.0, 0.60), (32.0, 0.95))):
    rows = []
    for Ta, RH in ambs:
        amb = TH.Ambient(Ta, RH)
        for d in d_list_um:
            for s in s_list:
                r = TH.droplet_flight(d * 1e-6, T0, v0, s, amb, angle_deg=10.0)
                rows.append(dict(T_air=Ta, RH=RH, d_um=d, s=s, dT=r["dT"], reached=r["reached"],
                                 x=r["x_final"], t=r["t_flight"], evap_pct=r["mass_loss_pct"], Twb=r["T_wet_bulb"]))
    return rows


def pipe_table(Q_lpm, L, T_hot, T_amb, ins, names=("PPR20", "PPR25", "PEX16", "PEX20", "PEX25", "CPVC15", "CPVC22", "CU15", "CU22")):
    rows = []
    for n in names:
        s = PIPES[n]
        pipe = H.Pipe.from_spec(s, L, 0.0, T=T_hot)
        Q = Q_lpm * LPM
        lt = TH.line_outlet_temperature(s, ins, L, Q_lpm, T_hot, T_amb)
        w = TH.warmup(s, L, Q_lpm, T_hot, T_amb, 0.0, ins=ins)
        rows.append(dict(pipe=n, material=s.material, ID_mm=s.ID * 1e3, v=pipe.velocity(Q), J_mca_m=pipe.h(Q) / L,
                         loss_W_m=lt["loss_W"] / L, dT=lt["dT"], t_wait_min=w["t_min_s"], t_wait_max=w["t_max_s"],
                         waste_max_L=w["waste_max_L"], beta=w["beta"], tau_cool_min=w["tau_cool_min"],
                         a_wave=H.wave_speed(s, T_hot), p70=s.p_max_70C_mca))
    return rows


def parallel_heater_balance(Q_lpm=56.0, q20=35.0, dh_n=4.0, L_a=(1.0, 1.0), L_b=(1.0, 4.0), spec="PEX25"):
    """Dois aquecedores em paralelo: divisao de vazao com ligacao simetrica (Tichelmann,
    L_a) e assimetrica (L_b). Retorna Q1/Q2."""
    out = {}
    for lab, Ls in (("tichelmann", L_a), ("assimetrico", L_b)):
        net = H.Network()
        net.add_node("IN", z=0, head=20.0)
        net.add_node("OUT", z=0)
        net.add_node("SINK", z=0, head=0.0)
        net.add_link("load", "OUT", "SINK", H.KOutlet.from_point(Q_lpm, 20.0 - 2 * dh_n * (Q_lpm / 2 / q20) ** 2 - 1.0))
        for i, L in enumerate(Ls):
            net.add_node(f"h{i}", z=0)
            net.add_link(f"a{i}", "IN", f"h{i}", H.Series([H.Pipe.from_spec(PIPES[spec], L, 2 * K_FIT["cotovelo90"]),
                                                           H.Heater(q20, dh_n)]))
            net.add_link(f"b{i}", f"h{i}", "OUT", H.Pipe.from_spec(PIPES[spec], (Ls[1 - i] if lab == "tichelmann" else L),
                                                                   2 * K_FIT["cotovelo90"]))
        sol = net.solve()
        q1, q2 = sol.Q["a0"] / LPM, sol.Q["a1"] / LPM
        out[lab] = dict(Q1=q1, Q2=q2, ratio=q1 / q2)
    return out


def gravity_threshold(p: Params) -> Dict:
    """Menor carga de alimentacao SEM bomba que atende todas as cotas de pressao (direto, pelas
    cotas lineares de `_requirements`): nivel da caixa [m] (gravidade) ou p dinamica [mca] (rede)."""
    q = copy.deepcopy(p)
    q.pump = None
    size_pipes(q)
    Qm, Qa = q.Q_targets()
    th = _thermal_state(q, Qa, Qm)
    hw = _hw_base(q, th, None, None, None, None, {}, {})
    req, *_ = _requirements(q, hw, "tudo" if q.zone_groups() else "micro")
    H_src_now = q.z_tank if q.supply == "gravidade" else q.z_entry + q.p_rede_mca
    H_src_min = max(req.values()) + (H_src_now - _source_split_head(q, Qa))
    return dict(z_tank_min=H_src_min if q.supply == "gravidade" else H_src_min - q.z_entry)


# ===================================================================== main
def all_scenarios(fuels=("GLP", "GN"), seasons=("inverno",)) -> List[Params]:
    out = []
    for persons in (1, 2):
        for mode in ("micro", "hibrido"):
            for supply in ("gravidade", "rede"):
                for fuel in fuels:
                    for season in seasons:
                        out.append(Params(persons=persons, mode=mode, supply=supply, fuel=fuel, season=season))
    return out


def _jsonable(o):
    if isinstance(o, dict):
        return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return o


def write_results(path: str = "results.json", fuels=("GLP", "GN"), verbose=True):
    """Projeta todos os cenarios (espiral 1p/2p x micro/hibrido x gravidade/rede x combustiveis,
    inverno + hardware do inverno avaliado no verao) e grava `path` (lista de dicts)."""
    res = []
    for prm in all_scenarios(fuels=fuels, seasons=("inverno",)):
        r = design(prm)
        res.append(r)
        rv = evaluate_summer(prm, r)
        rv["label"] += " (hardware inverno)"
        res.append(rv)
        if verbose:
            print(f"{r['label']:38s} ok={r['ok']} bomba={r['pump']} p={r['p_set_bar']} aq={r['n_heaters']}x {r['heater']} "
                  f"Q={r['Q_micro_lpm']:.1f}/{r['Q_all_lpm']:.1f} P={r['P_req_kW']:.1f}kW Tmix={r['T_mix']:.2f} "
                  f"gas={r['gas_total']['qty']:.3f}{r['gas_total']['unit']} falhas={r['checks']['failed']}")
    for r in res:
        r.pop("_hw", None)
    with open(path, "w") as fh:
        json.dump(_jsonable(res), fh, indent=1, default=str)
    return res


if __name__ == "__main__":
    write_results()


def arc_split_sensitivity(p: Params, r: Dict, factors=(0.85, 1.15)) -> float:
    """Maior desvio relativo da vazao media de um arco em relacao ao seu valor nominal, por unidade de
    desvio da vazao do ramo, quando TODOS os reguladores entregam f x nominal (mesmo hardware).
    Mede quanto a divisao entre arcos de alturas diferentes depende da vazao do ramo (M1)."""
    hw0 = r["_hw"]
    Qm, Qa = p.Q_targets()
    th = _thermal_state(p, Qa, Qm, heater=hw0["heater"], n_heat=hw0["n"])
    worst = 0.0
    for f in factors:
        q = copy.copy(p)
        q.reg_flow_factor = f
        hw = _hw_base(q, th, None, hw0["pump"], hw0["p_set"], hw0["prv"], hw0["d_micro"], hw0["d_zone"])
        hw["p_set_eff"] = hw0["p_set"] + 5.0 if hw0["p_set"] else None   # carga folgada: todos os reguladores ativos
        net, ids = build_network(q, hw, "micro")
        sol = net.solve()
        for k, outs in ids["micro"].items():
            qk = np.mean([sol.Q[o] for o in outs]) / LPM
            qn = float(p.q_targets_group(p.micro_groups()[k]).mean())
            worst = max(worst, abs(qk / (qn * f) - 1) / abs(f - 1))
    return worst


# ---------------------------------------------------------------------------------------------
# Interfaces do CIP (revisao N2): acoplamentos NAO intercambiaveis. Cada extremidade tem um "genero"
# geometrico; so se acoplam pares listados em MATES. O lado potavel do carretel e rosca BSPP; o lado do
# ramo e soquete de engate rapido com perfil chaveado; a mangueira de acido so tem plugue chaveado.
CIP_INTERFACES = {
    "lado_potavel": "macho G1/2 BSPP (ISO 228-1), com tampao cego femea G1/2 preso por corrente",
    "lado_ramo": "soquete de engate rapido inox 316, perfil CHAVEADO (codificado) DN10, com valvula de bloqueio",
    "carretel_montante": "femea G1/2 BSPP (porca de uniao)",
    "carretel_jusante": "plugue de engate rapido do MESMO perfil chaveado do lado do ramo",
    "mangueira_acido": "plugue de engate rapido do perfil chaveado + retencao de mola no plugue",
    "tampao_potavel": "femea G1/2 BSPP",
}
MATES = {("lado_potavel", "carretel_montante"), ("lado_potavel", "tampao_potavel"),
         ("lado_ramo", "carretel_jusante"), ("lado_ramo", "mangueira_acido")}


def cip_mates(a: str, b: str) -> bool:
    """True se as extremidades a e b se acoplam fisicamente (rosca/perfil compativeis)."""
    return (a, b) in MATES or (b, a) in MATES


PURGE_CONSERVATIVE = dict(reg_flow_factor=0.85, kappa=0.01, D_mult_transition=20.0)   # [H-PURGA-2/4] (revisao N5)


def torso_purge_range(p: Params, r: Dict) -> Dict:
    """Purga do torso como FAIXA (N5): nominal (r['purge']) e conservadora, com os reguladores no
    limite inferior da tolerancia (Re menor), kappa = 0,01 no trecho cego e dispersao de Taylor x20
    nos trechos de transicao (Re < 1e4). O procedimento usa o limite conservador."""
    hw0 = r["_hw"]
    Qm, Qa = p.Q_targets()
    th = _thermal_state(p, Qa, Qm, heater=hw0["heater"], n_heat=hw0["n"])
    q = copy.copy(p)
    q.reg_flow_factor = PURGE_CONSERVATIVE["reg_flow_factor"]
    hw = _hw_base(q, th, None, hw0["pump"], hw0["p_set"], hw0["prv"], hw0["d_micro"], hw0["d_zone"])
    hw["p_set_eff"] = hw0["p_set"] + 5.0 if hw0["p_set"] else None
    net, ids = build_network(q, hw, "micro")
    sol = net.solve()
    cons = torso_purge(q, sol, ids, kappa=PURGE_CONSERVATIVE["kappa"], D_mult_transition=PURGE_CONSERVATIVE["D_mult_transition"])
    nom = r["purge"]
    Q_low = cons["Q_lpm"]
    t_proc = 5.0 * math.ceil(max(cons["t_s"], 30.0) / 5.0)       # procedimento: >= 30 s e >= limite conservador
    return dict(V_nom_L=nom["V_total_L"], V_cons_L=cons["V_total_L"], t_nom_s=nom["t_s"], t_cons_s=cons["t_s"],
                Q_cons_lpm=Q_low, Re_min_cons=cons["Re_min"], t_procedimento_s=t_proc, V_procedimento_L=t_proc / 60 * Q_low)

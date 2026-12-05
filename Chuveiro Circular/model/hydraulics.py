"""
hydraulics.py - rede hidraulica do chuveiro como grafo dirigido.

Modelo
------
* Nos (junctions) com cota z [m] e consumo d [m3/s]; nos de carga fixa
  (reservatorio, rede publica, atmosfera na saida de cada bico).
* Arestas (links) com perda de carga h(Q) [m] = H_montante - H_jusante.
  - Tubo: Darcy-Weisbach  h = (f L/D + sum K) V^2/(2g), f por Colebrook-White
    (resolvido por Newton em x = 1/sqrt(f), chute inicial Swamee-Jain;
    verificado contra a solucao exata via funcao omega de Wright).
    Laminar f = 64/Re (Re < 2000); transicao 2000-4000 por spline cubica de
    Hermite (C1) entre a lei laminar e Colebrook.
  - Bico (orificio): Q = Cd A sqrt(2 g dh)  (Cd constante ou Cd(Re, L/d) de
    Lichtarowicz et al. 1965).
  - Saida com fator K (chuveiro rain, jatos fortes): Q = k sqrt(dh).
  - Valvula por Kv: dp[bar] = (Q[m3/h]/Kv)^2.
  - Aquecedor: dh = dh_n (Q/Q_n)^2 (dh_n = HIPOTESE, ver memoria).
  - Bomba/pressurizador: h = -H_b(Q), curva quadratica ajustada a catalogo.
  - Misturador termostatico ideal: h(Q) = max(h_q(xQ), h_f((1-x)Q)) + h_Kv(Q).
* Solucao: metodo do gradiente global (Todini & Pilati 1988) = Newton no
  sistema completo [Q, H]:  H_i - H_j - h_k(Q_k) = 0 (arestas);
  sum Q_saindo - sum Q_entrando + d_i = 0 (nos), com busca linear.

Convencao de carga: H = z + p/(rho_ref g), com rho_ref = rho(T) do trecho de
agua misturada (erro hidrostatico por usar rho unico < 1 % x desnivel, ou seja
< 2 cm para 2 m; ver memoria, hipotese H-HID-1).

Unidades SI internas (m, s, m3/s, Pa). Funcoes utilitarias aceitam L/min
onde indicado no nome (lpm).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.special import wrightomega

from props import G, nu_w, rho_w, bulk_modulus_w, psat_w, p_atm

LPM = 1.0 / 60000.0  # 1 L/min em m3/s
LN10 = math.log(10.0)


def lpm(q_m3s):
    return np.asarray(q_m3s) / LPM


# =============================================================== atrito
def f_swamee_jain(Re: float, rr: float) -> float:
    """Swamee & Jain (1976), explicito; usado SO como chute inicial."""
    return 0.25 / math.log10(rr / 3.7 + 5.74 / Re**0.9) ** 2


def colebrook(Re: float, rr: float, tol: float = 1e-14, maxit: int = 50,
              return_iter: bool = False):
    """Fator de atrito de Darcy por Colebrook-White (1939), Newton em x = 1/sqrt(f).

    g(x) = x + 2 log10(rr/3.7 + 2.51 x / Re) = 0,  g'(x) = 1 + 2 b /((a + b x) ln10).
    g e estritamente crescente e concava em x > 0: a tangente fica acima de g, logo
    todo iterado x_{k+1} <= raiz; a partir da esquerda a sequencia cresce
    monotonamente (a partir da direita, o 1o passo cai a esquerda). Swamee-Jain
    da erro < 3 % e convergimos em 2-4 iteracoes (quadratica).
    """
    a = rr / 3.7
    b = 2.51 / Re
    x = 1.0 / math.sqrt(f_swamee_jain(Re, rr))
    for it in range(1, maxit + 1):
        u = a + b * x
        gx = x + 2.0 * math.log10(u)
        dg = 1.0 + 2.0 * b / (u * LN10)
        dx = gx / dg
        x -= dx
        if abs(dx) < tol * x:
            break
    else:
        raise RuntimeError("Colebrook nao convergiu")
    f = 1.0 / x**2
    return (f, it) if return_iter else f


def colebrook_exact(Re: float, rr: float) -> float:
    """Solucao fechada de Colebrook via omega de Wright, W(e^z) = omega(z).

    Com a = rr/3.7, b = 2.51/Re, k = 2/ln10 e u = a + b x:
        x = -k ln u  =>  (u/(b k)) e^{u/(b k)} = e^{a/(b k)}/(b k)
        =>  u = b k * omega(a/(b k) - ln(b k)),  x = (u - a)/b.
    Condicionamento: no regime totalmente rugoso (b x << a) a subtracao u - a
    perde ~log10(a/(b x)) digitos; por isso Newton e o resolvedor de producao e
    esta forma serve de referencia independente nos testes.
    """
    a = rr / 3.7
    b = 2.51 / Re
    k = 2.0 / LN10
    z = a / (b * k) - math.log(b * k)
    u = b * k * float(np.real(wrightomega(z)))
    x = (u - a) / b
    return 1.0 / x**2


RE_LAM, RE_TURB = 2000.0, 4000.0


def f_darcy(Re: float, rr: float) -> float:
    """Fator de Darcy em todos os regimes (contínuo C1)."""
    if Re <= 0.0:
        return 0.0
    if Re < RE_LAM:
        return 64.0 / Re
    if Re > RE_TURB:
        return colebrook(Re, rr)
    # Hermite cubico em Re entre (2000, 64/Re) e (4000, Colebrook)
    f0, d0 = 64.0 / RE_LAM, -64.0 / RE_LAM**2
    f1 = colebrook(RE_TURB, rr)
    h = 1e-3 * RE_TURB
    d1 = (colebrook(RE_TURB + h, rr) - colebrook(RE_TURB - h, rr)) / (2 * h)
    L = RE_TURB - RE_LAM
    t = (Re - RE_LAM) / L
    h00 = 2 * t**3 - 3 * t**2 + 1
    h10 = t**3 - 2 * t**2 + t
    h01 = -2 * t**3 + 3 * t**2
    h11 = t**3 - t**2
    return h00 * f0 + h10 * L * d0 + h01 * f1 + h11 * L * d1


# =============================================================== catalogo de tubos
@dataclass(frozen=True)
class PipeSpec:
    name: str
    material: str
    OD: float      # m
    e: float       # espessura, m
    eps: float     # rugosidade absoluta, m
    k_wall: float  # condutividade da parede, W/(m K)
    rho_c_wall: float  # capacidade termica volumetrica, J/(m3 K)
    E: float       # modulo de elasticidade, Pa (para celeridade)
    nu_p: float    # coef. de Poisson
    p_max_70C_mca: float  # pressao de servico a 70 C [mca] (relatorio 01)

    @property
    def ID(self):
        return self.OD - 2 * self.e

    @property
    def A(self):
        return math.pi * self.ID**2 / 4


# Fontes: dimensoes PPR PN20 SDR6 (DIN 8077 / FT Wavin PPR), PEX SDR7.4 (FT Wavin PEX),
# CPVC SDR11 (FT Wavin Super CPVC / Tigre Aquatherm, OD 15/22/28), cobre classe E (NBR 13206),
# inox 316L (tubo comercial). Rugosidades: plasticos 7 um, cobre 1.5 um, inox 15 um
# (White, Fluid Mechanics, tab. 6.1 - HIPOTESE de projeto). Propriedades de parede: valores
# tipicos de fabricante [H]. Pressoes a 70 C: relatorio 01 sec. 5 [F].
_PPR = dict(material="PPR PN20", eps=7e-6, k_wall=0.24, rho_c_wall=900 * 1800, E=0.8e9, nu_p=0.45,
            p_max_70C_mca=61.0)
_PEX = dict(material="PEX-b SDR7.4", eps=7e-6, k_wall=0.38, rho_c_wall=940 * 2300, E=0.6e9, nu_p=0.46,
            p_max_70C_mca=71.0)
_CPVC = dict(material="CPVC SDR11", eps=7e-6, k_wall=0.14, rho_c_wall=1550 * 900, E=2.9e9, nu_p=0.40,
             p_max_70C_mca=123.0)
_CU = dict(material="Cobre classe E", eps=1.5e-6, k_wall=390.0, rho_c_wall=8930 * 385, E=117e9, nu_p=0.34,
           p_max_70C_mca=300.0)
_SS = dict(material="Inox 316L", eps=15e-6, k_wall=16.0, rho_c_wall=8000 * 500, E=193e9, nu_p=0.30,
           p_max_70C_mca=1000.0)

PIPES: Dict[str, PipeSpec] = {
    "PPR20": PipeSpec("PPR20", OD=0.020, e=0.0034, **_PPR),
    "PPR25": PipeSpec("PPR25", OD=0.025, e=0.0042, **_PPR),
    "PPR32": PipeSpec("PPR32", OD=0.032, e=0.0054, **_PPR),
    "PEX16": PipeSpec("PEX16", OD=0.016, e=0.0022, **_PEX),
    "PEX20": PipeSpec("PEX20", OD=0.020, e=0.0028, **_PEX),
    "PEX25": PipeSpec("PEX25", OD=0.025, e=0.0035, **_PEX),
    "PEX32": PipeSpec("PEX32", OD=0.032, e=0.0044, **_PEX),
    "PEX40": PipeSpec("PEX40", OD=0.040, e=0.0055, **_PEX),
    "CPVC15": PipeSpec("CPVC15", OD=0.015, e=0.015 / 11, **_CPVC),
    "CPVC22": PipeSpec("CPVC22", OD=0.022, e=0.022 / 11, **_CPVC),
    "CPVC28": PipeSpec("CPVC28", OD=0.028, e=0.028 / 11, **_CPVC),
    "CPVC35": PipeSpec("CPVC35", OD=0.035, e=0.035 / 11, **_CPVC),
    "CU15": PipeSpec("CU15", OD=0.015, e=0.0005, **_CU),
    "CU22": PipeSpec("CU22", OD=0.022, e=0.0006, **_CU),
    "CU28": PipeSpec("CU28", OD=0.028, e=0.0006, **_CU),
    "SS10": PipeSpec("SS10", OD=0.010, e=0.0010, **_SS),
    "SS12": PipeSpec("SS12", OD=0.0127, e=0.0010, **_SS),
    "SS15": PipeSpec("SS15", OD=0.015, e=0.0010, **_SS),
    "SS18": PipeSpec("SS18", OD=0.018, e=0.0010, **_SS),
    "SS22": PipeSpec("SS22", OD=0.022, e=0.0012, **_SS),
    "SS28": PipeSpec("SS28", OD=0.028, e=0.0012, **_SS),
}

# Coeficientes K de perdas localizadas (valores tipicos, Idelchik / Crane TP-410) [H]
K_FIT = {
    "cotovelo90": 0.9,      # cotovelo 90 de raio curto (soldavel/termofusao)
    "curva90": 0.4,
    "te_passagem": 0.4,
    "te_ramal": 1.5,
    "registro_gaveta": 0.2,
    "registro_esfera": 0.05,
    "valv_retencao": 2.5,
    "entrada_reservatorio": 0.5,
    "uniao": 0.08,
    "filtro_Y": 3.0,
}


# =============================================================== elementos (arestas)
class Element:
    """Interface: h(Q) [m] com Q [m3/s] com sinal; h e impar e crescente em Q
    (exceto bombas, para as quais h = -H_b(Q))."""

    def h(self, Q: float) -> float:  # pragma: no cover
        raise NotImplementedError

    def dh(self, Q: float) -> float:
        d = 1e-7 * max(abs(Q), 1e-6)
        return (self.h(Q + d) - self.h(Q - d)) / (2 * d)


@dataclass
class Pipe(Element):
    D: float
    L: float
    eps: float = 7e-6
    K: float = 0.0           # soma de K das conexoes do trecho
    T: float = 40.0          # C
    f_fixed: Optional[float] = None  # para testes analiticos

    @classmethod
    def from_spec(cls, spec: PipeSpec, L: float, K: float = 0.0, T: float = 40.0):
        return cls(D=spec.ID, L=L, eps=spec.eps, K=K, T=T)

    @property
    def A(self):
        return math.pi * self.D**2 / 4

    def velocity(self, Q):
        return abs(Q) / self.A

    def reynolds(self, Q):
        return self.velocity(Q) * self.D / float(nu_w(self.T))

    def friction(self, Q):
        if self.f_fixed is not None:
            return self.f_fixed
        return f_darcy(self.reynolds(Q), self.eps / self.D)

    def h(self, Q):
        if Q == 0.0:
            return 0.0
        V = self.velocity(Q)
        f = self.friction(Q)
        return math.copysign((f * self.L / self.D + self.K) * V * V / (2 * G), Q)


def cd_lichtarowicz(Re: float, l_d: float) -> float:
    """Cd de orificio longo (Lichtarowicz, Duggins & Markland 1965,
    J. Mech. Eng. Sci. 7(2):210-219), Re baseado na velocidade ideal sqrt(2 dp/rho):
      1/Cd = 1/Cdu + 20/Re (1 + 2.25 l/d) - 0.0015 (l/d)/(1 + 7.5 log10(0.00015 Re)^2)
      Cdu = 0.827 - 0.0085 l/d,  validade 2 <= l/d <= 10, 10 <= Re <= 2e4 (aprox.).
    ATENCAO [H]: coeficientes reproduzidos da literatura secundaria/memoria, nao
    conferidos no artigo original (ver memoria de calculo, pendencia P-CD).
    """
    Re = max(Re, 1.0)
    cdu = 0.827 - 0.0085 * l_d
    inv = 1.0 / cdu + 20.0 / Re * (1 + 2.25 * l_d) - 0.0015 * l_d / (1 + 7.5 * math.log10(0.00015 * Re) ** 2)
    return 1.0 / inv


@dataclass
class Orifice(Element):
    """Bico/orificio descarregando na atmosfera. dh = (Q/(Cd A))^2 / (2g).
    Cd constante (default) ou Cd(Re) de Lichtarowicz se cd_model='lichtarowicz'."""
    d: float
    Cd: float = 0.80
    cd_model: str = "const"
    l_d: float = 2.0
    T: float = 40.0

    @property
    def A(self):
        return math.pi * self.d**2 / 4

    def cd(self, dh: float) -> float:
        if self.cd_model == "const":
            return self.Cd
        v_id = math.sqrt(2 * G * max(dh, 1e-12))
        return cd_lichtarowicz(v_id * self.d / float(nu_w(self.T)), self.l_d)

    def q_of_dh(self, dh: float) -> float:
        s = 1.0 if dh >= 0 else -1.0
        dh = abs(dh)
        return s * self.cd(dh) * self.A * math.sqrt(2 * G * dh)

    def h(self, Q):
        if Q == 0.0:
            return 0.0
        if self.cd_model == "const":
            return math.copysign((Q / (self.Cd * self.A)) ** 2 / (2 * G), Q)
        # inversao de Q(dh) monotona: ponto fixo em Cd (converge, Cd varia pouco)
        dh = (Q / (0.8 * self.A)) ** 2 / (2 * G)
        for _ in range(60):
            dh_new = (Q / (self.cd(dh) * self.A)) ** 2 / (2 * G)
            if abs(dh_new - dh) < 1e-13 * max(dh, 1e-9):
                dh = dh_new
                break
            dh = dh_new
        return math.copysign(dh, Q)

    def jet_velocity(self, dh: float, Cc: float = 1.0) -> float:
        """Velocidade media do jato na vena contracta. Para bico tubular curto
        (sem contracao externa), V = Q/A = Cd sqrt(2 g dh) [H: Cc = 1]."""
        return self.q_of_dh(dh) / (self.A * Cc)


@dataclass
class KOutlet(Element):
    """Saida com fator k: Q = k sqrt(dh) (dh em m, Q em m3/s). Rain/jatos fortes."""
    k: float

    @classmethod
    def from_point(cls, Q_lpm: float, dh_m: float):
        return cls(k=Q_lpm * LPM / math.sqrt(dh_m))

    def h(self, Q):
        return math.copysign((Q / self.k) ** 2, Q) if Q else 0.0


@dataclass
class KvValve(Element):
    Kv: float          # m3/h a 1 bar
    T: float = 40.0

    def h(self, Q):
        q_m3h = Q * 3600.0
        dp_pa = 1e5 * (q_m3h / self.Kv) ** 2
        return math.copysign(dp_pa / (float(rho_w(self.T)) * G), Q) if Q else 0.0


@dataclass
class FlowRegulator(Element):
    """Regulador de vazao autocompensado (elastomerico, tipo Neoperl E-LP / E-NT).

    Modelo em dois ramos, em funcao da perda de carga dh = h(Q) NO regulador:
      * dh <  dh_act : se comporta como ORIFICIO, dh = dh_act (Q/Q_nom)^2
                       (a vazao cai com a pressao, como num bico);
      * dh >= dh_act : Q ~ Q_nom constante. Para o solver de Newton ficar bem
                       condicionado, a vazao cresce linearmente e pouco (`drift`
                       = aumento fracionario de Q ao longo de `dh_span` acima de
                       dh_act): Q = Q_nom [1 + drift (dh - dh_act)/dh_span].
    dh_act e a pressao diferencial de ativacao do fabricante (+ margem) [H-REG-1];
    a tolerancia de fabricacao (+-10 a 15 %) NAO entra aqui: e dispersao entre
    unidades, tratada na memoria como sensibilidade."""
    Q_nom: float                   # m3/s
    dh_act: float                  # m (mca)
    dh_span: float = 59.0          # m: faixa regulada acima da ativacao (E-LP: 0,2-6 bar)
    drift: float = 0.02            # [H-REG-2]

    def h(self, Q):
        if Q == 0.0:
            return 0.0
        r = abs(Q) / self.Q_nom
        dh = self.dh_act * r * r if r <= 1.0 else self.dh_act + (r - 1.0) * self.dh_span / self.drift
        return math.copysign(dh, Q)

    def dh(self, Q):
        r = max(abs(Q) / self.Q_nom, 1e-6)
        return 2.0 * self.dh_act * r / self.Q_nom if r <= 1.0 else self.dh_span / (self.drift * self.Q_nom)

    def q_of_dh(self, dh: float) -> float:
        """Vazao (>= 0) para uma perda de carga dh >= 0 [m]."""
        if dh <= 0.0:
            return 0.0
        if dh <= self.dh_act:
            return self.Q_nom * math.sqrt(dh / self.dh_act)
        return self.Q_nom * (1.0 + self.drift * (dh - self.dh_act) / self.dh_span)


# Catalogo de vazoes dos reguladores Neoperl (desenho PCR-E, tipo E-NT: 1-22 L/min) [F]
# https://cdn.shopify.com/s/files/1/0829/4323/files/PCRE_1.pdf
REGULATOR_FLOWS_LPM = (1.0, 2.0, 3.0, 3.5, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 12.0, 14.0, 15.0, 18.0, 22.0)

# Familias Neoperl (pagina "flow regulators for technical applications") [F]:
#   https://www.neoperl.com/us/en/oem/products/flow-regulators/for-technical-applications
#   E-LP (baixa pressao): 1-16 L/min, 0,2-6 bar, +-15 %, 65 C ; padrao (E-NT etc.): 0,3-10 bar, +-10 %, 65 C.
#   PCW-02 1/2": 1,0-10 bar (datasheet Dianflex/Neoperl) -> uso 1,0 bar como alternativa conservadora.
REGULATOR_TYPES = {
    "E-LP": dict(name="Neoperl E-LP (baixa pressao, elastomero EPDM)", p_pub_bar=0.2, p_max_bar=6.0, tol=0.15,
                 T_max=65.0, q_range_lpm=(1.0, 16.0)),
    "E-NT": dict(name="Neoperl E-NT / PCW (padrao)", p_pub_bar=1.0, p_max_bar=10.0, tol=0.10,
                 T_max=65.0, q_range_lpm=(1.0, 22.0)),
}


def regulator_catalog_flow(q_lpm: float) -> float:
    """Vazao de catalogo mais proxima de q_lpm."""
    return min(REGULATOR_FLOWS_LPM, key=lambda x: abs(x - q_lpm))


def make_regulator(q_lpm: float, rtype: str = "E-LP", margin_bar: float = 0.05,
                   rho: float = 992.0) -> "FlowRegulator":
    """Regulador de vazao nominal q_lpm; dh_act = (p_pub + margem) em mca."""
    t = REGULATOR_TYPES[rtype]
    dh_act = (t["p_pub_bar"] + margin_bar) * 1e5 / (rho * G)
    dh_span = (t["p_max_bar"] - t["p_pub_bar"]) * 1e5 / (rho * G)
    return FlowRegulator(Q_nom=q_lpm * LPM, dh_act=dh_act, dh_span=dh_span)


@dataclass
class KLoss(Element):
    """Perda localizada pura h = h0*sinal(Q) + K V^2/(2g), V = Q/(pi D^2/4).
    Usada para venturi (perda permanente), misturador estatico, AVB, uniao/carretel de CIP
    e valvula redutora de pressao totalmente aberta. h0 > 0 (abertura de retencao) e aplicado
    com rampa linear ate q_eps para manter h continuo em Q = 0 (Newton)."""
    K: float
    D: float
    h0: float = 0.0
    q_eps: float = 0.05 * LPM

    @property
    def A(self):
        return math.pi * self.D**2 / 4

    def h(self, Q):
        if Q == 0.0:
            return 0.0
        V = abs(Q) / self.A
        ramp = min(1.0, abs(Q) / self.q_eps)
        return math.copysign(self.h0 * ramp + self.K * V * V / (2 * G), Q)

    def dh(self, Q):
        a = abs(Q)
        d = self.K * 2 * a / (self.A**2 * 2 * G)
        if a < self.q_eps:
            d += self.h0 / self.q_eps
        return max(d, 1e-6)


def check_valve(D: float, h_crack: float = 0.5, K: float = 2.5) -> KLoss:
    """Retencao de mola: abertura h_crack [mca] + K [H-K-1]."""
    return KLoss(K=K, D=D, h0=h_crack)


@dataclass
class Heater(Element):
    """Perda interna do aquecedor de passagem dh = dh_n (Q/Q_n)^2.
    dh_n e HIPOTESE (H-AQ-1): igual a pressao minima de funcionamento do
    fabricante na vazao nominal. n_parallel unidades identicas em paralelo
    perfeitamente equilibradas sao tratadas por Parallel/rede explicita."""
    Q_n_lpm: float
    dh_n: float = 4.0

    def h(self, Q):
        r = Q / (self.Q_n_lpm * LPM)
        return self.dh_n * r * abs(r)


@dataclass
class Series(Element):
    parts: List[Element]

    def h(self, Q):
        return sum(p.h(Q) for p in self.parts)


@dataclass
class PumpCurve:
    """H_b(Q) = c0 + c1 q + c2 q^2, q em L/min, H em m."""
    name: str
    c0: float
    c1: float
    c2: float
    q_max_lpm: float
    source: str = ""
    q_min_lpm: float = 0.0   # vazao minima de acionamento (fluxostato)
    p_on_mca: Optional[float] = None  # liga por pressostato (se houver)
    T_max: float = 60.0
    P_W: float = 0.0

    def H(self, q_lpm):
        return self.c0 + self.c1 * q_lpm + self.c2 * q_lpm**2

    @classmethod
    def through_points(cls, name, pts, **kw):
        """Ajuste quadratico exato (3 pontos) ou minimos quadrados (>3).
        Com 2 pontos (H0 e Qmax) usa a forma H0 (1 - (q/qmax)^2) [H: forma da curva]."""
        pts = np.asarray(pts, float)
        if len(pts) == 2:
            H0 = pts[pts[:, 0] == 0][0, 1]
            qm = pts[pts[:, 1] == 0][0, 0]
            return cls(name, H0, 0.0, -H0 / qm**2, q_max_lpm=qm, **kw)
        A = np.vstack([np.ones(len(pts)), pts[:, 0], pts[:, 0] ** 2]).T
        c = np.linalg.lstsq(A, pts[:, 1], rcond=None)[0]
        return cls(name, *c, q_max_lpm=float(pts[:, 0].max()), **kw)


@dataclass
class Pump(Element):
    curve: PumpCurve
    n_parallel: int = 1

    def h(self, Q):
        q = Q / LPM / self.n_parallel
        if q < 0:  # retencao: refluxo exige carga a jusante muito maior (continua em Q=0)
            return -self.curve.c0 + 1e8 * Q
        return -self.curve.H(q)


@dataclass
class ConstantPressurePump(Element):
    """Pressurizador com inversor a PRESSAO CONSTANTE na descarga.

    O controlador mantem a carga na descarga H_d = z_bomba + p_set enquanto a curva de
    rotacao maxima permitir. Com succao em serie conhecida (elemento `suction` da fonte de
    carga H_src ate a bomba), a carga na entrada e H_in(Q) = H_src - h_succ(Q), logo a carga
    pedida a bomba e H_req(Q) = z_bomba + p_set - H_src + h_succ(Q), e
        h(Q) = -softmin(H_req(Q), H_max(q)),  q = Q em L/min,
    com softmin de largura `eps` [m] (suaviza a quina para o Newton; erro <= eps ln 2).
    Se H_req < 0 (fonte ja acima do setpoint) a bomba fica parada: h = 0 (bypass interno)."""
    curve: "PumpCurve"
    p_set_mca: float
    H_src: float
    z_pump: float
    suction: Element
    eps: float = 0.02

    def H_req(self, Q):
        return self.z_pump + self.p_set_mca - self.H_src + self.suction.h(Q)

    def h(self, Q):
        q = Q / LPM
        if q < 0:
            return -self.curve.c0 + 1e8 * Q
        a, b = self.H_req(Q), self.curve.H(q)
        m = min(a, b)
        sm = m - self.eps * math.log(math.exp(-(a - m) / self.eps) + math.exp(-(b - m) / self.eps))
        return -max(sm, 0.0)

    def saturated(self, Q) -> bool:
        """True se a curva de rotacao maxima limita (setpoint nao atingido)."""
        return self.curve.H(Q / LPM) < self.H_req(Q) - 0.05


@dataclass
class ThermostaticMixer(Element):
    """Misturador termostatico ideal (controlador com autoridade total).

    Mantem Q_q = x Q (x vindo do balanco termico) estrangulando o ramal com
    pressao excedente; logo a carga na saida e
        H_out = H_src - max(h_q(x Q), h_f((1-x) Q)) - h_Kv(Q).
    Valido enquanto ambos os ramais tem pressao >= necessaria (sem saturacao)."""
    hot: Element
    cold: Element
    x_hot: float
    Kv: float = 4.5
    T: float = 40.0

    def branch_losses(self, Q):
        return self.hot.h(self.x_hot * Q), self.cold.h((1 - self.x_hot) * Q)

    def h(self, Q):
        hq, hf = self.branch_losses(Q)
        return max(hq, hf) + KvValve(self.Kv, self.T).h(Q)


# =============================================================== rede
@dataclass
class Node:
    name: str
    z: float = 0.0
    demand: float = 0.0              # m3/s saindo do no
    head: Optional[float] = None     # carga fixa (reservatorio/atmosfera)


@dataclass
class Link:
    name: str
    n1: str
    n2: str
    el: Element
    tag: str = ""


class Network:
    def __init__(self):
        self.nodes: Dict[str, Node] = {}
        self.links: List[Link] = []

    # ---------------------------------------------------------- construcao
    def add_node(self, name, z=0.0, demand=0.0, head=None):
        if name in self.nodes:
            raise ValueError(f"no duplicado {name}")
        self.nodes[name] = Node(name, z, demand, head)
        return name

    def add_link(self, name, n1, n2, el, tag=""):
        for n in (n1, n2):
            if n not in self.nodes:
                raise KeyError(n)
        self.links.append(Link(name, n1, n2, el, tag))
        return name

    def add_outlet(self, name, n_from, el, z, tag="bico"):
        """Bico descarregando na atmosfera: cria no de carga fixa H = z (p = 0 man.)."""
        atm = self.add_node(name + "@atm", z=z, head=z)
        return self.add_link(name, n_from, atm, el, tag)

    # ---------------------------------------------------------- solucao
    def solve(self, Q0=None, tol_h=1e-10, tol_q=1e-13, maxit=200, verbose=False):
        names = list(self.nodes)
        unk = [n for n in names if self.nodes[n].head is None]
        fixed = {n: self.nodes[n].head for n in names if self.nodes[n].head is not None}
        if not fixed:
            raise ValueError("rede sem no de carga fixa")
        iu = {n: i for i, n in enumerate(unk)}
        m, n = len(self.links), len(unk)
        Q = np.full(m, 1e-5) if Q0 is None else np.array(Q0, float)
        H = np.full(n, float(np.mean(list(fixed.values()))))
        d = np.array([self.nodes[u].demand for u in unk])

        def heads(Hv):
            return {**fixed, **{u: Hv[iu[u]] for u in unk}}

        def residual(Qv, Hv):
            hd = heads(Hv)
            F = np.array([hd[l.n1] - hd[l.n2] - l.el.h(Qv[k]) for k, l in enumerate(self.links)])
            Gq = d.copy()
            for k, l in enumerate(self.links):
                if l.n1 in iu:
                    Gq[iu[l.n1]] += Qv[k]
                if l.n2 in iu:
                    Gq[iu[l.n2]] -= Qv[k]
            return F, Gq

        qs = 1e-5  # escala de vazao p/ funcao merito
        F, Gq = residual(Q, H)
        it = 0
        for it in range(1, maxit + 1):
            J = np.zeros((m + n, m + n))
            for k, l in enumerate(self.links):
                J[k, k] = -max(l.el.dh(Q[k]), 1e-3)
                if l.n1 in iu:
                    J[k, m + iu[l.n1]] = 1.0
                    J[m + iu[l.n1], k] = 1.0
                if l.n2 in iu:
                    J[k, m + iu[l.n2]] = -1.0
                    J[m + iu[l.n2], k] = -1.0
            r = np.concatenate([F, Gq])
            step = np.linalg.solve(J, -r)
            merit0 = np.sum(F**2) + np.sum((Gq / qs) ** 2)
            lam = 1.0
            while True:
                Qn, Hn = Q + lam * step[:m], H + lam * step[m:]
                Fn, Gn = residual(Qn, Hn)
                merit = np.sum(Fn**2) + np.sum((Gn / qs) ** 2)
                if merit < merit0 or lam < 1e-6:
                    break
                lam *= 0.5
            Q, H, F, Gq = Qn, Hn, Fn, Gn
            if verbose:
                print(it, lam, np.max(np.abs(F)), np.max(np.abs(Gq)) if n else 0)
            if np.max(np.abs(F)) < tol_h and (n == 0 or np.max(np.abs(Gq)) < tol_q):
                break
        else:
            raise RuntimeError("rede nao convergiu")
        hd = heads(H)
        return Solution(self, dict(zip([l.name for l in self.links], Q)), hd, it,
                        float(np.max(np.abs(F))), float(np.max(np.abs(Gq))) if n else 0.0)


@dataclass
class Solution:
    net: Network
    Q: Dict[str, float]
    H: Dict[str, float]
    iterations: int
    res_h: float
    res_q: float

    def p_mca(self, node):
        return self.H[node] - self.net.nodes[node].z

    def outlets(self, tag="bico"):
        return {l.name: self.Q[l.name] for l in self.net.links if l.tag == tag}

    def node_balance(self):
        """Residuo de massa em cada no interno (m3/s)."""
        bal = {n: self.net.nodes[n].demand for n in self.net.nodes if self.net.nodes[n].head is None}
        for l in self.net.links:
            q = self.Q[l.name]
            if l.n1 in bal:
                bal[l.n1] += q
            if l.n2 in bal:
                bal[l.n2] -= q
        return bal


# =============================================================== uniformidade
def uniformity(q: Sequence[float]) -> Dict[str, float]:
    q = np.asarray(list(q), float)
    mean = q.mean()
    cv = q.std(ddof=0) / mean
    cu = 1.0 - np.mean(np.abs(q - mean)) / mean          # Christiansen (1942)
    q25 = np.sort(q)[: max(1, len(q) // 4)].mean()
    eu = q25 / mean                                       # Keller & Karmeli (1974)
    return dict(mean_lpm=mean / LPM, min_max=q.min() / q.max(), cv=cv, cu=cu, eu=eu)


def christiansen_F(N: int, m: float = 2.0) -> float:
    """Fator F de Christiansen (1942): perda num coletor com N saidas iguais, a
    primeira a um espacamento inteiro da entrada, dividida pela perda do mesmo
    tubo conduzindo a vazao total por todo o comprimento: F = sum_{j=1}^N j^m / N^{m+1}."""
    j = np.arange(1, N + 1)
    return float(np.sum(j**m) / N ** (m + 1))


def manifold_dH_discrete(N: int, topology: str, m: float = 2.0) -> float:
    """Variacao de carga adimensional (em unidades R q^m Delta) num coletor com N
    bicos de mesma vazao q, espacamento Delta, primeiro bico a Delta/2 do ponto de
    alimentacao (geometria usada em build_manifold):
       serie:      sum_{j=1}^{N-1} j^m + N^m/2
       anel 1 alimentacao: idem com N/2  (cada metade)
       anel 2 alimentacoes: idem com N/4.
    Limite continuo: dH_serie = R Q^m L/(m+1); anel1 = 2^-(m+1) dH_serie;
    anel2 = 4^-(m+1) dH_serie."""
    n = {"serie": N, "anel1": N / 2, "anel2": N / 4}[topology]
    if abs(n - round(n)) > 1e-12:
        raise ValueError("N incompativel com a topologia")
    n = int(round(n))
    return float(sum(j**m for j in range(1, n)) + n**m / 2)


def build_manifold(net: Network, prefix: str, feed_nodes: Sequence[str], N: int,
                   length: float, pipe_D: float, eps: float, nozzle: Element,
                   z: float, topology: str, T: float = 40.0, K_run: float = 0.0,
                   f_fixed: Optional[float] = None, nozzle_list: Optional[List[Element]] = None):
    """Constroi um coletor horizontal de N bicos igualmente espacados.

    topology: 'serie' (alimentado numa ponta, ponta oposta cega),
              'anel1' (anel fechado de perimetro `length`, 1 alimentacao),
              'anel2' (anel, 2 alimentacoes diametralmente opostas).
    feed_nodes: no(s) de alimentacao ja existentes (1 ou 2).
    Retorna lista dos nomes dos links-bico.
    Para um coletor em espiral aberto (arco), 'anel1' equivale a um arco
    alimentado pelas DUAS pontas a partir do mesmo no (identico hidraulicamente)."""
    delta = length / N
    nz = [f"{prefix}_n{i}" for i in range(N)]
    for n_ in nz:
        net.add_node(n_, z=z)
    outs = []
    for i, n_ in enumerate(nz):
        el = nozzle_list[i] if nozzle_list else nozzle
        outs.append(net.add_outlet(f"{prefix}_b{i}", n_, el, z=z))

    def P(L):
        return Pipe(D=pipe_D, L=L, eps=eps, K=K_run, T=T, f_fixed=f_fixed)

    if topology == "serie":
        net.add_link(f"{prefix}_s0", feed_nodes[0], nz[0], P(delta / 2))
        for i in range(N - 1):
            net.add_link(f"{prefix}_s{i+1}", nz[i], nz[i + 1], P(delta))
    elif topology in ("anel1", "anel2"):
        # bicos nos angulos (i + 1/2) 2pi/N; alimentacao em 0 (e em pi se anel2)
        net.add_link(f"{prefix}_f0a", feed_nodes[0], nz[0], P(delta / 2))
        net.add_link(f"{prefix}_f0b", feed_nodes[0], nz[N - 1], P(delta / 2))
        skip = None
        if topology == "anel2":
            if N % 2:
                raise ValueError("anel2 requer N par")
            h = N // 2
            net.add_link(f"{prefix}_f1a", feed_nodes[1], nz[h - 1], P(delta / 2))
            net.add_link(f"{prefix}_f1b", feed_nodes[1], nz[h], P(delta / 2))
            skip = h - 1
        for i in range(N - 1):
            if i == skip:
                continue
            net.add_link(f"{prefix}_s{i}", nz[i], nz[i + 1], P(delta))
    else:
        raise ValueError(topology)
    return outs


def build_arc(net: Network, prefix: str, s_noz: Sequence[float], feeds: Sequence[Tuple[float, str]],
              D: float, eps: float, nozzles: Sequence[Element], z: float, T: float = 40.0,
              K_run: float = 0.0, tag: str = "bico", f_fixed: Optional[float] = None) -> List[str]:
    """Coletor em ARCO (parede espiral/cilindrica) com bicos em posicoes arbitrarias s_i
    (coordenada desenvolvida, m) e alimentacoes em posicoes s_f ligadas a nos existentes.
    Pontos ordenados por s; cada trecho entre pontos consecutivos e um tubo de comprimento
    Delta s. Pontas sem alimentacao sao cegas. Retorna os nomes dos links-bico.
      1 alimentacao na ponta   -> coletor em serie
      1 alimentacao no centro  -> equivalente a anel com 1 alimentacao (2 metades cegas)
      alimentacao nas 2 pontas -> equivalente a anel com 1 alimentacao (ponto de estagnacao interno)
      2 pontas + centro        -> equivalente a anel com 2 alimentacoes."""
    pts = [(float(si), "noz", i) for i, si in enumerate(s_noz)] + [(float(sf), "feed", n) for sf, n in feeds]
    pts.sort(key=lambda t: t[0])
    outs, names = [], []
    for k, (si, kind, ref) in enumerate(pts):
        if kind == "noz":
            nn = f"{prefix}_n{ref}"
            net.add_node(nn, z=z)
            outs.append(net.add_outlet(f"{prefix}_b{ref}", nn, nozzles[ref], z=z, tag=tag))
            names.append(nn)
        else:
            names.append(ref)
    for k in range(len(pts) - 1):
        L = max(pts[k + 1][0] - pts[k][0], 0.01)
        net.add_link(f"{prefix}_s{k}", names[k], names[k + 1], Pipe(D=D, L=L, eps=eps, K=K_run, T=T, f_fixed=f_fixed),
                     tag="tubo")
    outs.sort(key=lambda o: int(o.rsplit("_b", 1)[1]))
    return outs


def nozzle_diameter(Q_lpm: float, dh: float, Cd: float) -> float:
    """Diametro do bico que da Q com carga dh: d = sqrt(4Q/(pi Cd sqrt(2 g dh)))."""
    return math.sqrt(4 * Q_lpm * LPM / (math.pi * Cd * math.sqrt(2 * G * dh)))


def graded_diameters(d_ref: float, dh_ref: float, dh: Sequence[float]) -> List[float]:
    """Compensacao de desnivel entre aneis: Q igual se d_k^2 sqrt(dh_k) = const
    => d_k = d_ref (dh_ref/dh_k)^{1/4} (Cd constante)."""
    return [d_ref * (dh_ref / x) ** 0.25 for x in dh]


# =============================================================== golpe de ariete
def wave_speed(spec: PipeSpec, T: float = 20.0, anchoring: str = "thick") -> float:
    """Celeridade (Korteweg generalizada, Wylie & Streeter 1993, eq. 2.21):
        a = sqrt( (K/rho) / (1 + (K/E)(D/e) psi) )
    psi para tubo de parede espessa ancorado contra movimento axial:
        psi = 2 (e/D)(1 + nu) + D (1 - nu^2)/(D + e).
    'thin': psi = 1 - nu^2 (parede fina ancorada)."""
    K = float(bulk_modulus_w(T))
    rho = float(rho_w(T))
    D, e, nu = spec.ID, spec.e, spec.nu_p
    psi = 2 * (e / D) * (1 + nu) + D * (1 - nu**2) / (D + e) if anchoring == "thick" else 1 - nu**2
    return math.sqrt((K / rho) / (1 + (K / spec.E) * (D / e) * psi))


def joukowsky(rho: float, a: float, dV: float) -> float:
    """Sobrepressao de Joukowsky (fechamento rapido, t_c <= 2L/a): dp = rho a dV [Pa]."""
    return rho * a * dV


def michaud(rho: float, L: float, V: float, t_c: float) -> float:
    """Fechamento lento (t_c > 2L/a), estimativa de Michaud: dp = 2 rho L V / t_c [Pa]."""
    return 2 * rho * L * V / t_c


def water_hammer(spec: PipeSpec, L: float, V: float, t_close: float, T: float = 20.0):
    a = wave_speed(spec, T)
    rho = float(rho_w(T))
    tcrit = 2 * L / a
    dp = joukowsky(rho, a, V) if t_close <= tcrit else min(joukowsky(rho, a, V), michaud(rho, L, V, t_close))
    return dict(a=a, t_crit=tcrit, dp_kPa=dp / 1e3, dp_mca=dp / (rho * G),
                dp_joukowsky_kPa=joukowsky(rho, a, V) / 1e3)


# =============================================================== bombas
PUMPS: Dict[str, PumpCurve] = {
    # Komeco TP 820: (0, 34), (20 L/min, 15 mca), (35 L/min, 0) [F datasheet]; ajuste exato
    "Komeco TP 820": PumpCurve.through_points(
        "Komeco TP 820", [(0, 34.0), (20, 15.0), (35, 0.0)],
        source="https://www.komeco.com.br/arquivos/datasheet/bombas-pressurizadores/pressurizadores/datasheet-bomba-tp-820-825.pdf",
        q_min_lpm=4.0, p_on_mca=12.0, T_max=60.0, P_W=180),
    "Komeco TP 825": PumpCurve.through_points(
        "Komeco TP 825", [(0, 38.0), (25, 15.0), (42, 0.0)],
        source="https://www.komeco.com.br/arquivos/datasheet/bombas-pressurizadores/pressurizadores/datasheet-bomba-tp-820-825.pdf",
        q_min_lpm=9.0, p_on_mca=20.0, T_max=60.0, P_W=370),
    # Lorenzetti: apenas extremos (H0, Qmax) publicados -> forma quadratica pura [H]
    "Lorenzetti PL-20": PumpCurve.through_points(
        "Lorenzetti PL-20", [(0, 20.0), (42, 0.0)],
        source="https://lorenzetti.com.br/docs/default-source/cat%C3%A1logos/pressurizadores.pdf",
        q_min_lpm=2.2, T_max=90.0, P_W=350),
    "Lorenzetti PL-400P": PumpCurve.through_points(
        "Lorenzetti PL-400P", [(0, 40.0), (37.5, 0.0)],
        source="https://lorenzetti.com.br/docs/default-source/cat%C3%A1logos/pressurizadores.pdf",
        q_min_lpm=3.0, T_max=60.0, P_W=370),
    # Pressurizador com inversor a PRESSAO CONSTANTE (generico, NAO e curva de catalogo):
    # H ~ H_set ate Q_lim. Usado so no estudo de mitigacao do modo hibrido [H].
    "Inversor pressao constante 22 mca (generico)": PumpCurve(
        "Inversor pressao constante 22 mca (generico)", 22.0, 0.0, -0.0004, q_max_lpm=60.0,
        source="HIPOTESE (classe Grundfos SCALA2 / Komeco Smartpress; curva real a obter)",
        q_min_lpm=1.5, T_max=45.0, P_W=550),
    "Komeco UP 725": PumpCurve.through_points(
        "Komeco UP 725", [(0, 40.0), (37.5, 0.0)],
        source="https://www.komeco.com.br/arquivos/manuais/bombas-pressurizadores/pressurizadores/manual-bomba-up-725.pdf",
        q_min_lpm=3.0, T_max=60.0, P_W=370),
}


# ---------------------------------------------------------------------------------------------
# Pressurizadores com inversor a PRESSAO CONSTANTE (decisao de projeto: UMA bomba por cenario).
# Revisao N4: so entram no catalogo de SELECAO bombas com a curva Q-H publicada por PONTOS.
@dataclass
class TabulatedPumpCurve(PumpCurve):
    """Curva de rotacao maxima dada por tabela [F]. Dentro da tabela: interpolacao linear.
    Abaixo da menor vazao tabelada a carga real e MAIOR que a do ponto de maior carga, mas nao e
    publicada: usamos esse ponto como cota inferior conservadora (H nao cresce). Acima da maior
    vazao: extrapolacao do ajuste quadratico [H]. c0 (shut-off) = ajuste quadratico em q = 0 [H]."""
    table: Tuple[Tuple[float, float], ...] = ()      # (q [L/min], H [m]) crescente em q

    def H(self, q_lpm):
        qs = [a for a, _ in self.table]
        hs = [b for _, b in self.table]
        q = float(q_lpm)
        if q <= qs[0]:
            return hs[0]
        if q <= qs[-1]:
            return float(np.interp(q, qs, hs))
        return self.c0 + self.c1 * q + self.c2 * q * q


def _tabulated(name, pts_m3h, **kw):
    pts = sorted((q * 1000 / 60, h) for q, h in pts_m3h)          # m3/h -> L/min
    A = np.vstack([np.ones(len(pts)), [p[0] for p in pts], [p[0] ** 2 for p in pts]]).T
    c = np.linalg.lstsq(A, np.array([p[1] for p in pts]), rcond=None)[0]
    return TabulatedPumpCurve(name, float(c[0]), float(c[1]), float(c[2]), q_max_lpm=pts[-1][0], table=tuple(pts), **kw)


_SCH = "https://schneidermotobombas.blob.core.windows.net/media/205147/schneider_catalogo_pressurizacao_07-2018.pdf"
CP_PUMPS: Dict[str, PumpCurve] = {
    # Schneider SUBDRIVE INLINE 1100 (pressao constante, inversor, monofasico 220 V, motor 1,2 cv IP-68):
    # tabela vazao x altura manometrica a 3500 rpm, 17-42 mca [F]; liquido <= 40 C [F]; succao >= 2 mca [F].
    # Faixa de setpoint e vazao minima NAO publicadas [H-PUMP-3].
    "Schneider Subdrive Inline 1100": _tabulated(
        "Schneider Subdrive Inline 1100",
        [(8.9, 17), (8.8, 18), (8.6, 19), (8.5, 20), (8.2, 22), (7.9, 24), (7.7, 26), (7.4, 28), (7.1, 30), (6.8, 32),
         (6.4, 34), (6.1, 36), (5.7, 38), (5.2, 40), (4.3, 42)],
        source=_SCH, q_min_lpm=0.0, T_max=40.0, P_W=1.2 * 735.5),
}
CP_PUMP_META = {"Schneider Subdrive Inline 1100": dict(P2_W=1.2 * 735.5, P2_src="[F] 1,2 cv", T_max_src="[F] 40 C",
                                                       H0_est=1.15 * 42.0, H0_src="[H-PUMP-6] shut-off nao publicado: 1,15 x a maior carga tabelada (42 mca)",
                                                       q_min_src="[H] nao publicada (0 adotado)", setpoint_src="[H] nao publicada",
                                                       price=4500.0)}
CP_SETPOINT_RANGE_BAR = (1.5, 4.5)   # [H-PUMP-3] faixa de ajuste assumida (nao publicada)
PUMP_ETA_MIN = 0.40                  # [H-PUMP-5] rendimento hidraulico minimo para a checagem de potencia

# Pressurizadores com inversor SEM curva publicada por pontos (fora da selecao; so referencia, revisao N4):
CP_PUMPS_REF: Dict[str, PumpCurve] = {
    "Grundfos SCALA2 3-45": PumpCurve(
        "Grundfos SCALA2 3-45", 45.0, 0.0, (27.0 - 45.0) / 50.0**2, q_max_lpm=50.0 / math.sqrt(1 - 27.0 / 45.0),
        source="https://api.grundfos.com/literature/Grundfosliterature-6226707.pdf (so Hmax e ponto nominal)", P_W=550),
    "Komeco Smartpress 37": PumpCurve.through_points(
        "Komeco Smartpress 37", [(0, 37.0), (133.0, 0.0)],
        source="https://www.komeco.com.br/arquivos/datasheet/bombas-pressurizadores/bomba-inversora/datasheet-bomba-smartpress.pdf (so extremos)",
        P_W=550),
}

# Valvula redutora de pressao (Honeywell/Resideo D06F, carcaca latao DZR, saida 1,5-6 bar, kvs por DN [F]).
# A ficha exige perda minima de 1 bar e protecao por VALVULA DE ALIVIO a jusante, com a VRP ajustada >= 20 %
# abaixo da abertura da alivio [F] (revisao N3). Fica na agua fria, antes do aquecedor: nunca ve citrico.
PRV_MODELS = (("Resideo D06F DN20", 0.020, 3.1), ("Resideo D06F DN25", 0.025, 5.8), ("Resideo D06F DN40", 0.040, 12.6))
PRV_SRC = "https://homecomfort-techlit.resideo.com/emeadocuments/pim%20-%20renamed/d06f-pd-en0h1002ge23.pdf"
PRV_MIN_DROP_BAR = 1.0               # [F] perda minima para regular
PRV_LOCKUP_BAR = 0.3                 # [H-PRV-2] sobrepressao de fechamento (lock-up) a vazao nula
RELIEF_OVERPRESSURE = 0.10           # [H-PRV-3] sobrepressao de abertura plena da valvula de alivio (fracao do ajuste)

# ---- Revisao R3 (C-1): corte termoativado independente no ponto de uso (ASSE 1062, TAFR) ----------------
_TAFR_SRC = ("https://bim.rwc.com/Asset/HG_TAFR-2014.pdf ; "
             "https://bim.rwc.com/item/thermostatic-mixing-valves-tmv/tmv-tafr-lf/24718")
TAFR_MODELS = {
    # Cash Acme (RWC) Heatguard ShowerSafe, item 24718: ASSE 1062 / CSA B125.3 / NSF61, latao sem chumbo,
    # 1/2" NPT, atuacao nominal 117 F (47 C) +-2 F, vazao reduzida a < 0,25 gpm acima disso,
    # vazao maxima 4,0 gpm, 1,5-145 psi, agua quente de alimentacao ate 185 F [F].
    "Heatguard ShowerSafe 24718": dict(
        T_act_C=(117.0 - 32.0) / 1.8, T_tol_K=2.0 / 1.8, q_max_lpm=4.0 * 3.78541, q_trip_lpm=0.25 * 3.78541,
        p_max_bar=145 * 0.0689476, D_ref=0.0127,
        dp_qmax_bar=0.5,          # [H-TAFR-1] perda a 4,0 gpm NAO publicada: 0,5 bar adotado (conservador p/ 1/2")
        t_resp_s=None,            # [H-TAFR-2] tempo de resposta NAO publicado
        price=650.0,              # [H] importado, R$/un
        src=_TAFR_SRC),
}


def tafr_element(model: str, n_par: int = 1) -> "KLoss":
    """TAFR como perda quadratica calibrada pela perda adotada na vazao maxima (H-TAFR-1);
    n_par unidades iguais em paralelo (K_eq = K / n^2 na mesma area de referencia)."""
    m = TAFR_MODELS[model]
    A = math.pi * m["D_ref"] ** 2 / 4
    v = m["q_max_lpm"] * LPM / A
    K = 2 * G * (m["dp_qmax_bar"] * 1e5 / (998.0 * G)) / v ** 2
    return KLoss(K=K / n_par ** 2, D=m["D_ref"])


TAFR_Q_USE = 0.90    # [H-TAFR-3] usa no maximo 90 % da vazao maxima de catalogo por unidade


def tafr_count(model: str, q_lpm: float) -> int:
    return max(1, math.ceil(q_lpm / (TAFR_Q_USE * TAFR_MODELS[model]["q_max_lpm"]) - 1e-9))


def npsh_available(z_level: float, z_pump: float, h_suction: float, T: float, z_site: float) -> float:
    """NPSH disponivel [m] = (p_atm - p_v)/(rho g) + (z_nivel - z_bomba) - h_succao."""
    rho = float(rho_w(T))
    return (p_atm(z_site) - float(psat_w(T))) / (rho * G) + (z_level - z_pump) - h_suction


def operating_point(curve: PumpCurve, system: Callable[[float], float], n_parallel: int = 1):
    """Intersecao H_b(q/n) = H_sis(q) por bisseccao (q em L/min)."""
    from scipy.optimize import brentq

    def f(q):
        return curve.H(q / n_parallel) - system(q)
    qmax = curve.q_max_lpm * n_parallel * 1.5
    if f(1e-6) < 0:
        return None
    return brentq(f, 1e-6, qmax)

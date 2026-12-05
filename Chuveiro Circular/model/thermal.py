"""
thermal.py - balanco termico do chuveiro: potencia, mistura, perdas na linha,
espera por agua quente, resfriamento de gotas no ar e consumo de gas.

Referencias principais
----------------------
[Gni76]  V. Gnielinski, Int. Chem. Eng. 16:359-368, 1976 (Nu turbulento em tubos).
[CC75]   S. W. Churchill, H. H. S. Chu, Int. J. Heat Mass Transfer 18:1049-1053, 1975
         (conveccao natural em cilindro horizontal).
[RM52]   W. E. Ranz, W. R. Marshall, Chem. Eng. Prog. 48(3):141-146 e 48(4):173-180, 1952.
[SN33]   L. Schiller, A. Naumann, VDI Zeitschrift 77:318-320, 1933 (arrasto de esfera).
[Spal53] D. B. Spalding, "The combustion of liquid fuels", 4th Symp. (Int.) Combustion, 1953
         (numero de transferencia B_M; m = pi d rho D Sh ln(1+B_M)).
[YC76]   M. C. Yuen, L. W. Chen, Combust. Sci. Technol. 14:147-154, 1976 (regra do 1/3).
[GM66]   R. P. Grant, S. Middleman, AIChE J. 12(4):669-678, 1966 (quebra de jato LAMINAR).
[SDF02]  K. A. Sallam, Z. Dai, G. M. Faeth, Int. J. Multiphase Flow 28:427-449, 2002 (jato TURBULENTO).
[ANP26]  ANP, Anuario Estatistico 2026, Fatores de conversao: PCI GLP 11.100 kcal/kg;
         GN seco 8.800 kcal/m3 (20 C, 1 atm).
         https://www.gov.br/anp/pt-br/centrais-de-conteudo/publicacoes/anuario-estatistico/arquivos-anuario-estatistico-2026/outras-pecas-documentais/fatores-de-conversao-2026.pdf
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Dict, Optional

import numpy as np
from scipy.integrate import quad, solve_ivp

import props as P
from hydraulics import LPM, PipeSpec, f_darcy

KCAL = 4186.8  # J (kcal IT)


# ================================================================ energia
def dh_water(T1: float, T2: float) -> float:
    """Variacao de entalpia especifica da agua liquida [J/kg] = int_{T1}^{T2} cp(T) dT
    (efeito de pressao em h desprezivel: v dp ~ 0.4 J/kg para 4 mca)."""
    return quad(lambda t: float(P.cp_w(t)), T1, T2)[0]


def power_heat(Q_lpm: float, T_in: float, T_out: float, T_vol: Optional[float] = None) -> float:
    """P = m_dot * int cp dT [W]. Q volumetrica medida a T_vol (default T_out)."""
    T_vol = T_out if T_vol is None else T_vol
    m = float(P.rho_w(T_vol)) * Q_lpm * LPM
    return m * dh_water(T_in, T_out)


def mix_fraction(T_cold: float, T_hot: float, T_mix: float) -> Dict[str, float]:
    """Fracao de agua quente (massica e volumetrica) num misturador adiabatico:
    m_q h(Tq) + m_f h(Tf) = m h(Tm)  =>  y = (h(Tm)-h(Tf))/(h(Tq)-h(Tf))."""
    y = dh_water(T_cold, T_mix) / dh_water(T_cold, T_hot)
    rho_m, rho_q, rho_f = (float(P.rho_w(t)) for t in (T_mix, T_hot, T_cold))
    xq_vol = y * rho_m / rho_q   # Q_q / Q_m (volumes medidos nas respectivas T)
    xf_vol = (1 - y) * rho_m / rho_f
    return dict(y_mass=y, x_hot_vol=xq_vol, x_cold_vol=xf_vol)


# ================================================================ perdas na linha
@dataclass
class Insulation:
    thickness: float = 0.013       # m (espuma elastomerica 13 mm) [H]
    k: float = 0.037               # W/(m K) a 40 C, tipico de espuma elastomerica [H]
    emissivity: float = 0.9        # superficie de borracha/fita [H]


def h_inside(spec: PipeSpec, Q_lpm: float, T: float) -> float:
    """Coeficiente convectivo interno [W/(m2 K)].
    Re<2300: Nu=3.66 (laminar desenvolvido, parede isoterma);
    Re>3000: Gnielinski [Gni76] com f de Colebrook (f/8 forma);
    transicao: interpolacao linear em Re."""
    D = spec.ID
    V = Q_lpm * LPM / spec.A
    nu = float(P.nu_w(T))
    Re = V * D / nu
    Pr = float(P.pr_w(T))
    k = float(P.k_w(T))

    def gni(Re_):
        f = f_darcy(Re_, spec.eps / D)
        return (f / 8) * (Re_ - 1000) * Pr / (1 + 12.7 * math.sqrt(f / 8) * (Pr ** (2 / 3) - 1))
    if Re < 2300:
        Nu = 3.66
    elif Re > 3000:
        Nu = gni(Re)
    else:
        t = (Re - 2300) / 700
        Nu = (1 - t) * 3.66 + t * gni(3000.0)
    return Nu * k / D


def h_outside(D_out: float, T_s: float, T_inf: float, eps: float) -> float:
    """Conveccao natural (Churchill-Chu [CC75], cilindro horizontal, todo Ra)
    + radiacao linearizada para vizinhanca a T_inf [W/(m2 K)]."""
    Tf = 0.5 * (T_s + T_inf)
    TK = Tf + P.T0K
    beta = 1.0 / TK
    nu = float(P.mu_air(Tf)) / (101325 * P.M_A / (P.R_U * TK))
    k = float(P.k_air(Tf))
    alpha = k / ((101325 * P.M_A / (P.R_U * TK)) * P.CP_AIR)
    Pr = nu / alpha
    Ra = P.G * beta * abs(T_s - T_inf) * D_out**3 / (nu * alpha) + 1e-12
    Nu = (0.60 + 0.387 * Ra ** (1 / 6) / (1 + (0.559 / Pr) ** (9 / 16)) ** (8 / 27)) ** 2
    hc = Nu * k / D_out
    Ts, Ti = T_s + P.T0K, T_inf + P.T0K
    hr = eps * P.SIGMA_SB * (Ts**2 + Ti**2) * (Ts + Ti)
    return hc + hr


def line_resistance(spec: PipeSpec, ins: Optional[Insulation], Q_lpm: float, T_w: float, T_inf: float):
    """Resistencia termica por metro R' [m K/W] = soma em serie:
       1/(h_i pi D_i) + ln(r_o/r_i)/(2 pi k_p) + ln(r_ins/r_o)/(2 pi k_ins) + 1/(h_o pi D_ext).
    h_o depende de T_superficie: iteracao de ponto fixo."""
    r_i, r_o = spec.ID / 2, spec.OD / 2
    R_conv_i = 1.0 / (h_inside(spec, Q_lpm, T_w) * math.pi * spec.ID) if Q_lpm > 0 else 0.0
    R_wall = math.log(r_o / r_i) / (2 * math.pi * spec.k_wall)
    if ins is not None and ins.thickness > 0:
        r_x = r_o + ins.thickness
        R_ins = math.log(r_x / r_o) / (2 * math.pi * ins.k)
        eps = ins.emissivity
    else:
        r_x, R_ins, eps = r_o, 0.0, 0.9
    T_s = T_inf + 0.5 * (T_w - T_inf)
    for _ in range(50):
        R_out = 1.0 / (h_outside(2 * r_x, T_s, T_inf, eps) * math.pi * 2 * r_x)
        R_tot = R_conv_i + R_wall + R_ins + R_out
        T_s_new = T_inf + (T_w - T_inf) * R_out / R_tot
        if abs(T_s_new - T_s) < 1e-6:
            break
        T_s = T_s_new
    return dict(R_tot=R_tot, R_conv_i=R_conv_i, R_wall=R_wall, R_ins=R_ins, R_out=R_out, T_surface=T_s)


def line_outlet_temperature(spec, ins, L, Q_lpm, T_in, T_inf):
    """Perfil exponencial (ODE m cp dT/dx = -(T - T_inf)/R'):
       T(L) = T_inf + (T_in - T_inf) exp(-L/(m cp R'))."""
    Tm = T_in
    for _ in range(5):  # propriedades a T media
        R = line_resistance(spec, ins, Q_lpm, Tm, T_inf)
        m = float(P.rho_w(Tm)) * Q_lpm * LPM
        cp = float(P.cp_w(Tm))
        T_out = T_inf + (T_in - T_inf) * math.exp(-L / (m * cp * R["R_tot"]))
        Tm = 0.5 * (T_in + T_out)
    loss_W = m * cp * (T_in - T_out)
    return dict(T_out=T_out, dT=T_in - T_out, loss_W=loss_W, R=R)


def warmup(spec: PipeSpec, L: float, Q_lpm: float, T_hot: float, T_amb: float,
           t_ignition: float = 5.0, V_extra_L: float = 0.0, ins: Optional[Insulation] = None) -> Dict:
    """Espera e desperdicio ate a agua quente chegar (linha fria a T_amb).

    Modelo de frente termica em escoamento pistonado, com equilibrio termico local
    agua-parede (problema hiperbolico dT/dt + v_f dT/dx = 0):
        v_f = v * C'_w / (C'_w + C'_p),   C' = rho c A (capacidade por metro)
    => t_frente = (V/Q) (1 + beta), beta = C'_p/C'_w.
    Limites: inferior (parede adiabatica, beta=0) e superior (equilibrio local).
    Inclui o tempo de ignicao/rampa do aquecedor t_ignition [H] e volume extra
    (trocador do aquecedor, coletor) V_extra_L [H]."""
    A_w = spec.A
    A_p = math.pi / 4 * (spec.OD**2 - spec.ID**2)
    Cw = float(P.rho_w(T_hot)) * float(P.cp_w(T_hot)) * A_w
    Cp = spec.rho_c_wall * A_p
    beta = Cp / Cw
    V = A_w * L + V_extra_L / 1000
    Q = Q_lpm * LPM
    t_lo = t_ignition + V / Q
    t_hi = t_ignition + V * (1 + beta) / Q
    # energia armazenada na linha ao fim do banho (dissipada depois): agua + parede
    E_store = (Cw + Cp) * L * (T_hot - T_amb)
    out = dict(V_line_L=A_w * L * 1000, beta=beta, t_min_s=t_lo, t_max_s=t_hi,
               waste_min_L=Q * t_lo * 1000, waste_max_L=Q * t_hi * 1000,
               E_line_kJ=E_store / 1e3)
    if ins is not None:
        R = line_resistance(spec, ins, 0.0, T_hot, T_amb)["R_tot"]
        out["tau_cool_min"] = (Cw + Cp) * R / 60.0  # constante de tempo de resfriamento estagnado
    return out


def recirculation(spec: PipeSpec, L_one_way: float, Q_rec_lpm: float, T_hot: float, T_amb: float,
                  ins: Insulation, t_ignition: float = 5.0) -> Dict:
    """Pre-aquecimento por recirculacao sob demanda (botao/sensor): bomba empurra a
    agua fria da linha de volta a entrada do aquecedor ate o retorno atingir T_hot.
    Tempo ~ volume do laco (ida+volta) x (1 + beta) / Q_rec. Agua desperdicada = 0.
    Energia por ciclo = capacidade termica do laco x (T_hot - T_amb) (dissipada depois)."""
    w = warmup(spec, 2 * L_one_way, Q_rec_lpm, T_hot, T_amb, t_ignition, ins=ins)
    return dict(t_preheat_s=w["t_max_s"], E_cycle_kJ=w["E_line_kJ"], waste_L=0.0,
                tau_cool_min=w.get("tau_cool_min"))


# ================================================================ gotas
@dataclass
class Ambient:
    T: float = 30.0      # C
    RH: float = 0.9
    z_site: float = 850.0  # m (BH)

    @property
    def p(self):
        return P.p_atm(self.z_site)


def droplet_flight(d0: float, T0: float, v0: float, s_target: float, amb: Ambient,
                   angle_deg: float = 0.0, rel_air_factor: float = 1.0) -> Dict:
    """Integra uma gota esferica (raio uniforme em T: Bi checado) de diametro d0 [m],
    temperatura T0 [C], velocidade v0 [m/s] com angulo de -angle_deg abaixo da
    horizontal, em ar parado (rel_air_factor=1, conservador: ar arrastado pelo
    spray reduz a velocidade relativa e o resfriamento), ate percorrer a distancia
    horizontal s_target [m].

    Equacoes (m = rho_l pi d^3/6):
      dm/dt     = -pi d rho_g D_v Sh ln(1 + B_M)                      [Spal53]
      m c dT/dt =  pi d k_g Nu (T_g - T)   (correcao de sopro no calor desprezada: B < 0.06)
                   + h_fg dm/dt + eps sigma pi d^2 (T_g^4 - T^4)
      m dv/dt   = -1/2 rho_g C_D (pi d^2/4) |v| v + m g                [SN33]
      Nu = 2 + 0.6 Re^1/2 Pr^1/3 ; Sh = 2 + 0.6 Re^1/2 Sc^1/3          [RM52]
    Propriedades do filme pela regra do 1/3 [YC76]."""
    p = amb.p
    Yinf = P.Yv_from_RH(amb.T, amb.RH, p)
    g = P.G
    a = math.radians(angle_deg)

    def rhs(t, y):
        m, T, x, zz, vx, vz = y
        rho_l = float(P.rho_w(T))
        d = (6 * m / (math.pi * rho_l)) ** (1 / 3)
        Ys = P.Yv_from_pv(float(P.psat_w(T)), p)
        Tf = T + (amb.T - T) / 3
        Yf = Ys + (Yinf - Ys) / 3
        rho_g = float(P.rho_moist_air(Tf, p, Yf))
        mu_g = float(P.mu_air(Tf))
        k_g = float(P.k_air(Tf))
        cp_g = (1 - Yf) * P.CP_AIR + Yf * P.CP_VAP
        Dv = float(P.D_va(Tf, p))
        vrel = math.hypot(vx, vz) * rel_air_factor
        Re = rho_g * vrel * d / mu_g
        Pr = mu_g * cp_g / k_g
        Sc = mu_g / (rho_g * Dv)
        Nu = 2 + 0.6 * math.sqrt(Re) * Pr ** (1 / 3)
        Sh = 2 + 0.6 * math.sqrt(Re) * Sc ** (1 / 3)
        BM = (Ys - Yinf) / (1 - Ys)
        mdot = -math.pi * d * rho_g * Dv * Sh * math.log1p(BM)   # <0 evaporando
        c_l = float(P.cp_w(T))
        q_conv = math.pi * d * k_g * Nu * (amb.T - T)
        q_rad = 0.95 * P.SIGMA_SB * math.pi * d * d * ((amb.T + P.T0K) ** 4 - (T + P.T0K) ** 4)
        dT = (q_conv + q_rad + float(P.hfg_w(T)) * mdot) / (m * c_l)
        Cd = 24 / max(Re, 1e-9) * (1 + 0.15 * Re**0.687) if Re < 1000 else 0.44
        Fd = 0.5 * rho_g * Cd * math.pi * d * d / 4 * vrel
        vmag = max(math.hypot(vx, vz), 1e-12)
        ax = -Fd * vrel * (vx / vmag) / m
        az = -Fd * vrel * (vz / vmag) / m - g
        return [mdot, dT, vx, vz, ax, az]

    m0 = float(P.rho_w(T0)) * math.pi * d0**3 / 6
    y0 = [m0, T0, 0.0, 0.0, v0 * math.cos(a), -v0 * math.sin(a)]

    def hit(t, y):
        return y[2] - s_target
    hit.terminal = True

    def stall(t, y):  # gota parou de avancar horizontalmente (nevoa fina)
        return y[4] - 1e-3
    stall.terminal = True
    sol = solve_ivp(rhs, (0, 30.0), y0, events=[hit, stall], method="LSODA",
                    rtol=1e-8, atol=[m0 * 1e-10, 1e-8, 1e-9, 1e-9, 1e-9, 1e-9], max_step=0.01)
    m, T, x, zz, vx, vz = sol.y[:, -1]
    reached = len(sol.t_events[0]) > 0
    # Biot (conducao interna) com h convectivo inicial
    k_l = float(P.k_w(T0))
    Tw = P.wet_bulb(amb.T, amb.RH, p)
    return dict(d0_um=d0 * 1e6, T_arrival=T, dT=T0 - T, t_flight=sol.t[-1], reached=reached,
                x_final=x, drop_z=-zz, mass_loss_pct=100 * (1 - m / m0), v_arrival=math.hypot(vx, vz),
                T_wet_bulb=Tw)


def jet_breakup_length(d_j: float, v: float, T: float) -> Dict[str, float]:
    """Comprimento intacto de jato livre:
       laminar:    L/d = 19.5 [We^1/2 (1 + 3 Oh)]^0.85        (Grant & Middleman 1966 [GM66])
       turbulento: L/d = 8.51 We^0.32  (Re > ~3000)        (Sallam, Dai & Faeth 2002, IJMF 28:427)
    e diametro de gota de Rayleigh d_gota ~ 1.89 d_jato (Rayleigh 1878).
    [H] correlacoes citadas de memoria da literatura classica; ordem de grandeza."""
    rho = float(P.rho_w(T))
    sig = float(P.sigma_w(T))
    mu = float(P.mu_w(T))
    We = rho * v * v * d_j / sig
    Oh = mu / math.sqrt(rho * sig * d_j)
    Re = rho * v * d_j / mu
    L_lam = 19.5 * (math.sqrt(We) * (1 + 3 * Oh)) ** 0.85 * d_j
    L_turb = 8.51 * We**0.32 * d_j
    return dict(We=We, Oh=Oh, Re=Re, L_break_m=L_turb if Re > 3000 else L_lam,
                L_lam_m=L_lam, L_turb_m=L_turb, d_drop_rayleigh=1.89 * d_j)


def required_outlet_temperature(T_skin: float, d0: float, v0: float, s: float, amb: Ambient,
                                angle_deg: float = 10.0) -> Dict:
    """Menor T de saida T0 tal que a gota chegue ao corpo a T_skin (bisseccao em T0)."""
    from scipy.optimize import brentq

    def f(T0):
        r = droplet_flight(d0, T0, v0, s, amb, angle_deg)
        return r["T_arrival"] - T_skin
    try:
        T0 = brentq(f, T_skin, 90.0, xtol=1e-3)
    except ValueError:
        return dict(T0=float("nan"), feasible=False)
    r = droplet_flight(d0, T0, v0, s, amb, angle_deg)
    return dict(T0=T0, feasible=r["reached"], **r)


# ================================================================ gas
@dataclass
class Fuel:
    name: str
    PCI: float          # J/kg (GLP) ou J/m3 (GN)
    unit: str
    price: float        # R$/unit
    price_src: str


FUELS = {
    "GLP": Fuel("GLP", 11100 * KCAL, "kg", 128.63 / 13.0,
                "P13 entregue, media Grande BH jul/2026 (Mercado Mineiro via Metropoles): R$ 128,63 / 13 kg"),
    "GN": Fuel("GN", 8800 * KCAL, "m3", 10.0,
               "HIPOTESE R$ 10,00/m3 (tarifa residencial Gasmig nao obtida; conferir fatura)"),
}


def heater_eta_pci(P_util_nom_W: float, gas_nom_per_h: float, fuel: Fuel) -> float:
    """Rendimento em base PCI implicito na ficha do fabricante:
       eta = P_util_nom / (consumo_nom * PCI). P_util_nom = vazao@dT20 * rho cp 20."""
    return P_util_nom_W / (gas_nom_per_h / 3600.0 * fuel.PCI)


def gas_per_bath(P_W: float, t_s: float, eta_pci: float, fuel: Fuel, E_extra_J: float = 0.0):
    """Gas por banho = (P t + E_extra)/(eta PCI). Hipotese H-GAS-1: rendimento constante
    em modulacao (fabricantes de aquecedor de passagem com modulacao continua)."""
    E = P_W * t_s + E_extra_J
    q = E / (eta_pci * fuel.PCI)
    return dict(E_MJ=E / 1e6, qty=q, unit=fuel.unit, cost=q * fuel.price)


# ================================================================ rede de gas (ramal do aquecedor)
GAS_PROPS = {
    # densidade e viscosidade a ~20 C, ~1 atm. GN: densidade 0,74 kg/m3 (ANP, fatores de conversao);
    # GLP vapor (mistura propano/butano ~50/50): rho ~2,2 kg/m3, mu ~7,5e-6 Pa s [H];
    # GN mu ~1,1e-5 Pa s [H]. Pressao de alimentacao dos aparelhos: GLP 2,8 kPa, GN 2,0 kPa (manuais).
    "GLP": dict(rho=2.2, mu=7.5e-6, p_supply=2800.0),
    "GN": dict(rho=0.74, mu=1.1e-5, p_supply=2000.0),
}


def gas_line(fuel: str, m_dot_per_h: float, spec: PipeSpec, L: float, K: float = 0.0) -> Dict:
    """Perda de carga no ramal de gas em baixa pressao (Darcy-Weisbach + Colebrook,
    escoamento incompressivel: valido pois dp/p < 1 %). m_dot_per_h em kg/h (GLP) ou m3/h (GN).
    Criterios (NBR 15526 via resumo, rel. 01): dp <= 10 % da pressao de operacao no ramal
    do aparelho; V <= 20 m/s."""
    gp = GAS_PROPS[fuel]
    Qv = (m_dot_per_h / gp["rho"] if fuel == "GLP" else m_dot_per_h) / 3600.0
    V = Qv / spec.A
    Re = gp["rho"] * V * spec.ID / gp["mu"]
    f = f_darcy(Re, spec.eps / spec.ID)
    dp = (f * L / spec.ID + K) * gp["rho"] * V * V / 2
    return dict(Q_m3h=Qv * 3600, V=V, Re=Re, dp_Pa=dp, dp_frac=dp / gp["p_supply"],
                ok=(dp <= 0.10 * gp["p_supply"]) and V <= 20.0)

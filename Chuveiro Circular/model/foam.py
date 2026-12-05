"""
foam.py -- Tensão superficial com tensoativo, quebra de jatos, gotas, respingo na pele,
aprisionamento de ar, espuma e névoa ensaboada.

Pergunta do dono: microjatos + sabonete formam uma "nuvem de espuma"?
Cadeia de modelos (cada etapa rotulada [FONTE]/[CALC]/[HIPÓTESE]):
  1. sigma_eq(c)  -- Szyszkowski (CAPB: parâmetros ajustados de Staszak et al., PMC4331618;
                     SLES: CMC de Zumpano et al. 2024) + CMC mista (Rubingh, beta < 0).
  2. sigma_dyn(t) -- adsorção controlada por difusão (Ward-Tordai, tempo curto).
  3. jato         -- We, Re, Oh, regime (Reitz), comprimento de quebra, diâmetro de gota.
  4. gota no ar   -- quebra secundária (We_g > ~12).
  5. impacto      -- parâmetro de respingo K (Mundo et al. 1995; Cossali et al. 1997).
  6. ar/espuma    -- incepção de arraste (v > v_e) x sobrevivência de bolhas (c/CMC).
  7. aerossol     -- coeficiente de partição água->ar medido em chuveiro (PMC6178840).
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq

try:
    from props import rho_w, mu_w, sigma_w, G
except Exception:  # pragma: no cover
    from dosing import rho_w, mu_w, G

    def sigma_w(T):
        tau = 1.0 - (np.asarray(T, dtype=float) + 273.15) / 647.096
        return 235.8e-3 * tau**1.256 * (1.0 - 0.625 * tau)

R = 8.314462618
try:
    from props import p_atm as _p_atm
    RHO_AIR = _p_atm(850.0) / (287.05 * 298.15)   # ar em BH (850 m, 91,7 kPa) a 25 C: 1,07 kg/m3 [CALC] (revisao M5)
except Exception:  # pragma: no cover
    RHO_AIR = 1.071
MU_AIR = 1.86e-5
LMIN = 1e-3 / 60


# =============================================================================
# 1. Tensoativos: Szyszkowski e CMC
# =============================================================================
@dataclass(frozen=True)
class Surfactant:
    name: str
    M: float          # g/mol
    cmc: float        # mol/m3
    A: float          # mol/m3  (constante de Szyszkowski: gamma = g0 - n R T G_inf ln(1 + c/A))
    G_inf: float      # mol/m2
    n: float = 1.0    # 1 não-iônico/zwitteriônico ou iônico com sal; 2 iônico em água pura


# [FONTE] Staszak, Wieczorek, Michocka, "Effect of Sodium Chloride on the Surface and Wetting
# Properties of Aqueous Solutions of Cocamidopropyl Betaine", PMC4331618, Tab. 1 (água):
# CMC 0,28e-3 mol/dm3, A_Sz 4,65e-8 mol/dm3, B_Sz 5,67e-2, G_inf 1,66e-6 mol/m2 (M = 356).
CAPB = Surfactant("CAPB", 356.0, 0.28, 4.65e-5, 1.66e-6, 1.0)
# idem com NaCl 0,01 M (próximo da força iônica de água de torneira + sal da fórmula diluída)
CAPB_SALT = Surfactant("CAPB 0,01M NaCl", 356.0, 0.89, 2.79e-5, 1.64e-6, 1.0)


def _A_from_gamma_cmc(cmc, gamma_cmc, G_inf, n=1.0, T=25.0, g0=None):
    g0 = float(sigma_w(T)) if g0 is None else g0
    return cmc / (math.exp((g0 - gamma_cmc) / (n * R * (T + 273.15) * G_inf)) - 1.0)


# [FONTE] Zumpano et al., Colloids Surf. A 686 (2024) 133375: CMC SLES-2EO = 3 mM, 3EO = 1,3 mM.
# [HIPÓTESE] gamma_cmc = 34 mN/m e G_inf = 2,5e-6 mol/m2 (n=1, água de torneira) -> A deduzido.
SLES2 = Surfactant("SLES-2EO", 376.0, 3.0, _A_from_gamma_cmc(3.0, 0.034, 2.5e-6), 2.5e-6, 1.0)


def sigma_szyszkowski(c, s: Surfactant, T=38.0):
    """gamma(c) = gamma0 - n R T G_inf ln(1 + c/A) para c < CMC; constante acima. [CALC]"""
    c = np.minimum(np.asarray(c, float), s.cmc)
    return float(sigma_w(T)) - s.n * R * (T + 273.15) * s.G_inf * np.log1p(c / s.A)


def mixed_cmc(x1, cmc1, cmc2, beta=-3.0):
    """CMC de mistura binária (Rubingh, solução regular).  x1 = fração molar de 1 no total.
    beta = 0 recupera Clint: 1/C = x1/C1 + x2/C2.  beta<0: sinergia.  [CALC; beta HIPÓTESE]"""
    x2 = 1 - x1
    if beta == 0 or x1 in (0, 1):
        return 1.0 / (x1 / cmc1 + x2 / cmc2)

    # Rubingh: x1 Cm = X f1 C1, x2 Cm = (1-X) f2 C2, f1 = exp(beta (1-X)^2), f2 = exp(beta X^2)
    # eliminando Cm: x1 (1-X) f2 C2 = x2 X f1 C1  (raiz única em (0,1));  1/Cm = sum x_i/(f_i C_i)
    def h(X):
        f1 = math.exp(beta * (1 - X)**2)
        f2 = math.exp(beta * X * X)
        return x1 * f2 * cmc2 * (1 - X) - x2 * f1 * cmc1 * X
    X = brentq(h, 1e-9, 1 - 1e-9)
    f1, f2 = math.exp(beta * (1 - X)**2), math.exp(beta * X * X)
    return 1.0 / (x1 / (f1 * cmc1) + x2 / (f2 * cmc2))


@dataclass(frozen=True)
class Blend:
    """Mistura SLES/CAPB do produto, com propriedades da mistura em solução diluída."""
    w_sles: float = 0.10
    w_capb: float = 0.03
    beta: float = -3.0           # [HIPÓTESE] sinergia aniônico/anfótero (literatura: -2 a -8)
    gamma_cmc: float = 0.031     # N/m [HIPÓTESE] típico de blends SLES/CAPB
    G_inf: float = 2.0e-6        # mol/m2 [HIPÓTESE]
    D: float = 5e-10             # m2/s difusividade do monômero [HIPÓTESE]

    def molar(self, ppm_product, rho_prod=1030.0):
        """mol/m3 de SLES e CAPB para ppm (v/v) de produto."""
        kg_m3 = ppm_product * 1e-6 * rho_prod
        return kg_m3 * self.w_sles / SLES2.M * 1e3, kg_m3 * self.w_capb / CAPB_SALT.M * 1e3

    def cmc(self, ppm_product=1000.0):
        c1, c2 = self.molar(ppm_product)
        return mixed_cmc(c1 / (c1 + c2), SLES2.cmc, CAPB_SALT.cmc, self.beta)

    def ctot(self, ppm_product):
        return sum(self.molar(ppm_product))

    def A(self, T=38.0):
        return _A_from_gamma_cmc(self.cmc(), self.gamma_cmc, self.G_inf, 1.0, T)

    def sigma_eq(self, ppm_product, T=38.0):
        c = min(self.ctot(ppm_product), self.cmc())
        return float(sigma_w(T)) - R * (T + 273.15) * self.G_inf * math.log1p(c / self.A(T))

    def Gamma_eq(self, ppm_product, T=38.0):
        c = min(self.ctot(ppm_product), self.cmc())
        return self.G_inf * c / (c + self.A(T))

    def sigma_dyn(self, ppm_product, t, T=38.0):
        """Ward-Tordai, limite de tempo curto sem retro-difusão: Gamma(t) = 2 c sqrt(D t/pi),
        saturando em Gamma_eq (interp. exponencial [HIPÓTESE]); gamma via equação de estado de
        Langmuir/Szyszkowski: gamma = gamma0 + R T G_inf ln(1 - Gamma/G_inf).  Micelas (c>CMC)
        aceleram -- ignorado (conservador: sigma_dyn maior)."""
        c = self.ctot(ppm_product)
        Geq = self.Gamma_eq(ppm_product, T)
        G0 = 2 * c * math.sqrt(self.D * t / math.pi)
        Gt = Geq * (1 - math.exp(-G0 / Geq)) if Geq > 0 else 0.0
        return float(sigma_w(T)) + R * (T + 273.15) * self.G_inf * math.log(1 - Gt / self.G_inf)

    def tau_D(self, ppm_product, T=38.0):
        """Tempo característico de adsorção difusiva: (Gamma_eq/c)^2/D."""
        c = self.ctot(ppm_product)
        return (self.Gamma_eq(ppm_product, T) / c)**2 / self.D

    def gibbs_elasticity(self, ppm_product, T=38.0):
        """E_G = -d gamma/d ln Gamma = R T G_inf c/A (Langmuir).  [CALC]"""
        c = min(self.ctot(ppm_product), self.cmc())
        return R * (T + 273.15) * self.G_inf * c / self.A(T)


# =============================================================================
# 2. Jatos
# =============================================================================
@dataclass
class Jet:
    q_Lmin: float = 1.0
    dp: float = 1.0e5          # pressão no bico [Pa]
    Cv: float = 0.95           # coef. de velocidade (bocal curto arredondado) [HIPÓTESE]
    T: float = 38.0
    sigma: float | None = None  # se None: água pura
    L_travel: float = 0.40     # bico -> pele [m] (parede R=0,58 m em geometry.py; corpo ~0,15-0,2 m)

    def __post_init__(self):
        self.rho = float(rho_w(self.T))
        self.mu = float(mu_w(self.T))
        self.s = float(sigma_w(self.T)) if self.sigma is None else self.sigma
        self.v = self.Cv * math.sqrt(2 * self.dp / self.rho)
        self.d = math.sqrt(4 * self.q_Lmin * LMIN / (math.pi * self.v))

    @property
    def We_l(self):
        return self.rho * self.v**2 * self.d / self.s

    @property
    def We_g(self):
        return RHO_AIR * self.v**2 * self.d / self.s

    @property
    def Re(self):
        return self.rho * self.v * self.d / self.mu

    @property
    def Oh(self):
        return self.mu / math.sqrt(self.rho * self.s * self.d)

    def regime(self):
        """Critérios de Reitz (1978) em We_g (como resumidos por Lin & Reitz, Annu. Rev. Fluid
        Mech. 30, 1998) [HIPÓTESE: limiares de literatura, não reconsultados nesta sessão]."""
        w = self.We_g
        if w < max(0.4, 1.2 + 3.41 * self.Oh**0.9):
            return "Rayleigh"
        if w < 13.0:
            return "1o induzido pelo vento"
        if w < 40.3:
            return "2o induzido pelo vento"
        return "atomizacao"

    def breakup_length(self):
        """(laminar) Grant & Middleman (1966): L/d = 19.5 [sqrt(We)(1+3Oh)]^0.85;
        (turbulento desenvolvido) Sallam et al. (2002): L/d ~ 8.51 We^0.32.  Devolve (L_lam, L_turb).
        [HIPÓTESE: correlações de literatura]."""
        x = math.sqrt(self.We_l) * (1 + 3 * self.Oh)
        return 19.5 * x**0.85 * self.d, 8.51 * self.We_l**0.32 * self.d

    def rayleigh_drop(self):
        """Comprimento de onda mais instável: Rayleigh (k a = 0,697 => lambda = 4,51 d), com o
        fator viscoso de Weber (1931) sqrt(1 + 3 Oh/sqrt2); gota = (1.5 lambda d^2)^(1/3).
        Para Oh -> 0: D = (1,5*4,508)^(1/3) d = 1,89 d.  [CALC]"""
        lam = math.pi / 0.697 * math.sqrt(1 + 3 * self.Oh / math.sqrt(2)) * self.d
        return (1.5 * lam * self.d**2)**(1 / 3)

    def drop_secondary(self, D=None, We_crit=12.0):
        """Gota primária no ar: quebra secundária se We_d = rho_g v^2 D/sigma > ~12 (bag).
        Distância de relaxação de velocidade ~ (rho_l/rho_g) D >> L_travel => v ~ const.
        t* = (D/v) sqrt(rho_l/rho_g); quebra completa ~ 5 t*.  [CALC; We_crit HIPÓTESE lit.]"""
        D = self.rayleigh_drop() if D is None else D
        We_d = RHO_AIR * self.v**2 * D / self.s
        tstar = D / self.v * math.sqrt(self.rho / RHO_AIR)
        return dict(D=D, We_d=We_d, breaks=We_d > We_crit, x_breakup=5 * tstar * self.v,
                    L_relax=self.rho / RHO_AIR * D)


def sauter_pressure_swirl(q_Lmin, dp, sigma, T=38.0):
    """Lefebvre (1989): SMD = 2.25 sigma^.25 mu^.25 mdot^.25 dP^-.5 rho_A^-.25 (bico de cone/
    pressure-swirl).  Usado para os jatos FORTES (modo híbrido) se forem de cone/leque.
    [HIPÓTESE: correlação de livro, não reconsultada]."""
    mdot = float(rho_w(T)) * q_Lmin * LMIN
    return 2.25 * sigma**0.25 * float(mu_w(T))**0.25 * mdot**0.25 * dp**-0.5 * RHO_AIR**-0.25


# =============================================================================
# 3. Impacto na pele / aprisionamento de ar / espuma
# =============================================================================
def splash_K(D, v, sigma, T=38.0):
    """Mundo, Sommerfeld & Tropea (1995): K = We^0.5 Re^0.25; respingo se K > 57,7 (parede seca).
    [HIPÓTESE: limiar de literatura]."""
    rho, mu = float(rho_w(T)), float(mu_w(T))
    We, Re = rho * v * v * D / sigma, rho * v * D / mu
    return math.sqrt(We) * Re**0.25


def splash_wet_film(D, v, sigma, h_film=2e-4, T=38.0):
    """Cossali, Coghe & Marengo (1997): respingo em filme se We Oh^-0.4 > 2100 + 5880 (h/D)^1.44.
    Devolve (valor, limiar).  [HIPÓTESE: correlação de literatura]."""
    rho, mu = float(rho_w(T)), float(mu_w(T))
    We = rho * v * v * D / sigma
    Oh = mu / math.sqrt(rho * sigma * D)
    return We * Oh**-0.4, 2100 + 5880 * (h_film / D)**1.44


V_ENTRAIN = 1.0   # m/s, velocidade de incepção de arraste de jato mergulhante em água [HIPÓTESE lit.]


def p_entrain(v, v_e=V_ENTRAIN, width=0.3):
    """'Probabilidade' (classificador logístico em ln v/v_e) de o impacto arrastar ar. [HIPÓTESE]"""
    return 1 / (1 + math.exp(-math.log(v / v_e) / width))


def p_bubble_survival(c_over_cmc, c_t=0.3, width=0.5):
    """Classificador logístico da sobrevivência de bolhas (inibição de coalescência por efeito
    Marangoni) em ln(c/CMC), centrado em c_t*CMC.  [HIPÓTESE fenomenológica; calibrar com
    teste de agitação/Ross-Miles do produto real -- ver memória sec. 2.6]."""
    if c_over_cmc <= 0:
        return 0.0
    return 1 / (1 + math.exp(-math.log(c_over_cmc / c_t) / width))


# =============================================================================
# 4. Aerossol ensaboado inalado
# =============================================================================
PC_BWA = 1.13e-5   # L/m3 -- [FONTE] PMC6178840 (Chattopadhyay et al., J. Aerosol Sci. 2017):
                   # coef. de partição água->ar de bactérias num chuveiro: 1,13e-5 (B. diminuta),
                   # 8,3e-6 L/m3 (P. aeruginosa); fração respirável > 94 %.


def inhaled_surfactant(c_active_mgL, t_min, breathing_m3h=0.6, PC=PC_BWA, margin=10.0):
    """Massa de ativo inalada [ug] = c_w * PC * V_resp, com margem (microjatos/pressão maior)."""
    C_air = c_active_mgL * PC * margin          # mg/m3
    return C_air * breathing_m3h * t_min / 60 * 1e3


# =============================================================================
# 5. Avaliação integrada
# =============================================================================
def assess(ppm_zone=1000.0, q_Lmin=1.0, dp=1.0e5, T=38.0, Q_zone=7.0, Q_total=32.5,
           blend: Blend = Blend(), t_soap_min=2.0):
    """Veredito para um bico de microjato da zona-sabonete."""
    jw = Jet(q_Lmin, dp, T=T)
    L_lam, L_turb = jw.breakup_length()
    t_surface = min(L_lam, jw.L_travel) / jw.v                # idade da superfície no impacto
    s_dyn = blend.sigma_dyn(ppm_zone, t_surface, T) if ppm_zone > 0 else jw.s
    s_eq = blend.sigma_eq(ppm_zone, T) if ppm_zone > 0 else jw.s
    js = Jet(q_Lmin, dp, T=T, sigma=s_dyn)
    Ls_lam, Ls_turb = js.breakup_length()
    D = js.rayleigh_drop()
    sec = js.drop_secondary(D)
    K = splash_K(D, js.v, s_dyn, T)
    wf, wf_thr = splash_wet_film(D, js.v, s_dyn, T=T)
    cmc = blend.cmc(max(ppm_zone, 1.0))
    r_zone = blend.ctot(ppm_zone) / cmc
    ppm_floor = ppm_zone * Q_zone / Q_total
    r_floor = blend.ctot(ppm_floor) / cmc
    active_mgL = ppm_zone * 1e-6 * 1030 * (blend.w_sles + blend.w_capb) * 1e3
    return dict(
        v=js.v, d_jet=js.d, We_l=js.We_l, We_g=js.We_g, Re=js.Re, Oh=js.Oh, regime=js.regime(),
        L_break_lam=Ls_lam, L_break_turb=Ls_turb, L_travel=js.L_travel,
        intact_at_skin=Ls_lam > js.L_travel, sigma_eq=s_eq, sigma_dyn=s_dyn, t_surface=t_surface,
        tau_D=blend.tau_D(ppm_zone, T) if ppm_zone > 0 else float("nan"),
        D_drop=D, secondary=sec, K_splash=K, splash_dry=K > 57.7, wet_film=(wf, wf_thr),
        c_over_cmc_zone=r_zone, c_over_cmc_floor=r_floor, cmc_mix_mM=cmc,
        P_entrain=p_entrain(js.v), P_foam_skin=p_entrain(js.v) * p_bubble_survival(r_zone),
        P_foam_floor=p_bubble_survival(r_floor), active_mgL=active_mgL,
        inhaled_ug=inhaled_surfactant(active_mgL, t_soap_min),
        E_gibbs=blend.gibbs_elasticity(ppm_zone, T) if ppm_zone > 0 else 0.0)


if __name__ == "__main__":
    b = Blend()
    print("CMC mista (mM) =", b.cmc(), " Clint:", mixed_cmc(0.76, SLES2.cmc, CAPB_SALT.cmc, 0))
    for ppm in (0, 200, 500, 1000, 1500, 2000):
        if ppm:
            print(ppm, "ppm: sigma_eq %.1f mN/m, c/CMC %.2f, tauD %.3f s, sigma_dyn(5ms) %.1f"
                  % (b.sigma_eq(ppm) * 1e3, b.ctot(ppm) / b.cmc(), b.tau_D(ppm), b.sigma_dyn(ppm, 5e-3) * 1e3))
    for dp in (0.2e5, 0.5e5, 1e5, 2e5, 3e5, 4e5):
        a = assess(1000, 1.0, dp)
        print("dp=%.1f bar v=%.1f d=%.2fmm WeG=%.1f %s Lb=%.2f/%.2f m D=%.2fmm sec=%s K=%.0f Pfs=%.2f Pff=%.2f inh=%.3f ug"
              % (dp / 1e5, a["v"], a["d_jet"] * 1e3, a["We_g"], a["regime"], a["L_break_lam"], a["L_break_turb"],
                 a["D_drop"] * 1e3, a["secondary"]["breaks"], a["K_splash"], a["P_foam_skin"], a["P_foam_floor"], a["inhaled_ug"]))
    print("SMD cone 3 L/min 2 bar:", sauter_pressure_swirl(3, 2e5, 0.070), sauter_pressure_swirl(3, 2e5, 0.035))

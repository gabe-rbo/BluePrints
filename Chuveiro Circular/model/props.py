"""
Propriedades termofisicas de agua liquida, vapor e ar umido (correlacoes referenciadas).

Todas as funcoes recebem T em graus Celsius (salvo indicacao) e devolvem SI.
Validacao contra IAPWS-95 (CoolProp 8.1) em tests/test_props.py; erro maximo
observado entre 5 e 80 C indicado em cada funcao.

Referencias
-----------
[Kell75]  G. S. Kell, "Density, thermal expansivity, and compressibility of liquid
          water from 0 to 150 C", J. Chem. Eng. Data 20(1):97-105, 1975.
[Popiel98] C. O. Popiel, J. Wojtkowiak, "Simple formulas for thermophysical
          properties of liquid water for heat transfer calculations (from 0 C to
          150 C)", Heat Transfer Engineering 19(3):87-101, 1998.
[Vogel]   Equacao de Vogel com A=2.414e-5 Pa s, B=247.8 K, C=140 K (forma
          classica citada em Al-Shemmeri, "Engineering Fluid Mechanics", 2012).
[Buck81]  A. L. Buck, "New equations for computing vapor pressure and enhancement
          factor", J. Appl. Meteorol. 20:1527-1532, 1981 (forma revisada 1996).
[IAPWS-ST] IAPWS R1-76(2014), tensao superficial da agua.
[PK97]    H. R. Pruppacher, J. D. Klett, "Microphysics of Clouds and
          Precipitation", 2a ed., 1997, eq. 13.3 (difusividade vapor-ar).
[Suth]    Lei de Sutherland para ar (White, "Viscous Fluid Flow", 3a ed., tab. 1-2).
[ISA]     Atmosfera padrao ICAO (ISO 2533:1975), troposfera.
"""
from __future__ import annotations

import numpy as np

G = 9.80665            # m/s2, gravidade padrao
R_U = 8.314462618      # J/(mol K)
M_W = 0.018015268      # kg/mol, agua
M_A = 0.0289647        # kg/mol, ar seco
SIGMA_SB = 5.670374419e-8  # W/(m2 K4)
T0K = 273.15


# ----------------------------------------------------------------- agua liquida
def rho_w(T):
    """Massa especifica da agua liquida a 1 atm [kg/m3]. [Kell75]; erro < 1e-5 (rel)."""
    T = np.asarray(T, dtype=float)
    num = (999.83952 + 16.945176 * T - 7.9870401e-3 * T**2 - 46.170461e-6 * T**3
           + 105.56302e-9 * T**4 - 280.54253e-12 * T**5)
    return num / (1.0 + 16.879850e-3 * T)


def cp_w(T):
    """Calor especifico isobarico [J/(kg K)]. [Popiel98]; erro < 0.1 %."""
    T = np.asarray(T, dtype=float)
    return 1e3 * (4.2174356 - 0.0056181625 * T + 0.0012992528 * T**1.5
                  - 0.00011535353 * T**2 + 4.14964e-6 * T**2.5)


def mu_w(T):
    """Viscosidade dinamica [Pa s]. Equacao de Vogel [Vogel]; erro < 1.2 % (5-80 C)."""
    TK = np.asarray(T, dtype=float) + T0K
    return 2.414e-5 * 10.0 ** (247.8 / (TK - 140.0))


def nu_w(T):
    """Viscosidade cinematica [m2/s]."""
    return mu_w(T) / rho_w(T)


def k_w(T):
    """Condutividade termica [W/(m K)]. [Popiel98]; erro < 1.3 %."""
    T = np.asarray(T, dtype=float)
    return (0.5650285 + 0.0026363895 * T - 0.00012516934 * T**1.5
            - 1.5154915e-6 * T**2 - 0.0009412945 * T**0.5)


def pr_w(T):
    return mu_w(T) * cp_w(T) / k_w(T)


def sigma_w(T):
    """Tensao superficial agua-ar [N/m]. [IAPWS-ST]."""
    tau = 1.0 - (np.asarray(T, dtype=float) + T0K) / 647.096
    return 235.8e-3 * tau**1.256 * (1.0 - 0.625 * tau)


def bulk_modulus_w(T):
    """Modulo de compressibilidade isentropico ~ isotermico da agua [Pa].
    Ajuste linear [H] a valores tabelados (2.15 GPa a 10 C; 2.29 GPa a 50 C);
    precisao ~1 % em 10-60 C. Usado apenas na celeridade (golpe de ariete)."""
    return 2.15e9 + (np.asarray(T, dtype=float) - 10.0) * 3.5e6


def psat_w(T):
    """Pressao de saturacao [Pa]. [Buck81] (1996); erro < 0.05 % em 5-80 C."""
    T = np.asarray(T, dtype=float)
    return 611.21 * np.exp((18.678 - T / 234.5) * (T / (257.14 + T)))


def hfg_w(T):
    """Entalpia de vaporizacao [J/kg]. Ajuste linear 2501 - 2.361 T kJ/kg
    (Rogers & Yau, "A Short Course in Cloud Physics", 1989); erro < 0.1 % em 0-60 C."""
    return 2.501e6 - 2361.0 * np.asarray(T, dtype=float)


# ---------------------------------------------------------------------- ar
def p_atm(z_m: float) -> float:
    """Pressao atmosferica padrao na altitude z [Pa]. [ISA]."""
    return 101325.0 * (1.0 - 2.25577e-5 * z_m) ** 5.25588


def mu_air(T):
    """Viscosidade do ar seco [Pa s]. [Suth] mu0=1.716e-5, T0=273.15 K, S=110.4 K."""
    TK = np.asarray(T, dtype=float) + T0K
    return 1.716e-5 * (TK / 273.15) ** 1.5 * (273.15 + 110.4) / (TK + 110.4)


def k_air(T):
    """Condutividade termica do ar [W/(m K)]. [Suth] k0=0.0241, S=194 K."""
    TK = np.asarray(T, dtype=float) + T0K
    return 0.0241 * (TK / 273.15) ** 1.5 * (273.15 + 194.0) / (TK + 194.0)


CP_AIR = 1006.0          # J/(kg K), ar seco 0-60 C (var. < 0.3 %)
CP_VAP = 1870.0          # J/(kg K), vapor d'agua ~ 20-60 C


def D_va(T, p):
    """Difusividade vapor d'agua - ar [m2/s]. [PK97]: 0.211 cm2/s (T/T0)^1.94 (p0/p)."""
    TK = np.asarray(T, dtype=float) + T0K
    return 0.211e-4 * (TK / 273.15) ** 1.94 * (101325.0 / p)


def rho_moist_air(T, p, Yv):
    """Massa especifica de ar umido (gas ideal) com fracao massica de vapor Yv."""
    TK = np.asarray(T, dtype=float) + T0K
    M_mix = 1.0 / (Yv / M_W + (1.0 - Yv) / M_A)
    return p * M_mix / (R_U * TK)


def Yv_from_pv(pv, p):
    """Fracao massica de vapor a partir da pressao parcial."""
    x = pv / p  # fracao molar
    return x * M_W / (x * M_W + (1.0 - x) * M_A)


def Yv_from_RH(T, RH, p):
    return Yv_from_pv(RH * psat_w(T), p)


def wet_bulb(T, RH, p):
    """Temperatura de bulbo umido psicrometrica [C] (balanco Le=1, resolvido por bisseccao).
    Limite inferior para a temperatura de uma gota que evapora em regime permanente."""
    from scipy.optimize import brentq
    w_inf = 0.621945 * RH * psat_w(T) / (p - RH * psat_w(T))

    def f(Tw):
        ws = 0.621945 * psat_w(Tw) / (p - psat_w(Tw))
        return (CP_AIR + CP_VAP * w_inf) * (T - Tw) - (ws - w_inf) * hfg_w(Tw)
    return brentq(f, -20.0, T + 1e-9)

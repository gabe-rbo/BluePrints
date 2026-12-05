"""
dosing.py -- Dosador 100 % mecânico do chuveiro (sabonete / aditivos / CIP).

Arquitetura escolhida (ver docs/memoria_dosador_espuma_limpeza.md, sec. 1):
    "keg" de bolsa (bag-in-bottle) pressurizado pela própria água da zona,
    com o diferencial gerado por um VENTURI de Herschel na linha da zona-sabonete
    (tomada de alta = montante do venturi -> casco do keg;  injeção = garganta),
    e medição por ORIFÍCIO VARIÁVEL de aresta viva (agulha com ranhura em V de
    profundidade perfilada), acionado por came pela alavanca tipo chopeira.

Lei de dose (regime de orifício, Cd constante):
    dP_v(Q) = rho_w/2 * (Q/(Cv*A_t))**2 * (1 - beta**4)               (venturi)
    q       = Cd_a * A_a(theta) * sqrt(2*dP_eff/rho_a)                   (agulha)
    =>  q/Q = (Cd_a/Cv) * (A_a/A_t) * sqrt(rho_w/rho_a) * sqrt(1-beta^4)  (independe de Q)
    c_prod  = phi * q/(Q+q)                                             (ppm v/v de produto)

Convenções: SI internamente; funções *_Lmin aceitam L/min.  T em graus C.
Rótulos nos docstrings:  [FONTE] (URL na memória), [CALC] (derivado aqui),
[HIPÓTESE] (valor assumido; validar em bancada).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field, replace

import numpy as np
from scipy.optimize import brentq
from scipy.special import erfc, erfcinv

try:  # propriedades da água do módulo comum (outro agente)
    from props import rho_w, mu_w, G
except Exception:  # pragma: no cover - fallback autocontido
    G = 9.80665

    def rho_w(T):
        T = np.asarray(T, dtype=float)
        num = (999.83952 + 16.945176 * T - 7.9870401e-3 * T**2 - 46.170461e-6 * T**3
               + 105.56302e-9 * T**4 - 280.54253e-12 * T**5)
        return num / (1.0 + 16.879850e-3 * T)

    def mu_w(T):
        return 2.414e-5 * 10.0 ** (247.8 / (np.asarray(T, dtype=float) + 273.15 - 140.0))

LMIN = 1e-3 / 60.0          # m3/s por L/min
R_GAS = 8.314462618


def lmin(q_m3s):
    return q_m3s / LMIN


# =============================================================================
# 1. Propriedades do aditivo (sabonete pré-diluído)
# =============================================================================
@dataclass(frozen=True)
class Product:
    """Sabonete líquido corporal 'transparente, sem perolizante'.  [HIPÓTESE]
    Composição típica de body wash SLES/CAPB; viscosidade do concentrado na faixa
    1-10 Pa s citada no relatório 03 (sec. 2.2)."""
    w_sles: float = 0.10          # fração mássica de SLES (ativo)
    w_capb: float = 0.03          # fração mássica de CAPB (ativo)
    rho: float = 1030.0           # kg/m3
    mu_25: float = 5.0            # Pa s a 25 C (concentrado)       [HIPÓTESE]
    Ea: float = 60e3              # J/mol, Arrhenius do concentrado [HIPÓTESE]
    k_hyd: float = 1.5            # vol. hidrodinâmico da micela / vol. do ativo [HIPÓTESE]
    phi_star: float = 0.35        # abaixo disso: micelas ~esféricas (sem wormlike) [HIPÓTESE]
    polymer_factor: float = 1.10  # contribuição de polímeros (guar/PQ) no diluído [HIPÓTESE]

    @property
    def w_active(self):
        return self.w_sles + self.w_capb


def mu_concentrate(prod: Product, T):
    TK = np.asarray(T, float) + 273.15
    return prod.mu_25 * np.exp(prod.Ea / R_GAS * (1.0 / TK - 1.0 / 298.15))


def mu_additive(phi, T, prod: Product = Product()):
    """Viscosidade [Pa s] do sabonete com fração volumétrica phi de produto em água.
    phi <= phi*: suspensão diluída de micelas (Batchelor 1977, 1+2.5F+6.2F^2) x água(T)
    phi >  phi*: interpolação log-linear até o concentrado (regime de micelas gigantes).
    [HIPÓTESE estrutural; calibrar com copo Ford/viscosímetro]."""
    phi = float(phi)

    def dilute(p):
        F = prod.k_hyd * prod.w_active * p
        return float(mu_w(T)) * (1 + 2.5 * F + 6.2 * F * F) * (prod.polymer_factor if p > 0 else 1.0)

    if phi <= prod.phi_star:
        return dilute(phi)
    m0, m1 = math.log(dilute(prod.phi_star)), math.log(float(mu_concentrate(prod, T)))
    s = (phi - prod.phi_star) / (1 - prod.phi_star)
    return math.exp(m0 + s * (m1 - m0))


def rho_additive(phi, T, prod: Product = Product()):
    return float(rho_w(T)) * (1 - phi) + prod.rho * phi


# =============================================================================
# 2. Coeficiente de descarga de orifício curto em função de Re
# =============================================================================
def cd_orifice(Re, L_over_D=0.0, cd_inf=0.61, B0=20.0):
    """1/Cd = 1/Cd_inf + (B0/Re)(1 + 2.25 L/D)  -- termo viscoso de Lichtarowicz et al. (1965)
    (forma citada por Lefebvre, 'Atomization and Sprays').  Re = D_h sqrt(2 dP rho)/mu
    (velocidade ideal de Bernoulli).  Para Re->0: Cd ~ Re/(B0(1+2.25L/D)) => q ~ dP (laminar).
    [HIPÓTESE: extrapolação para L/D<2 e seção triangular; calibrar]."""
    Re = np.asarray(Re, float)
    B = B0 * (1.0 + 2.25 * L_over_D)
    return 1.0 / (1.0 / cd_inf + B / np.maximum(Re, 1e-12))


def re_min_for_error(eps, L_over_D=0.0, cd_inf=0.61, B0=20.0):
    """Menor Re tal que Cd >= (1-eps) Cd_inf.   [CALC]
    Cd/Cd_inf = 1/(1 + Cd_inf B/Re) >= 1-eps  <=>  Re >= Cd_inf B (1-eps)/eps."""
    B = B0 * (1.0 + 2.25 * L_over_D)
    return cd_inf * B * (1 - eps) / eps


# =============================================================================
# 3. Elementos de pressão diferencial na linha principal
# =============================================================================
@dataclass(frozen=True)
class Venturi:
    """Venturi clássico (Herschel).  Cv ~ 0.985 e perda permanente 5-20 % do diferencial
    (ordem de grandeza ISO 5167-4) [HIPÓTESE: norma não consultada nesta sessão]."""
    D1: float = 15e-3
    dt: float = 5.2e-3
    Cv: float = 0.985
    loss_frac: float = 0.15

    @property
    def beta(self):
        return self.dt / self.D1

    @property
    def At(self):
        return math.pi * self.dt**2 / 4

    def dp(self, Q, T=38.0):
        """Diferencial montante-garganta [Pa], Q em m3/s."""
        return 0.5 * float(rho_w(T)) * (np.asarray(Q) / (self.Cv * self.At))**2 * (1 - self.beta**4)

    def dp_perm(self, Q, T=38.0):
        return self.loss_frac * self.dp(Q, T)

    def Re_throat(self, Q, T=38.0):
        return 4 * float(rho_w(T)) * np.asarray(Q) / (math.pi * self.dt * float(mu_w(T)))

    @staticmethod
    def design(Q_ref, dP_ref, T=38.0, D1=15e-3, Cv=0.985, loss_frac=0.15):
        """Garganta que produz dP_ref a Q_ref (resolve beta implícito).  [CALC]"""
        def f(dt):
            return Venturi(D1, dt, Cv, loss_frac).dp(Q_ref, T) - dP_ref
        dt = brentq(f, 0.05 * D1, 0.95 * D1)
        return Venturi(D1, dt, Cv, loss_frac)


@dataclass(frozen=True)
class OrificePlate:
    """Placa de orifício de canto (para comparação). Perda permanente ~ (1 - beta^1.9) dP
    (aprox. clássica de ISO 5167-2)  [HIPÓTESE]."""
    D1: float = 15e-3
    d: float = 6e-3
    Cd: float = 0.61

    @property
    def beta(self):
        return self.d / self.D1

    def dp(self, Q, T=38.0):
        A = math.pi * self.d**2 / 4
        return 0.5 * float(rho_w(T)) * (np.asarray(Q) / (self.Cd * A))**2 * (1 - self.beta**4)

    def dp_perm(self, Q, T=38.0):
        return (1 - self.beta**1.9) * self.dp(Q, T)


# =============================================================================
# 4. Geometria do orifício variável
# =============================================================================
def vgroove_area(delta, R=2.0e-3, gamma=math.radians(90)):
    """Área [m2] da passagem formada por uma ranhura em V (ângulo incluso gamma,
    profundidade delta medida da geratriz) num pino de raio R dentro de furo de raio R
    (folga nula): triângulo apex-P+-P- + segmento circular além da corda.  [CALC, exato]."""
    delta = np.asarray(delta, float)
    h = gamma / 2
    out = np.zeros_like(delta)
    pos = delta > 0
    d = delta[pos]
    x0 = R - d                                  # apex no eixo x
    # flanco: (x0 + s cos h, s sin h);  |.|^2 = R^2  -> s^2 + 2 x0 cos h s + x0^2 - R^2 = 0
    b = x0 * math.cos(h)
    s = -b + np.sqrt(b * b - (x0 * x0 - R * R))
    yP = s * math.sin(h)
    xP = x0 + s * math.cos(h)
    tri = 0.5 * (xP - x0) * 2 * yP
    ang = 2 * np.arctan2(yP, xP)                # ângulo central da corda
    seg = 0.5 * R * R * (ang - np.sin(ang))
    out[pos] = tri + seg
    return out if out.ndim else float(out)


def vgroove_perimeter(delta, R=2.0e-3, gamma=math.radians(90)):
    """Perímetro molhado (dois flancos + arco do furo).  [CALC]"""
    delta = np.asarray(delta, float)
    h = gamma / 2
    x0 = R - delta
    b = x0 * math.cos(h)
    s = -b + np.sqrt(np.maximum(b * b - (x0 * x0 - R * R), 0))
    yP, xP = s * math.sin(h), x0 + s * math.cos(h)
    ang = 2 * np.arctan2(yP, xP)
    return 2 * s + R * ang


def vgroove_Dh(delta, R=2.0e-3, gamma=math.radians(90)):
    P = vgroove_perimeter(delta, R, gamma)
    return 4 * vgroove_area(delta, R, gamma) / np.maximum(P, 1e-15)


def cone_annulus_area(z, Rs, alpha):
    """Agulha CÔNICA (semi-ângulo alpha) numa sede de raio Rs, recuada z da posição fechada.
    Área mínima = superfície de cone truncado (frustum) normal à parede: A = pi s (2Rs - s cos a), s = z sin a.
    [CALC]  -> A(z) é QUADRÁTICA (côncava) em z: a dose NÃO é linear com agulha cônica."""
    s = np.asarray(z, float) * math.sin(alpha)
    return math.pi * s * (2 * Rs - s * math.cos(alpha))


def paraboloid_profile(z, Rs, A_max, stroke):
    """Agulha anular de área linear: pi (Rs^2 - r^2) = A_max z/stroke  =>  r(z) = sqrt(Rs^2 - a z).
    (paraboloide de revolução).  [CALC]  Válido p/ agulha esbelta (área no plano da sede)."""
    return np.sqrt(np.maximum(Rs**2 - A_max * np.asarray(z, float) / (math.pi * stroke), 0))


# =============================================================================
# 5. Dosador: keg + venturi + agulha ranhurada
# =============================================================================
@dataclass(frozen=True)
class DoserDesign:
    # zona-sabonete
    Q_ref_Lmin: float = 7.0       # torso, 1 pessoa (vazao REGULADA do ramo; scenarios.Params.Q_branch('torso'))
    T_ref: float = 38.0           # água da zona
    T_add_ref: float = 25.0       # aditivo dentro do keg (ambiente do banheiro)
    dP_ref: float = 10e3          # diferencial do venturi em Q_ref [Pa]
    # aditivo
    phi: float = 0.20             # 1 parte de sabonete + 4 de água
    c_max_ppm: float = 2000.0     # dose máxima (alavanca a fundo) em Q_ref
    # agulha
    R_pin: float = 2.0e-3         # pino Ø4 h5 (inox 316)
    gamma: float = math.radians(90)
    land: float = 0.10e-3         # espessura da aresta (lâmina de sede 0,10 mm)
    cd_inf: float = 0.61
    B0: float = 20.0
    stroke: float = 6.0e-3        # curso útil da ranhura
    # alavanca / came
    theta_off: float = 0.0        # graus, batente OFF
    theta_0: float = 8.0          # início da dose (pré-curso: obturador sai da face)
    theta_max: float = 60.0       # dose máxima
    theta_flush: float = -25.0    # empurrar p/ trás: FLUSH (momentâneo)
    # perdas parasitas
    p_crack: float = 2 * 55.0     # 2 retenções de esfera PTFE por gravidade [CALC]
    line_L: float = 0.25          # tubo bolsa->agulha->injeção
    line_d: float = 4.0e-3
    prod: Product = field(default_factory=Product)

    @property
    def Q_ref(self):
        return self.Q_ref_Lmin * LMIN

    @property
    def venturi(self):
        return Venturi.design(self.Q_ref, self.dP_ref, self.T_ref)

    @property
    def q_max_ref(self):
        """Vazão de aditivo diluído p/ c_max em Q_ref [m3/s]:  c = phi q/(Q+q)."""
        c = self.c_max_ppm * 1e-6
        return c * self.Q_ref / (self.phi - c)

    def k_cam(self):
        return self.stroke / (self.theta_max - self.theta_0)

    def z_of_theta(self, theta):
        """Came arquimediano: z = k (theta - theta0) p/ theta>=theta0; <0 = pré-curso."""
        return self.k_cam() * (np.asarray(theta, float) - self.theta_0)


class GroovedNeedleDoser:
    """Modelo completo + projeto do perfil da ranhura."""

    def __init__(self, d: DoserDesign = DoserDesign(), n_profile: int = 400):
        self.d = d
        self.v = d.venturi
        self._design_profile(n_profile)

    # ---- fluxo pela agulha para uma área/Dh dados
    def _q_orifice(self, A, Dh, dP, T_add):
        d = self.d
        rho_a = rho_additive(d.phi, T_add, d.prod)
        mu_a = mu_additive(d.phi, T_add, d.prod)
        if dP <= 0 or A <= 0:
            return 0.0
        V = math.sqrt(2 * dP / rho_a)
        Re = Dh * V * rho_a / mu_a
        Cd = float(cd_orifice(Re, d.land / max(Dh, 1e-12), d.cd_inf, d.B0))
        return Cd * A * V

    def _line_dp(self, q, T_add):
        d = self.d
        mu_a = mu_additive(d.phi, T_add, d.prod)
        return 128 * mu_a * d.line_L * q / (math.pi * d.line_d**4)

    # ---- projeto: profundidade delta(z) que torna q linear em theta em Q_ref
    def _design_profile(self, n):
        d = self.d
        dP = self.v.dp(d.Q_ref, d.T_ref) - d.p_crack
        z = np.linspace(0, d.stroke, n)
        q_t = d.q_max_ref * z / d.stroke
        delta = np.zeros(n)
        dmax = 0.95 * d.R_pin
        for i in range(1, n):
            dPe = dP - self._line_dp(q_t[i], d.T_add_ref)

            def f(dl):
                return self._q_orifice(vgroove_area(dl, d.R_pin, d.gamma),
                                       vgroove_Dh(dl, d.R_pin, d.gamma), dPe, d.T_add_ref) - q_t[i]
            delta[i] = brentq(f, 1e-9, dmax)
        self.z_prof, self.delta_prof = z, delta

    def delta_of_z(self, z):
        return np.interp(z, self.z_prof, self.delta_prof, left=0.0, right=self.delta_prof[-1])

    # ---- operação
    def q(self, theta, Q, T=None, T_add=None, phi=None):
        """Vazão de aditivo [m3/s] para ângulo theta [graus], vazão da zona Q [m3/s]."""
        d = self.d if phi is None else replace(self.d, phi=phi)
        T = self.d.T_ref if T is None else T
        T_add = self.d.T_add_ref if T_add is None else T_add
        if theta < d.theta_0 and theta >= d.theta_off:
            return 0.0                                # OFF / pré-curso (obturador vedando)
        z = d.stroke if theta < d.theta_off else float(d.z_of_theta(min(theta, d.theta_max)))
        dl = float(self.delta_of_z(z))
        A, Dh = vgroove_area(dl, d.R_pin, d.gamma), vgroove_Dh(dl, d.R_pin, d.gamma)
        dP = float(self.v.dp(Q, T)) - d.p_crack
        if dP <= 0:
            return 0.0
        saved = self.d
        self.d = d
        try:
            g = lambda qq: self._q_orifice(A, Dh, dP - self._line_dp(qq, T_add), T_add) - qq
            hi = self._q_orifice(A, Dh, dP, T_add)
            out = brentq(g, 0.0, hi + 1e-15) if hi > 0 else 0.0
        finally:
            self.d = saved
        return out

    def c_ppm(self, theta, Q, T=None, T_add=None, phi=None):
        ph = self.d.phi if phi is None else phi
        q = self.q(theta, Q, T, T_add, phi)
        return 1e6 * ph * q / (Q + q)

    def c_ppm_Lmin(self, theta, Q_Lmin, **kw):
        return self.c_ppm(theta, Q_Lmin * LMIN, **kw)

    def Re_needle(self, theta, Q, T_add=None):
        d = self.d
        T_add = d.T_add_ref if T_add is None else T_add
        z = float(d.z_of_theta(min(max(theta, d.theta_0), d.theta_max)))
        Dh = float(vgroove_Dh(max(float(self.delta_of_z(z)), 1e-9), d.R_pin, d.gamma))
        dP = float(self.v.dp(Q, d.T_ref))
        rho_a, mu_a = rho_additive(d.phi, T_add, d.prod), mu_additive(d.phi, T_add, d.prod)
        return Dh * math.sqrt(2 * dP * rho_a) / mu_a

    def proportional_envelope(self, thetas, Q_Lmins, tol=0.10, **kw):
        """Matriz booleana |c(theta,Q)/c_lin(theta) - 1| <= tol, com c_lin a reta ideal
        definida em Q_ref.  [CALC]"""
        d = self.d
        M = np.zeros((len(thetas), len(Q_Lmins)), bool)
        for i, th in enumerate(thetas):
            c_lin = d.c_max_ppm * (th - d.theta_0) / (d.theta_max - d.theta_0)
            for j, Ql in enumerate(Q_Lmins):
                M[i, j] = abs(self.c_ppm_Lmin(th, Ql, **kw) / c_lin - 1) <= tol
        return M


# =============================================================================
# 6. Comparação de arquiteturas  [CALC]
# =============================================================================
def venturi_suction_dp(Q, K_n, venturi: Venturi, h_res=0.0, rho_a=1003.0, T=38.0):
    """Arquitetura (a): venturi na linha com reservatório ABERTO (atm).  Pressão disponível
    para succionar = p_atm + rho_a g h_res - p_garganta, com p_jusante = K_n Q^2 (bicos) e
    p_garganta = p_jus - (1-loss) dP_v.  =>  dp_s = rho g h + [(1-loss) c_v - K_n] Q^2."""
    return rho_a * G * h_res + (1 - venturi.loss_frac) * venturi.dp(Q, T) - K_n * np.asarray(Q)**2


def venturi_condition_number(K_n, venturi: Venturi, Q, T=38.0):
    """|d ln dp_s / d ln K_n| = K_n Q^2 / [(1-loss) dP_v - K_n Q^2] (h_res = 0).  Mede quanto um
    entupimento relativo dos bicos (dK/K) amplifica o erro relativo de sucção.  [CALC]"""
    a = (1 - venturi.loss_frac) * venturi.dp(Q, T)
    b = K_n * Q**2
    return b / (a - b)


def capillary_q(dP, d, L, mu):
    """Hagen-Poiseuille: q = pi d^4 dP/(128 mu L).  q ∝ dP ∝ Q^2 e ∝ 1/mu(T)."""
    return math.pi * d**4 * dP / (128 * mu * L)


def capillary_proportionality_exponent():
    """Se dP ∝ Q^2 e q ∝ dP  =>  q ∝ Q^2:  c ∝ q/Q ∝ Q  (dose DOBRA quando a vazão dobra)."""
    return 2.0


def hydraulic_doser_check(r_needed, Q_Lmin, models=None):
    """(c) Dosador hidráulico de pistão: faixas de catálogo do relatório 02 [FONTE]."""
    models = models or {
        "MixRite 1 (Tefen)": dict(r=(0.001, 0.01), Q=(20 / 60, 1000 / 60), p_min=0.2e5),
        "MixRite 2.5": dict(r=(0.002, 0.02), Q=(10 / 60, 2500 / 60), p_min=0.2e5),
        "Dosatron D3 (faixa da família)": dict(r=(0.0007, 0.10), Q=(10 / 60, 2500 / 60), p_min=0.3e5),
    }
    out = {}
    for k, m in models.items():
        out[k] = dict(ratio_ok=m["r"][0] <= r_needed <= m["r"][1],
                      flow_ok=m["Q"][0] <= Q_Lmin <= m["Q"][1], p_min_bar=m["p_min"] / 1e5)
    return out


def ball_check_crack(d_ball=4e-3, d_seat=3e-3, rho_ball=2200.0, rho_f=1000.0):
    """Pressão de abertura de retenção de esfera por gravidade (vertical, sem mola). [CALC]"""
    W = (rho_ball - rho_f) * G * math.pi * d_ball**3 / 6
    return W / (math.pi * d_seat**2 / 4)


# =============================================================================
# 7. Purga (flush) pós-sabonete e enxágue pós-CIP  [CALC]
# =============================================================================
def friction_factor(Re):
    Re = max(Re, 1.0)
    return 64 / Re if Re < 2300 else 0.316 * Re**-0.25


def dispersion_coeff(U, d, nu, Dm=7e-10):
    """Coeficiente de dispersão axial.  Turbulento: Taylor (1954) D = 10.1 a u*,
    u* = U sqrt(f/8).  Laminar: Taylor-Aris D = Dm + a^2 U^2/(48 Dm)."""
    a = d / 2
    Re = U * d / nu
    if Re > 2300:
        return 10.1 * a * U * math.sqrt(friction_factor(Re) / 8)
    return Dm + a * a * U * U / (48 * Dm)


def plug_dispersion_flush_volume(c0, c_target, L, d, Q, nu, Dm=7e-10):
    """Volume que passa até c_saida <= c_target num tubo inicialmente a c0, alimentado com
    água limpa (degrau):  c/c0 = 1/2 erfc((U t - L)/(2 sqrt(D t))).  [CALC]"""
    A = math.pi * d * d / 4
    U = Q / A
    D = dispersion_coeff(U, d, nu, Dm)
    eta = float(erfcinv(2 * c_target / c0))
    # U t - L = 2 eta sqrt(D t)  -> quadrática em sqrt(t)
    a_, b_, c_ = U, -2 * eta * math.sqrt(D), -L
    st = (-b_ + math.sqrt(b_ * b_ - 4 * a_ * c_)) / (2 * a_)
    return Q * st * st, D


def manifold_washout_factor(N):
    """Limite CONTINUO (saida distribuida uniforme, Q(x) = Q(1 - x/L)):
    t(x) = -(V/Q) ln(1 - x/L); ultimo bico em x = L(1 - 1/(2N))  =>  V_flush/V = ln(2N). [CALC]
    Aproximacao de `manifold_plug_factor` (exato para bicos pontuais)."""
    return math.log(2 * N)


def manifold_plug_factor(N):
    """Coletor alimentado na ponta com N bicos PONTUAIS de mesma vazao, espacamento D e o 1o bico
    a D/2 da entrada: o trecho j (entre os bicos j e j+1) leva Q(N-j)/N, logo a frente de agua limpa
    chega ao ultimo bico em
        t = (A/Q)[D/2 + sum_{j=1}^{N-1} D N/(N-j)] = (V/Q)[1/(2N) + H_{N-1}],  H_n = sum_{k=1}^n 1/k.
    Para N -> oo: H_{N-1} + 1/(2N) -> ln N + gamma, enquanto ln 2N = ln N + ln 2 (a versao continua
    superestima em ln2 - gamma = 0,116 V/Q). [CALC]"""
    return 1.0 / (2 * N) + sum(1.0 / k for k in range(1, N))


def dead_volume_washout(c0, c_target, V_dead, Q_exchange):
    """Bolsão morto bem misturado trocando Q_ex com o escoamento: c = c0 exp(-Q_ex t/V)."""
    return V_dead / Q_exchange * math.log(c0 / c_target)


def stub_washout_time(c0, c_target, L_stub, U_last, kappa=0.03):
    """Trecho cego de comprimento L_stub depois do ULTIMO bico de um coletor (sem vazao liquida).
    Modelo [HIPÓTESE H-PURGA-2]: bolsao bem misturado trocando Q_ex = kappa U A com o escoamento que
    entra no ultimo furo; a concentracao no jato desse bico e kappa c_bolsao, logo o criterio
    c_jato <= c_target da  t = (L_stub/(kappa U)) ln(kappa c0/c_target)  (0 se kappa c0 <= c_target).
    So vale para trecho curto (L_stub <~ 1 DI, uma celula de recirculacao). Para trecho longo a troca
    e difusiva: ver `stub_diffusion_time`."""
    if L_stub <= 0 or kappa * c0 <= c_target:
        return 0.0
    return L_stub / (kappa * U_last) * math.log(kappa * c0 / c_target)


def stub_diffusion_time(c0, c_target, L_stub, Dm=7e-10):
    """Trecho cego longo, so difusao molecular (ponta fechada, fronteira aberta em c = 0): modo lento
    c(L,t) ~ (4/pi) c0 exp(-pi^2 Dm t / (4 L^2)) => t = 4 L^2 ln(4 c0/(pi c_target)) / (pi^2 Dm). [CALC]"""
    return 4 * L_stub**2 * math.log(4 * c0 / (math.pi * c_target)) / (math.pi**2 * Dm)


@dataclass(frozen=True)
class ZoneLine:
    """Linha IDEALIZADA de uma zona-sabonete (referencia para testes e comparacao): mixer + alimentacao
    em serie + coletor uniforme de N bicos alimentado na ponta + trecho cego. O numero PUBLICADO da purga
    vem da geometria real (`scenarios.torso_purge`)."""
    L_mixer: float = 0.10; d_mixer: float = 12e-3
    L_feed: float = 1.0;   d_feed: float = 12e-3
    L_manifold: float = 1.8; d_manifold: float = 10e-3
    N_nozzles: int = 7
    V_pocket: float = 0.5e-6        # bolsão da injeção (0,5 mL)
    eps_exchange: float = 0.05      # fração de Q que renova o bolsão [HIPÓTESE]
    film_um: float = 30.0           # filme residual após drenagem por gravidade [HIPÓTESE]
    L_stub: float = 5e-3            # trecho cego apos o ultimo bico (tampao rente) [especificacao]
    kappa: float = 0.03             # troca do trecho cego [HIPÓTESE H-PURGA-2]

    def volumes(self):
        v = lambda L, d: L * math.pi * d * d / 4
        return dict(mixer=v(self.L_mixer, self.d_mixer), feed=v(self.L_feed, self.d_feed),
                    manifold=v(self.L_manifold, self.d_manifold))

    def wetted_area(self):
        return math.pi * (self.L_mixer * self.d_mixer + self.L_feed * self.d_feed
                          + self.L_manifold * self.d_manifold)


def path_flush_time(segments, c0, c_target, nu, Dm=7e-10):
    """Caminho de trechos em serie [(L, d, Q)] com vazoes que podem cair (coletor): tempo ate
    c <= c_target na saida do caminho. t_pistao = sum A L/Q; s_t^2 = sum 2 D L/U^3 (Taylor por trecho);
    t = t_pistao + sqrt(2) eta s_t, eta = erfcinv(2 c_target/c0). Para um tubo uniforme coincide com
    `plug_dispersion_flush_volume` ate O(Pe^-1/2). [CALC]"""
    eta = float(erfcinv(2 * c_target / c0))
    t, s2, t_lam = 0.0, 0.0, 0.0
    for L, d, Q in segments:
        A = math.pi * d * d / 4
        U = Q / A
        t += A * L / Q
        if U * d / nu < 2300:
            t_lam += laminar_segment_extra(A * L / Q, c0, c_target)
        else:
            s2 += 2 * dispersion_coeff(U, d, nu, Dm) * L / U**3
    return front_time(t, s2, eta) + t_lam, t, math.sqrt(s2)


def front_time(t_p, s2_p, eta):
    """Tempo da cauda c/c0 = c*/c0 dado o tempo pistonado t_p e a variancia s2_p do tempo de chegada
    avaliada em t_p. A variancia cresce ~ t (difusao): s2(t) = s2_p t/t_p, e t - t_p = sqrt(2) eta s(t)
    da a quadratica em sqrt(t): s^2 - a s - t_p = 0, a = sqrt(2) eta s_p/sqrt(t_p). Para um tubo
    uniforme coincide EXATAMENTE com a solucao erfc (U t - L = 2 eta sqrt(D t)). [CALC]"""
    if s2_p <= 0 or t_p <= 0:
        return t_p
    a = math.sqrt(2) * eta * math.sqrt(s2_p / t_p)
    r = 0.5 * (a + math.sqrt(a * a + 4 * t_p))
    return r * r


def laminar_segment_extra(t_m, c0, c_target):
    """Trecho LAMINAR (Re < 2300) em tempos curtos: Taylor-Aris nao vale (exige t >> a^2/D_m, horas).
    Cota conservadora por conveccao pura no perfil de Poiseuille: c_mistura/c0 = (t_m/(2t))^2 para
    t >= t_m/2, logo t = (t_m/2) sqrt(c0/c*); devolve o EXCESSO sobre o pistao t_m [HIPÓTESE H-PURGA-3:
    ignora a difusao radial e a mistura nas derivacoes dos bicos, ambas favoraveis]."""
    return max(0.0, 0.5 * t_m * math.sqrt(c0 / c_target) - t_m)


def flush_plan(c0_ppm, c_target_ppm, Q_Lmin, line: ZoneLine = ZoneLine(), T=38.0):
    """Volume e tempo de água limpa para levar a linha IDEALIZADA de c0 a c_target (ppm), pelo caminho
    injecao -> mixer -> alimentacao -> coletor (bicos pontuais) -> ultimo bico, com dispersao de Taylor
    por trecho (`path_flush_time`), + trecho cego apos o ultimo bico + bolsao da injecao. [CALC]
    (Corrige a versao anterior, que dividia Q por 2 e multiplicava o volume por 2, contando duas vezes a
    queda de vazao que o fator do coletor ja contem.)"""
    Q = Q_Lmin * LMIN
    nu = float(mu_w(T) / rho_w(T))
    vol = line.volumes()
    N = line.N_nozzles
    dl = line.L_manifold / N
    feed = [(line.L_mixer, line.d_mixer, Q), (line.L_feed, line.d_feed, Q)]
    man = [(dl / 2, line.d_manifold, Q)] + [(dl, line.d_manifold, Q * (N - j) / N) for j in range(1, N)]
    t1, tp1, _ = path_flush_time(feed, c0_ppm, c_target_ppm, nu)
    t12, tp12, s12 = path_flush_time(feed + man, c0_ppm, c_target_ppm, nu)
    U_last = (Q / N) / (math.pi * line.d_manifold**2 / 4)
    t_stub = stub_washout_time(c0_ppm, c_target_ppm, line.L_stub, U_last, line.kappa)
    t3 = dead_volume_washout(c0_ppm, c_target_ppm, line.V_pocket, line.eps_exchange * Q)
    t = t12 + t_stub + t3
    return dict(V_total_L=Q * t * 1e3, t_s=t, V_feed_L=Q * t1 * 1e3, V_manifold_L=Q * (t12 - t1) * 1e3,
                V_stub_L=Q * t_stub * 1e3, V_pocket_L=Q * t3 * 1e3, V_plug_L=Q * tp12 * 1e3,
                V_line_L=sum(vol.values()) * 1e3)


def drain_down_residual(c_ppm, line: ZoneLine = ZoneLine(), first_flush_L=0.3):
    """Após fechar o chuveiro com o quebra-vácuo, a zona drena; sobra um filme h.
    Massa de produto retida e ppm médio nos primeiros 'first_flush_L' do banho seguinte. [CALC]"""
    V_film = line.wetted_area() * line.film_um * 1e-6         # m3
    V_prod = V_film * c_ppm * 1e-6
    return dict(V_film_mL=V_film * 1e6, V_prod_uL=V_prod * 1e9,
                c_first_ppm=V_prod / (first_flush_L * 1e-3) * 1e6)


# =============================================================================
# 8. CIP com ácido cítrico  [CALC]
# =============================================================================
CITRIC_M = 192.12                      # g/mol (anidro)
CITRIC_PKA = (3.13, 4.76, 6.40)        # 25 C [HIPÓTESE: valores de manual, conferir]


def _citric_alphas(h):
    Ka = [10**-p for p in CITRIC_PKA]
    D = h**3 + Ka[0] * h**2 + Ka[0] * Ka[1] * h + Ka[0] * Ka[1] * Ka[2]
    return Ka[0] * h**2 / D, Ka[0] * Ka[1] * h / D, Ka[0] * Ka[1] * Ka[2] / D


def citric_pH(c_gL, alk_mgL_CaCO3=0.0, pH0=7.2):
    """pH de ácido cítrico c [g/L] dissolvido em água com alcalinidade de BICARBONATO
    (mg/L como CaCO3) e pH inicial pH0 (sistema carbonato fechado, 25 C).
    Balanço de carga: [H+] + [Na+] = [OH-] + [HCO3-] + 2[CO3--] + sum_i i [Cit_i].  [CALC]"""
    C = c_gL / CITRIC_M
    K1, K2 = 10**-6.35, 10**-10.33
    Alk = alk_mgL_CaCO3 / 50.0e3
    h0 = 10**-pH0
    CT = (Alk - 1e-14 / h0 + h0) / ((K1 * h0 + 2 * K1 * K2) / (h0 * h0 + K1 * h0 + K1 * K2)) if Alk > 0 else 0.0
    Na = Alk                                     # cátion conservativo que equilibra a alcalinidade

    def f(pH):
        h = 10**-pH
        a1, a2, a3 = _citric_alphas(h)
        carb = CT * (K1 * h + 2 * K1 * K2) / (h * h + K1 * h + K1 * K2)
        return h + Na - 1e-14 / h - carb - C * (a1 + 2 * a2 + 3 * a3)
    return brentq(f, 0.0, 14.0)


def citric_capacity_caco3(m_citric_g):
    """3 CaCO3 + 2 H3Cit -> Ca3Cit2 + 3 CO2 + 3 H2O:  m_CaCO3 = m_cit * 3*100.09/(2*192.12)."""
    return m_citric_g * 3 * 100.09 / (2 * CITRIC_M)


def scale_dissolution_rate_um_min(c_gL, k_m=1e-4, nH=2.0):
    """Limite de transporte (difusão do ácido não dissociado + H+ até a parede):
    fluxo = k_m * C * nH (mol H+/m2 s); CaCO3 consome 2 H+.  Recuo da camada [um/min].
    k_m ~ 1e-4 m/s em tubo turbulento [HIPÓTESE].  Cota SUPERIOR (reação de superfície
    e camada de citrato de Ca podem limitar)."""
    C = c_gL / CITRIC_M * 1e3          # mol/m3
    flux = k_m * C * nH / 2            # mol CaCO3 / m2 s
    return flux * 0.10009 / 2710 * 1e6 * 60


@dataclass(frozen=True)
class CIPPlan:
    """CIP por UNIDADE DE SERVICO DESCONECTADA da rede potavel (decisao C3): solucao pronta a 0,5 %
    num balde, bomba de servico portatil, um ramo por vez pelo CARRETEL DE CIP do ramo (o carretel
    precisa ser retirado para o engate da mangueira entrar). Vazoes por ramo: `scenarios` (nominais)."""
    zone_flows_Lmin: tuple = (7.5, 4.0, 7.0, 11.0, 3.0)   # teto, ombros, torso, pernas, diagonais (1p; ver scenarios)
    c_acid_gL: float = 5.0          # 0,5 % m/v
    t_contact_min: float = 2.0      # por ramo, escoamento contínuo
    T_C: float = 30.0               # solucao preparada morna no balde (<= 40 C pelo latao DZR)
    rinse_target_mgL: float = 1.0
    bucket_margin: float = 1.25     # balde >= 1,25 x o maior volume por ramo [HIPÓTESE]

    def run(self, line: ZoneLine = ZoneLine()):
        Qs = np.array(self.zone_flows_Lmin)
        V_acid = float(np.sum(Qs * self.t_contact_min))           # L
        m_acid = V_acid * self.c_acid_gL                            # g
        rinse = [flush_plan(self.c_acid_gL * 1e3, self.rinse_target_mgL, q, line, self.T_C)
                 for q in Qs]
        return dict(V_solution_L=V_acid, m_citric_g=m_acid, V_bucket_L=float(Qs.max() * self.t_contact_min * self.bucket_margin),
                    m_citric_per_bucket_g=float(Qs.max() * self.t_contact_min * self.bucket_margin * self.c_acid_gL),
                    pH=citric_pH(self.c_acid_gL),
                    pH_tap=citric_pH(0.0, alk_mgL_CaCO3=20.0),
                    pH_rinse_target=citric_pH(self.rinse_target_mgL / 1e3, alk_mgL_CaCO3=20.0),
                    removal_um=scale_dissolution_rate_um_min(self.c_acid_gL) * self.t_contact_min,
                    CaCO3_capacity_g=citric_capacity_caco3(m_acid),
                    rinse_V_L=[r["V_total_L"] for r in rinse],
                    rinse_V_total_L=float(sum(r["V_total_L"] for r in rinse)))


# =============================================================================
# 9. Forças: obturador OFF, came, trava hidráulica  [CALC]
# =============================================================================
def poppet_seal_force(p_up_max=4e5, d_seal=5e-3, F_oring_per_mm=0.5, preload_margin=1.5):
    """Obturador a MONTANTE da sede (câmara do aditivo): dP empurra-o CONTRA a sede
    (vedação assistida por pressão).  A mola só precisa vencer a compressão do O-ring de
    face quando dP = 0 (caso crítico).  F_mola >= margem * F_oring."""
    F_oring = F_oring_per_mm * math.pi * d_seal * 1e3
    return dict(F_spring_min_N=preload_margin * F_oring, F_pressure_assist_N=p_up_max * math.pi * d_seal**2 / 4)


def latch_piston_force(p_min=0.1e5, d_piston=16e-3):
    """Pistão da trava (lingueta da catraca) mantido pela pressão de montante. [CALC]"""
    return p_min * math.pi * d_piston**2 / 4


def lever_torque(F_spring=6.0, F_stem_seal=3.0, dP_stem=4e5, d_stem=4e-3, r_cam=12e-3):
    F = F_spring + F_stem_seal + dP_stem * math.pi * d_stem**2 / 4
    return F * r_cam


# =============================================================================
# 10. Aditivo de descloração: ANALISE apenas (o Modulo T foi REMOVIDO na revisao C3)  [CALC]
# =============================================================================
def ascorbate_dose(Cl_mgL=1.5, ratio_g_per_g=2.8, overdose=2.0, stock_gL=5.0):
    """Ascorbato de sódio: ~2,8 g por g de cloro [FONTE USDA FS]; com sobredose de 2x
    (excesso inócuo) a precisão da proporcionalidade é irrelevante."""
    c_mgL = Cl_mgL * ratio_g_per_g * overdose
    r = c_mgL / (stock_gL * 1e3)
    return dict(c_mgL=c_mgL, ratio=r)


# =============================================================================
# 11. Tabela de compatibilidade química (molhados)
# =============================================================================
# Escala: A excelente, B bom (efeito leve), C restrito (tempo/T limitados), D evitar.
COMPAT = {
    #                 sabonete dil.  sabonete conc.  cítrico 0,5%  cítrico 40%  ascorbato  água clorada 40C  terpenos (fragrância)
    "latão DZR CW602N": ("A", "B", "C", "D", "B", "A", "A"),
    "inox 316L":        ("A", "A", "A", "A", "A", "A", "A"),
    "PPR":              ("A", "A", "A", "A", "A", "A", "C"),
    "PP/HDPE":          ("A", "B", "A", "A", "A", "A", "C"),
    "EPDM":             ("A", "B", "A", "A", "A", "A", "D"),
    "FKM/Viton":        ("A", "A", "A", "A", "A", "B", "A"),
    "silicone VMQ":     ("A", "B", "A", "B", "A", "A", "C"),
    "POM (acetal)":     ("A", "A", "D", "D", "C", "C", "B"),
    "PTFE":             ("A", "A", "A", "A", "A", "A", "A"),
    "LLDPE/EVA (bolsa)": ("A", "B", "A", "A", "A", "A", "C"),
}
COMPAT_COLS = ("sabonete diluído", "sabonete concentrado", "cítrico 0,5 %", "cítrico 40 %",
               "ascorbato", "água clorada 40 °C", "terpenos")


if __name__ == "__main__":  # resumo numérico
    D = GroovedNeedleDoser()
    d = D.d
    print("venturi dt = %.2f mm, beta=%.3f, dP_ref=%.1f kPa, perda perm=%.2f kPa"
          % (D.v.dt * 1e3, D.v.beta, D.v.dp(d.Q_ref) / 1e3, D.v.dp_perm(d.Q_ref) / 1e3))
    print("q_max = %.1f mL/min; delta_max = %.3f mm" % (lmin(d.q_max_ref) * 1e3, D.delta_prof[-1] * 1e3))
    for Ql in (3, 5, 7, 10, 14, 20):
        print(Ql, ["%.0f" % D.c_ppm_Lmin(th, Ql) for th in (10, 20, 34, 47, 60)])
    print(flush_plan(2000, 1, 7))
    print(CIPPlan().run())


# =============================================================================
# 12. Faixa válida de operação e especificação do produto  [CALC]
# =============================================================================
def detents(d: DoserDesign = DoserDesign(), step=5.0):
    """Posições da catraca: theta0+step, ..., até theta_max (inclusive)."""
    th = list(np.arange(d.theta_0 + step, d.theta_max + 1e-9, step))
    if th[-1] < d.theta_max:
        th.append(d.theta_max)
    return [float(t) for t in th]


def dose_error(D: GroovedNeedleDoser, theta, Q_Lmin, **kw):
    d = D.d
    c_lin = d.c_max_ppm * (theta - d.theta_0) / (d.theta_max - d.theta_0)
    return D.c_ppm_Lmin(theta, Q_Lmin, **kw) / c_lin - 1


def valid_flow_range(D: GroovedNeedleDoser, theta_min, tol=0.06, Q_lo=1.0, Q_hi=30.0, n=300, **kw):
    """Maior intervalo [Q_min, Q_max] contendo Q_ref em que |erro| <= tol para TODOS os
    detentes theta >= theta_min.  [CALC]"""
    Qs = np.linspace(Q_lo, Q_hi, n)
    ths = [t for t in detents(D.d) if t >= theta_min - 1e-9]
    ok = np.array([max(abs(dose_error(D, t, q, **kw)) for t in ths) <= tol for q in Qs])
    i0 = int(np.argmin(abs(Qs - D.d.Q_ref_Lmin)))
    if not ok[i0]:
        return None
    a = i0
    while a > 0 and ok[a - 1]:
        a -= 1
    b = i0
    while b < n - 1 and ok[b + 1]:
        b += 1
    return float(Qs[a]), float(Qs[b])


def mu_dilute_max(D: GroovedNeedleDoser, theta_min, tol=0.06, Q_range=(4.0, 10.0)):
    """Maior viscosidade do aditivo diluído (a 25 C) que mantém |erro| <= tol nos detentes
    theta >= theta_min, em Q_range, SEM regerar o perfil (perfil de fábrica).  [CALC]"""
    d = D.d
    base = mu_additive(d.phi, d.T_add_ref, d.prod)
    ths = [t for t in detents(d) if t >= theta_min - 1e-9]

    def err(pf):
        D2 = GroovedNeedleDoser.__new__(GroovedNeedleDoser)
        D2.__dict__.update(D.__dict__)
        D2.d = replace(d, prod=replace(d.prod, polymer_factor=pf))
        return max(abs(dose_error(D2, t, q)) for t in ths for q in Q_range) - tol
    pf0 = d.prod.polymer_factor
    if err(pf0) > 0:
        return base
    hi = pf0
    while err(hi) <= 0 and hi < 200:
        hi *= 1.5
    pf = brentq(err, pf0, hi, xtol=1e-3)
    return mu_additive(d.phi, d.T_add_ref, replace(d.prod, polymer_factor=pf))


def zone_pressure_from_flow(Q_Lmin, Q_ref_Lmin=7.0, p_ref=1.0e5):
    """Bicos = orifícios: p = p_ref (Q/Q_ref)^2.  O default p_ref = 1 bar a Q_ref é a hipótese
    ORIGINAL (legado, usada nos testes da lei). O valor real vem de `scenarios.design()['torso']`
    (pressao media nos bicos do torso na vazao regulada); passe-o em p_ref."""
    return p_ref * (Q_Lmin / Q_ref_Lmin) ** 2


def zone_dose_envelope(D: GroovedNeedleDoser, theta_min=13.0, tol=0.06, p_nozzle_ref_Pa=1.0e5,
                       p_hi_Pa=2.0e5, Q_lo=1.0, Q_hi=30.0, n=300):
    """Faixa de vazao da zona-sabonete em que a dose vale [CALC]. Dois limites:
      (i)  erro de dose <= tol em todos os detentes theta >= theta_min (valid_flow_range):
           fixa o limite INFERIOR de vazao (e, nesta agulha, o superior fica acima de 30 L/min);
      (ii) pressao nos bicos <= p_hi (2 bar evita a quebra secundaria das gotas, memoria
           sec. 2.3), com p = p_nozzle_ref a Q_ref (bicos = orificios, p ~ Q^2): fixa o SUPERIOR.
    A pressao minima nos bicos NAO e um criterio independente: e a pressao que corresponde a Q_min
    (p_at_qlo). `p_nozzle_ref_Pa` deve vir de scenarios.design()['torso'] (pressao real nos bicos
    na vazao regulada). Com o legado de 1 bar a 7 L/min reproduz a faixa antiga (3,1-9,9 L/min)."""
    d = D.d
    r = valid_flow_range(D, theta_min, tol, Q_lo=Q_lo, Q_hi=Q_hi, n=n)
    q_dose = r if r is not None else (float("nan"), float("nan"))
    q_p_hi = d.Q_ref_Lmin * math.sqrt(p_hi_Pa / p_nozzle_ref_Pa)
    lo, hi = q_dose[0], min(q_dose[1], q_p_hi)
    p_of = lambda q: p_nozzle_ref_Pa * (q / d.Q_ref_Lmin) ** 2
    return dict(q_dose=q_dose, q_pressure_hi=q_p_hi, q_valid=(lo, hi) if lo < hi else None,
                limited_by_hi="pressao" if q_p_hi < q_dose[1] else "dose",
                p_at_qlo_Pa=p_of(lo), p_at_qhi_Pa=p_of(hi))


def min_passage_inscribed_diameter(D: GroovedNeedleDoser, theta):
    """Diâmetro do maior círculo inscrito na passagem triangular (2A/semiperímetro*2). [CALC]"""
    d = D.d
    z = float(d.z_of_theta(theta))
    dl = float(D.delta_of_z(z))
    A = vgroove_area(dl, d.R_pin, d.gamma)
    P = vgroove_perimeter(dl, d.R_pin, d.gamma)
    return 4 * A / P     # = 2 * inraio (A = r * P/2)

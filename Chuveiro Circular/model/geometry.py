"""
geometry.py -- Geometria paramétrica do chuveiro "espiral -> cilindro" e layout de bicos.

Convenções
----------
* Unidades SI: metros, radianos, L/min. Ângulos polares medidos a partir do eixo +x, sentido
  anti-horário. z = 0 no piso acabado do box.
* A parede é descrita pela sua LINHA MÉDIA (linha neutra, usada para a chapa desenvolvida).
  As faces ficam a +-t/2 na direção normal.
* Variante "spiral": linha média em coordenadas polares com ângulo DESENROLADO
  phi in [theta_s, 2*pi + psi_end]:

      1/r_c(phi) = u(phi) = u0 - Delta * S_k( (phi - 2*pi) / psi_r ),
      u0 = 1/R_c,  Delta = 1/R_c - 1/(R_c + H),   R_c = R + t/2,  H = w + t,

  onde S_k é o "smoothstep" polinomial de Hermite (S_k = 0 para x <= 0, 1 para x >= 1).
  Como u afim em phi é a espiral HIPERBÓLICA r = a/phi, a transição é uma espiral hiperbólica
  "suavizada" (blend C^2 em 1/r). Vantagem: a convexidade kappa > 0 equivale à condição LINEAR
  u'' + u > 0 (equação de Binet), que dá psi_r,min em forma fechada.
  (blend_space="r" usa r = R_c + H S, mantido para comparação.)
  - phi in [theta_s, 2pi]          : arco circular (o cilindro), raio R_c;
  - phi in [2pi, 2pi + psi_r]      : transição espiral (raio cresce de R_c a R_c + H);
  - phi in [2pi + psi_r, 2pi+psi_end]: volta externa concêntrica (parede externa do corredor).
  Com k = 5 a junção é G2 (curvatura contínua); k = 7 dá G3; k = 3 é só G1 (usado em testes).
* Variante "cylinder": círculo completo de raio R_c com vão de porta [0, theta_d] e folha
  curva de correr num trilho externo concêntrico.

Todas as derivações estão em docs/geometria.md.
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace, asdict
from typing import Literal, Sequence

import numpy as np

TAU = 2.0 * np.pi


# ---------------------------------------------------------------------------------------------
# 1. Smoothstep polinomial (interpolação de Hermite com derivadas nulas nas pontas)
# ---------------------------------------------------------------------------------------------
_SMOOTH = {
    # S(u), S'(u), S''(u) em [0,1]. S^(j)(0)=S^(j)(1)=0 para j=1..(k-1)/2.
    3: (lambda u: 3 * u**2 - 2 * u**3,
        lambda u: 6 * u - 6 * u**2,
        lambda u: 6 - 12 * u),
    5: (lambda u: 10 * u**3 - 15 * u**4 + 6 * u**5,
        lambda u: 30 * u**2 - 60 * u**3 + 30 * u**4,
        lambda u: 60 * u - 180 * u**2 + 120 * u**3),
    7: (lambda u: 35 * u**4 - 84 * u**5 + 70 * u**6 - 20 * u**7,
        lambda u: 140 * u**3 - 420 * u**4 + 420 * u**5 - 140 * u**6,
        lambda u: 420 * u**2 - 1680 * u**3 + 2100 * u**4 - 840 * u**5),
}


def smoothstep(u, order: int = 5):
    """Retorna (S, S', S'') do smoothstep de grau `order` (3, 5 ou 7), grampeado fora de [0,1]."""
    if order not in _SMOOTH:
        raise ValueError("order deve ser 3, 5 ou 7")
    u = np.asarray(u, dtype=float)
    s0, s1, s2 = _SMOOTH[order]
    inside = (u > 0) & (u < 1)
    uc = np.clip(u, 0.0, 1.0)
    S = np.where(u >= 1, 1.0, np.where(inside, s0(uc), 0.0))
    dS = np.where(inside, s1(uc), 0.0)
    d2S = np.where(inside, s2(uc), 0.0)
    return S, dS, d2S


def polar_curvature(r, dr, d2r):
    """Curvatura com sinal de r(theta): kappa = (r^2 + 2r'^2 - r r'') / (r^2 + r'^2)^{3/2}."""
    return (r**2 + 2 * dr**2 - r * d2r) / (r**2 + dr**2) ** 1.5


# ---------------------------------------------------------------------------------------------
# 2. Antropometria e modelo do corpo
# ---------------------------------------------------------------------------------------------
# Proporções segmentares de Drillis & Contini (1966), em fração da estatura H.
DC_ACROMION = 0.818
DC_EYE = 0.936
DC_CHEST = 0.720
DC_HIP = 0.530
DC_KNEE = 0.285


@dataclass(frozen=True)
class Anthropometry:
    """Usuário de projeto (default: homem ~P95+, H = 1,90 m).

    shoulder_breadth : largura bideltoide (FAA 2008, P95 masc. = 58,4 cm vestido; usuário: ~50 cm)
    elbow_span       : envergadura de cotovelos abertos lavando a cabeça (~95 cm)
    clearance        : folga livre entre corpo e obstáculo
    """
    stature: float = 1.90
    shoulder_breadth: float = 0.55
    elbow_span: float = 0.95
    chest_depth: float = 0.30
    clearance: float = 0.05

    @property
    def z_acromion(self): return DC_ACROMION * self.stature

    @property
    def z_eye(self): return DC_EYE * self.stature

    @property
    def z_chest(self): return DC_CHEST * self.stature

    @property
    def z_hip(self): return DC_HIP * self.stature

    @property
    def z_knee(self): return DC_KNEE * self.stature

    @property
    def elbow_radius(self):
        """Raio do disco varrido girando com cotovelos abertos (+ folga)."""
        return self.elbow_span / 2 + self.clearance

    @property
    def shoulder_radius(self):
        """Raio do disco varrido girando com braços junto ao corpo (+ folga)."""
        return self.shoulder_breadth / 2 + self.clearance


@dataclass(frozen=True)
class BodyModel:
    """Corpo como 'coluna elíptica' de semi-eixos a(z) (lateral) e b(z) (sagital), linear por partes.

    A tabela é dada para H = 1,90 m e escalada; a largura de ombros e a profundidade de peito vêm
    da antropometria. Braços NÃO são modelados (ver pendências).
    """
    anthro: Anthropometry = Anthropometry()

    def profile(self):
        H = self.anthro.stature
        k = H / 1.90
        sb = self.anthro.shoulder_breadth / 2
        cd = self.anthro.chest_depth / 2
        # (z/H, a [m], b [m])
        tab = np.array([
            (0.000, 0.13 * k, 0.06 * k),
            (0.040, 0.13 * k, 0.06 * k),
            (DC_KNEE, 0.16 * k, 0.07 * k),
            (0.470, 0.19 * k, 0.10 * k),
            (DC_HIP, 0.20 * k, 0.12 * k),
            (0.620, 0.16 * k, 0.11 * k),
            (DC_CHEST, 0.18 * k, cd),
            (0.800, 0.95 * sb, 0.13 * k),
            (DC_ACROMION, sb, 0.12 * k),
            (0.850, 0.10 * k, 0.08 * k),
            (0.870, 0.06 * k, 0.06 * k),
            (0.900, 0.08 * k, 0.10 * k),
            (0.960, 0.08 * k, 0.10 * k),
            (1.000, 0.02 * k, 0.02 * k),
        ])
        return tab[:, 0] * H, tab[:, 1], tab[:, 2]

    def axes(self, z):
        """(a, b, da/dz, db/dz) em z."""
        zt, at, bt = self.profile()
        z = np.asarray(z, float)
        a = np.interp(z, zt, at)
        b = np.interp(z, zt, bt)
        idx = np.clip(np.searchsorted(zt, z, side="right") - 1, 0, len(zt) - 2)
        da = (at[idx + 1] - at[idx]) / (zt[idx + 1] - zt[idx])
        db = (bt[idx + 1] - bt[idx]) / (zt[idx + 1] - zt[idx])
        return a, b, da, db

    def sample_surface(self, n_t: int = 64, n_z: int = 96, seed: int = 0):
        """Amostragem estratificada (t, z) com jitter da superfície lateral.

        X(t,z) = (a cos t, b sin t, z);  N = X_t x X_z = (b cos t, a sin t, -(a b' sin^2 t + a' b cos^2 t)).
        Retorna pontos (M,3), normais unitárias (M,3) e pesos de área (M,) [m^2] em coordenadas locais.
        """
        rng = np.random.default_rng(seed)
        H = self.anthro.stature
        dt, dz = TAU / n_t, H / n_z
        ti, zi = np.meshgrid(np.arange(n_t), np.arange(n_z), indexing="ij")
        t = (ti + rng.random(ti.shape)) * dt
        z = (zi + rng.random(zi.shape)) * dz
        t, z = t.ravel(), z.ravel()
        a, b, da, db = self.axes(z)
        P = np.stack([a * np.cos(t), b * np.sin(t), z], axis=1)
        N = np.stack([b * np.cos(t), a * np.sin(t),
                      -(a * db * np.sin(t) ** 2 + da * b * np.cos(t) ** 2)], axis=1)
        nn = np.linalg.norm(N, axis=1)
        return P, N / nn[:, None], nn * dt * dz

    def area(self, **kw):
        return self.sample_surface(**kw)[2].sum()

    def inside(self, P_local, shrink: float = 0.0):
        """P_local (...,3) está estritamente dentro da coluna (com encolhimento `shrink` em m)?"""
        z = P_local[..., 2]
        a, b, _, _ = self.axes(np.clip(z, 0, self.anthro.stature))
        a = np.maximum(a - shrink, 1e-6)
        b = np.maximum(b - shrink, 1e-6)
        ok = (z > 0) & (z < self.anthro.stature)
        return ok & ((P_local[..., 0] / a) ** 2 + (P_local[..., 1] / b) ** 2 < 1.0)


# ---------------------------------------------------------------------------------------------
# 3. Dimensionamento ergonômico
# ---------------------------------------------------------------------------------------------
def required_radius(anthro: Anthropometry, n_people: int, mode: str = "tranquilo",
                    protrusion: float = 0.03):
    """Raio interno mínimo R_min e afastamento s das estações (centros das pessoas) ao eixo.

    1 pessoa : disco de cotovelos a_e inscrito:                R >= a_e + p,          s = 0
    2 'tranquilo': estações simétricas +-s; cada uma pode abrir os cotovelos (a_e) enquanto a
               outra gira com braços junto ao corpo (a_s):      2s >= a_e + a_s, R >= s + a_e + p
    2 'estrito': ambas com cotovelos abertos ao mesmo tempo:    s = a_e,  R >= 2 a_e + p
    p = saliência dos bicos/acessórios na parede.
    """
    ae, as_ = anthro.elbow_radius, anthro.shoulder_radius
    if n_people == 1:
        return ae + protrusion, 0.0
    if n_people == 2:
        s = (ae + as_) / 2 if mode == "tranquilo" else ae
        return s + ae + protrusion, s
    raise ValueError("n_people deve ser 1 ou 2")


def ceil_to(x, step=0.05):
    return float(np.ceil(x / step - 1e-9) * step)


# ---------------------------------------------------------------------------------------------
# 4. Parâmetros do invólucro
# ---------------------------------------------------------------------------------------------
@dataclass(frozen=True)
class EnclosureParams:
    variant: Literal["spiral", "cylinder"] = "spiral"
    n_people: int = 1
    R: float = 0.60                # raio da FACE INTERNA do cilindro [m]
    t: float = 0.06                # espessura da parede [m]
    wall_height: float = 2.20      # altura da parede [m]
    ceiling_z: float = 2.15        # plano dos bicos do teto [m]
    corridor_width: float = 0.65   # largura livre do corredor (face a face) [m]  (>= 0,60)
    door_width: float = 0.65       # largura livre do vão de entrada (corda na face interna) [m]
    blend_order: int = 5           # 5 -> G2, 7 -> G3
    blend_space: str = "u"         # "u": blend em 1/r (default); "r": blend em r
    min_bend_radius: float = 0.15  # raio mínimo de curvatura fabricável da chapa [m]
    sight_margin: float = np.deg2rad(10.0)   # folga angular sobre o limite de linha de visão
    sight_criterion: str = "strong"          # "strong" (default) ou "disk" (ver sight_limit_angle)
    convex_margin: float = 0.10    # psi_r >= (1+margin) * psi_r,min (convexidade)
    station_offset: float = 0.0    # s: afastamento das estações ao eixo (2 pessoas)
    # porta de correr (variante cylinder)
    door_gap: float = 0.010        # folga radial parede-folha
    door_thickness: float = 0.010  # vidro temperado 10 mm
    door_overlap: float = 0.05     # transpasse de cada lado [m]
    # sobrescrita manual (None = derivado)
    theta_s: float | None = None
    psi_end: float | None = None

    # ---- grandezas derivadas comuns
    @property
    def Rc(self):
        return self.R + self.t / 2

    @property
    def H(self):
        """Incremento radial da linha média: espessura + corredor."""
        return self.corridor_width + self.t

    @property
    def door_angle(self):
        """Ângulo do vão cuja corda na face interna = door_width."""
        return 2 * np.arcsin(min(self.door_width / (2 * self.R), 1.0))


def design(n_people: int, variant: str = "spiral", anthro: Anthropometry = Anthropometry(),
           mode: str = "tranquilo", **overrides) -> EnclosureParams:
    """Parâmetros de projeto default a partir da antropometria (todos sobrescrevíveis)."""
    Rmin, s = required_radius(anthro, n_people, mode)
    corridor = max(0.60, anthro.shoulder_breadth + 2 * anthro.clearance)
    wall_h = ceil_to(max(anthro.stature + 0.30, anthro.z_eye + 0.30), 0.05)
    kw = dict(variant=variant, n_people=n_people, R=ceil_to(Rmin), corridor_width=corridor,
              door_width=corridor, wall_height=wall_h, ceiling_z=wall_h - 0.05, station_offset=s)
    kw.update(overrides)
    return EnclosureParams(**kw)


# ---------------------------------------------------------------------------------------------
# 5. Parede espiral -> cilindro
# ---------------------------------------------------------------------------------------------
class SpiralWall:
    """Linha média r_c(phi), phi in [theta_s, 2pi + psi_end] (ângulo desenrolado)."""

    def __init__(self, p: EnclosureParams):
        if p.variant != "spiral":
            raise ValueError("SpiralWall requer variant='spiral'")
        self.p = p
        self.Rc, self.H, self.k = p.Rc, p.H, p.blend_order
        self.psi_r_min = self._min_ramp_for_convexity()
        ts = max(p.door_angle, (1 + p.convex_margin) * self.psi_r_min)
        self.theta_s = p.theta_s if p.theta_s is not None else ts
        self.psi_r = self.theta_s           # transição termina exatamente no lábio
        self.beta_sight = self.sight_limit_angle()
        pe = self.theta_s + self.beta_sight + p.sight_margin
        self.psi_end = p.psi_end if p.psi_end is not None else pe
        self.phi0, self.phi1 = self.theta_s, TAU + self.psi_end
        self.validate()

    # -- curva
    def r(self, phi, nderiv: int = 0):
        """r_c e derivadas (r, r', r'') em phi (desenrolado)."""
        phi = np.asarray(phi, float)
        x = (phi - TAU) / self.psi_r
        S, dS, d2S = smoothstep(x, self.k)
        if self.p.blend_space == "r":
            r = self.Rc + self.H * S
            if nderiv == 0:
                return r
            return r, self.H * dS / self.psi_r, self.H * d2S / self.psi_r**2
        u0, D = 1 / self.Rc, 1 / self.Rc - 1 / (self.Rc + self.H)
        u = u0 - D * S
        r = 1 / u
        if nderiv == 0:
            return r
        du = -D * dS / self.psi_r
        d2u = -D * d2S / self.psi_r**2
        return r, -du / u**2, 2 * du**2 / u**3 - d2u / u**2

    def point(self, phi):
        r = self.r(phi)
        return np.stack([r * np.cos(phi), r * np.sin(phi)], axis=-1)

    def tangent(self, phi):
        """Tangente unitária: d/dphi (r cos, r sin) normalizado."""
        r, dr, _ = self.r(phi, 1)
        T = np.stack([dr * np.cos(phi) - r * np.sin(phi), dr * np.sin(phi) + r * np.cos(phi)], -1)
        return T / np.linalg.norm(T, axis=-1, keepdims=True)

    def normal_in(self, phi):
        """Normal unitária para o lado côncavo (esquerda da tangente, curva anti-horária)."""
        T = self.tangent(phi)
        return np.stack([-T[..., 1], T[..., 0]], -1)

    def curvature(self, phi):
        return polar_curvature(*self.r(phi, 1))

    def speed(self, phi):
        r, dr, _ = self.r(phi, 1)
        return np.sqrt(r**2 + dr**2)

    def junctions(self):
        """Ângulos desenrolados das junções G2: círculo->espiral e espiral->volta externa."""
        return TAU, TAU + self.psi_r

    # -- restrições
    def _min_ramp_for_convexity(self, kappa_floor: float = 0.0):
        """Menor psi_r tal que kappa(phi) > kappa_floor em toda a transição (sem inflexão)."""
        x = np.linspace(0, 1, 4001)
        S, dS, d2S = smoothstep(x, self.k)
        if self.p.blend_space == "u" and kappa_floor == 0.0:
            # kappa > 0  <=>  u'' + u > 0  <=>  psi_r^2 > Delta S''(x) / (u0 - Delta S(x))  p/ todo x
            u0, D = 1 / self.Rc, 1 / self.Rc - 1 / (self.Rc + self.H)
            return float(np.sqrt(np.max(np.maximum(D * d2S / (u0 - D * S), 0.0))))

        def ok(psr):
            r = self.Rc + self.H * S
            return polar_curvature(r, self.H * dS / psr, self.H * d2S / psr**2).min() > kappa_floor

        lo, hi = 1e-3, TAU
        if not ok(hi):
            raise ValueError("sem transição convexa possível")
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            lo, hi = (lo, mid) if ok(mid) else (mid, hi)
        return hi

    def sight_limit_angle(self, criterion: str | None = None):
        """Comprimento angular mínimo do corredor (r_i = R + t, r_o = r_i + w):

        "disk"   : arccos(r_i/r_o)   -- nenhuma reta vinda de fora entra no disco interno r < r_i
                   (limiar EXATO: reta pela quina externa da boca, tangente ao círculo r_i);
        "strong" : 2 arccos(r_i/r_o) -- nenhuma reta vinda de fora alcança sequer o ângulo do lábio
                   (maior abertura angular de um segmento contido na coroa)."""
        crit = criterion or self.p.sight_criterion
        ri = self.p.R + self.p.t
        ro = ri + self.p.corridor_width
        return (2.0 if crit == "strong" else 1.0) * np.arccos(ri / ro)

    def sight_threshold(self, rho: float):
        """Limiar exato p/ que nenhuma reta vinda de fora alcance o disco r < rho (rho <= r_i):
        Lambda*(rho) = arccos(rho/r_o) - arccos(rho/r_i). A reta crítica passa pela quina externa
        da boca (r_o, psi_end), tangencia o círculo rho e corta r_i exatamente no lábio.
        Crescente em rho; Lambda*(r_i) = arccos(r_i/r_o)."""
        ri = self.p.R + self.p.t
        ro = ri + self.p.corridor_width
        return np.arccos(rho / ro) - np.arccos(min(rho / ri, 1.0))

    def validate(self):
        p = self.p
        assert p.corridor_width >= 0.60 - 1e-12, "corredor < 0,60 m"
        assert self.psi_r <= self.theta_s + 1e-12
        assert self.curvature(np.linspace(self.phi0, self.phi1, 4000)).min() > 0, "parede não convexa"
        # a volta externa não pode alcançar de novo o início da transição
        assert self.psi_end < TAU - 0.05, "espiral se auto-intersecta (psi_end muito grande)"
        assert self.psi_end - self.theta_s >= self.beta_sight - 1e-12, "linha de visão não bloqueada"
        # offset da face côncava exige t/2 < raio de curvatura mínimo; e chapa fabricável
        rho_min = 1 / self.curvature(np.linspace(self.phi0, self.phi1, 4000)).max()
        assert p.t / 2 < rho_min
        assert rho_min >= p.min_bend_radius, f"raio de curvatura {rho_min:.3f} < mínimo fabricável"

    # -- métricas
    @property
    def total_turning(self):
        """Giro total da tangente = varredura polar (r'=0 nas duas pontas e kappa>0)."""
        return self.phi1 - self.phi0

    def arc_length(self, a=None, b=None, n_gauss: int = 64):
        """Comprimento da linha média em [a,b] (exato nos arcos, Gauss-Legendre na transição)."""
        a = self.phi0 if a is None else a
        b = self.phi1 if b is None else b
        j0, j1 = self.junctions()
        total = 0.0
        x, w = np.polynomial.legendre.leggauss(n_gauss)
        for lo, hi, kind in ((self.phi0, j0, "c"), (j0, j1, "t"), (j1, self.phi1, "o")):
            lo2, hi2 = max(lo, a), min(hi, b)
            if hi2 <= lo2:
                continue
            if kind == "c":
                total += self.Rc * (hi2 - lo2)
            elif kind == "o":
                total += (self.Rc + self.H) * (hi2 - lo2)
            else:
                ph = 0.5 * (hi2 - lo2) * x + 0.5 * (hi2 + lo2)
                total += 0.5 * (hi2 - lo2) * np.sum(w * self.speed(ph))
        return total

    def face_lengths(self):
        """(L_côncava, L_linha_média, L_convexa) = L -+ (t/2) * giro_total."""
        L = self.arc_length()
        d = self.p.t / 2 * self.total_turning
        return L - d, L, L + d

    def segment_lengths(self):
        j0, j1 = self.junctions()
        return dict(circle=self.arc_length(self.phi0, j0), transition=self.arc_length(j0, j1),
                    outer=self.arc_length(j1, self.phi1))

    def face_polyline(self, side: int, n: int = 2000):
        """Face da parede: side=-1 côncava (interna), +1 convexa (externa), 0 linha média."""
        phi = np.linspace(self.phi0, self.phi1, n)
        return self.point(phi) - side * (self.p.t / 2) * self.normal_in(phi)

    def wall_polygon(self, n: int = 2000):
        """Contorno fechado da parede (face interna + topo + face externa invertida)."""
        inner, outer = self.face_polyline(-1, n), self.face_polyline(+1, n)
        return np.vstack([inner, outer[::-1], inner[:1]])

    def areas(self):
        p = self.p
        ri = p.R + p.t
        ro = ri + p.corridor_width
        A_int = np.pi * p.R**2
        A_corr = 0.5 * (ro**2 - ri**2) * (self.psi_end - self.theta_s)
        # pegada: contorno externo (face convexa da espiral 0..psi_end + boca + círculo externo)
        phi = np.linspace(TAU, self.phi1, 2000)
        outer = self.point(phi) + (p.t / 2) * self.normal_in(phi) * (-1)
        th = np.linspace(self.psi_end, TAU, 1000)
        circ = np.stack([ri * np.cos(th), ri * np.sin(th)], 1)
        poly = np.vstack([outer, circ])
        x, y = poly[:, 0], poly[:, 1]
        A_fp = 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))
        pts = np.vstack([self.face_polyline(+1), circ])
        bbox = (pts[:, 0].min(), pts[:, 0].max(), pts[:, 1].min(), pts[:, 1].max())
        return dict(interior=A_int, corridor=A_corr, useful=A_int + A_corr, footprint=A_fp,
                    bbox=bbox, bbox_dims=(bbox[1] - bbox[0], bbox[3] - bbox[2]))

    def doorway(self):
        """Larguras livres: corda do vão para o interior e folga radial no lábio."""
        p = self.p
        chord = 2 * p.R * np.sin(self.theta_s / 2)
        return dict(chord=chord, corridor=p.corridor_width, lip_angle=self.theta_s)

    # -- montagem de bicos: setor da parede utilizável (face interna do cilindro)
    def usable_arc(self, margin: float = 0.06):
        d = margin / self.p.R
        return self.theta_s + d, TAU - d

    def wall_s_of_theta(self, theta):
        """Coordenada desenvolvida (linha média) a partir da ponta interna (phi = theta_s)."""
        return self.Rc * (np.asarray(theta) - self.theta_s)

    def opening_direction(self):
        return 0.5 * self.theta_s

    def summary(self):
        Lc, L, Lx = self.face_lengths()
        A = self.areas()
        return dict(R=self.p.R, t=self.p.t, w=self.p.corridor_width, Rc=self.Rc, H=self.H,
                    theta_s_deg=np.rad2deg(self.theta_s), psi_r_min_deg=np.rad2deg(self.psi_r_min),
                    beta_sight_deg=np.rad2deg(self.beta_sight),
                    psi_end_deg=np.rad2deg(self.psi_end),
                    corridor_angle_deg=np.rad2deg(self.psi_end - self.theta_s),
                    sweep_deg=np.rad2deg(self.total_turning),
                    L_face_in=Lc, L_mid=L, L_face_out=Lx, **{f"Lseg_{k}": v for k, v in self.segment_lengths().items()},
                    doorway_chord=self.doorway()["chord"],
                    A_interior=A["interior"], A_corridor=A["corridor"], A_footprint=A["footprint"],
                    bbox_x=A["bbox_dims"][0], bbox_y=A["bbox_dims"][1],
                    kappa_min=float(self.curvature(np.linspace(self.phi0, self.phi1, 4000)).min()),
                    rho_min=float(1 / self.curvature(np.linspace(self.phi0, self.phi1, 4000)).max()))


# ---------------------------------------------------------------------------------------------
# 6. Cilindro + porta curva de correr
# ---------------------------------------------------------------------------------------------
class CylinderWall:
    def __init__(self, p: EnclosureParams):
        if p.variant != "cylinder":
            raise ValueError("CylinderWall requer variant='cylinder'")
        self.p = p
        self.Rc = p.Rc
        self.theta_d = p.door_angle
        self.R_track = p.R + p.t + p.door_gap + p.door_thickness / 2   # linha média da folha
        self.leaf_angle = self.theta_d + 2 * p.door_overlap / self.R_track
        self.phi0, self.phi1 = self.theta_d, TAU
        assert self.leaf_angle < self.phi1 - self.phi0, "parede fixa curta demais p/ estacionar a folha"

    def r(self, phi, nderiv=0):
        phi = np.asarray(phi, float)
        r = np.full_like(phi, self.Rc)
        return r if nderiv == 0 else (r, 0 * r, 0 * r)

    def point(self, phi):
        return self.Rc * np.stack([np.cos(phi), np.sin(phi)], -1)

    def curvature(self, phi):
        return np.full_like(np.asarray(phi, float), 1 / self.Rc)

    @property
    def total_turning(self):
        return self.phi1 - self.phi0

    def arc_length(self, a=None, b=None):
        a = self.phi0 if a is None else a
        b = self.phi1 if b is None else b
        return self.Rc * (b - a)

    def face_lengths(self):
        L = self.arc_length()
        d = self.p.t / 2 * self.total_turning
        return L - d, L, L + d

    def leaf(self, open_frac: float = 0.0):
        """Ângulos (início, fim) da folha; open_frac=0 fechada, 1 totalmente aberta (sobre a parede)."""
        a0 = -self.p.door_overlap / self.R_track + open_frac * self.leaf_angle
        return a0, a0 + self.leaf_angle

    def face_polyline(self, side, n=2000):
        phi = np.linspace(self.phi0, self.phi1, n)
        r = self.p.R + self.p.t / 2 * (1 + side)
        return r * np.stack([np.cos(phi), np.sin(phi)], -1)

    def wall_polygon(self, n=2000):
        inner, outer = self.face_polyline(-1, n), self.face_polyline(+1, n)
        return np.vstack([inner, outer[::-1], inner[:1]])

    def areas(self):
        p = self.p
        ro = self.R_track + p.door_thickness / 2
        A_int = np.pi * p.R**2
        return dict(interior=A_int, corridor=0.0, useful=A_int, footprint=np.pi * ro**2,
                    bbox=(-ro, ro, -ro, ro), bbox_dims=(2 * ro, 2 * ro))

    def usable_arc(self, margin: float = 0.06):
        d = margin / self.p.R
        return self.theta_d + d, TAU - d

    def wall_s_of_theta(self, theta):
        return self.Rc * (np.asarray(theta) - self.theta_d)

    def opening_direction(self):
        return 0.5 * self.theta_d

    def summary(self):
        Lc, L, Lx = self.face_lengths()
        A = self.areas()
        return dict(R=self.p.R, t=self.p.t, Rc=self.Rc, theta_d_deg=np.rad2deg(self.theta_d),
                    door_chord=2 * self.p.R * np.sin(self.theta_d / 2),
                    R_track=self.R_track, leaf_angle_deg=np.rad2deg(self.leaf_angle),
                    L_leaf=self.R_track * self.leaf_angle,
                    L_face_in=Lc, L_mid=L, L_face_out=Lx, A_interior=A["interior"],
                    A_footprint=A["footprint"], bbox_x=A["bbox_dims"][0], bbox_y=A["bbox_dims"][1])


def make_wall(p: EnclosureParams):
    return SpiralWall(p) if p.variant == "spiral" else CylinderWall(p)


def stations(p: EnclosureParams, wall) -> np.ndarray:
    """Centros (x, y) das pessoas: 1 no eixo; 2 sobre o diâmetro perpendicular à entrada."""
    if p.n_people == 1:
        return np.zeros((1, 2))
    th = wall.opening_direction() + np.pi / 2
    e = np.array([np.cos(th), np.sin(th)])
    return np.stack([p.station_offset * e, -p.station_offset * e])


# ---------------------------------------------------------------------------------------------
# 7. Bicos
# ---------------------------------------------------------------------------------------------
ZONES = ("teto", "ombros", "torso", "pernas", "diagonais")


@dataclass(frozen=True)
class NozzleSpec:
    alpha_wall: float = np.deg2rad(60.0)     # ângulo TOTAL do cone (pernas/torso/ombros)
    alpha_diag: float = np.deg2rad(45.0)
    alpha_ring: float = np.deg2rad(40.0)
    alpha_rain: float = np.deg2rad(30.0)
    q_wall: float = 1.0                       # L/min por bico (parâmetro p/ a hidráulica)
    q_diag: float = 1.0
    q_ring: float = 0.8
    q_rain: float = 0.5
    m_theta: float = 1.5                      # multiplicidade de sobreposição angular alvo
    m_z: float = 1.25                         # idem vertical
    protrusion: float = 0.02                  # saliência do bico [m]
    end_margin: float = 0.06                  # distância mínima a pontas/juntas de parede [m]
    shoulder_ring_dz: float = 0.20            # anel de ombros acima do acrômio [m]
    diag_top_offset: float = 0.15             # bicos diagonais abaixo do topo da parede [m]
    ring_radius: float = 0.30                 # raio do anel do teto em torno de cada estação [m]
    rain_radius: float = 0.10                 # raio do disco de chuva [m]
    rain_pitch: float = 0.08                  # passo hexagonal dos bicos de chuva [m]


@dataclass
class Nozzle:
    zone: str
    station: int
    pos: np.ndarray            # (3,)
    dir: np.ndarray            # (3,) unitário
    alpha: float               # ângulo total do cone
    q: float                   # L/min
    theta: float | None = None # ângulo polar de montagem (bicos de parede)
    s_dev: float | None = None # coordenada na chapa desenvolvida (linha média) [m]


def _unit(v):
    v = np.asarray(v, float)
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def covered_half_angle(D, r_b, a):
    """Meia-abertura angular (vista do eixo do corpo) da região de um cilindro de raio r_b
    atingida por um cone de meia-abertura a apontado ao eixo a partir da distância D.

    Lei dos senos no triângulo (eixo C, bico N, ponto P): beta = arcsin(D sin a / r_b) - a,
    limitado pela tangência beta <= arccos(r_b / D)."""
    x = D * np.sin(a) / r_b
    tang = np.arccos(np.clip(r_b / D, -1, 1))
    return np.where(x >= 1, tang, np.minimum(np.arcsin(np.clip(x, 0, 1)) - a, tang))


def _ring_angles(wall, st, z_ring, r_b, alpha, m_theta, margin, Rw, stagger=False, D_extra=0.0):
    """Ângulos polares de um anel na parede: espaçamento de arco <= min_theta D*2*beta_c/m."""
    th_a, th_b = wall.usable_arc(margin)
    th = np.linspace(th_a, th_b, 721)
    W = Rw * np.stack([np.cos(th), np.sin(th)], 1)
    D = np.min(np.linalg.norm(W[:, None, :] - st[None], axis=2), axis=1)
    D = np.sqrt(D**2 + D_extra**2)
    beta = covered_half_angle(D, r_b, alpha / 2)
    ds_max = np.min(D * 2 * beta / m_theta)
    L = Rw * (th_b - th_a)
    n = int(np.ceil(L / ds_max)) + 1
    ang = np.linspace(th_a, th_b, n)
    if stagger:
        ang = 0.5 * (ang[:-1] + ang[1:])
    return ang


def layout_nozzles(p: EnclosureParams, wall=None, spec: NozzleSpec = NozzleSpec(),
                   body: BodyModel = BodyModel()) -> list[Nozzle]:
    """Gera o layout de bicos por zona. Bicos de parede miram o eixo da estação mais próxima."""
    wall = wall or make_wall(p)
    an = body.anthro
    Hs = an.stature
    st = stations(p, wall)
    Rw = p.R - spec.protrusion
    out: list[Nozzle] = []

    def nearest(xy):
        k = int(np.argmin(np.linalg.norm(st - xy, axis=1)))
        return k, st[k]

    def mean_rb(z0, z1):
        z = np.linspace(z0, z1, 50)
        a, b, _, _ = body.axes(z)
        return float(np.mean(0.5 * (a + b)))

    D_min = float(np.min(np.linalg.norm(
        Rw * np.stack([np.cos(np.linspace(0, TAU, 721)), np.sin(np.linspace(0, TAU, 721))], 1)[:, None]
        - st[None], axis=2)))

    def add_wall_band(zone, z0, z1, aim_dz=0.0, stagger0=False):
        r_b = mean_rb(z0, z1)
        d = D_min - r_b
        dz_max = 2 * d * np.tan(spec.alpha_wall / 2) / spec.m_z
        nr = max(1, int(np.ceil((z1 - z0) / dz_max)))
        for i in range(nr):
            zr = z0 + (i + 0.5) * (z1 - z0) / nr
            for th in _ring_angles(wall, st, zr, r_b, spec.alpha_wall, spec.m_theta,
                                   spec.end_margin, Rw, stagger=bool((i + stagger0) % 2)):
                xy = Rw * np.array([np.cos(th), np.sin(th)])
                k, c = nearest(xy)
                pos = np.array([*xy, zr])
                out.append(Nozzle(zone, k, pos, _unit(np.array([*c, zr + aim_dz]) - pos),
                                  spec.alpha_wall, spec.q_wall, th, float(wall.wall_s_of_theta(th))))

    # pernas e torso: anéis horizontais
    add_wall_band("pernas", 0.10, an.z_hip)
    add_wall_band("torso", an.z_hip, 0.80 * Hs, stagger0=True)

    # ombros: um anel acima do acrômio, inclinado para baixo, mirando o eixo ~5 cm abaixo do acrômio
    z_sh = an.z_acromion + spec.shoulder_ring_dz
    r_b = mean_rb(an.z_acromion - 0.1, an.z_acromion)
    dz = z_sh - (an.z_acromion - 0.05)
    angs_sh = _ring_angles(wall, st, z_sh, r_b, spec.alpha_wall, spec.m_theta, spec.end_margin,
                           Rw, D_extra=dz)
    for th in angs_sh:
        xy = Rw * np.array([np.cos(th), np.sin(th)])
        k, c = nearest(xy)
        pos = np.array([*xy, z_sh])
        out.append(Nozzle("ombros", k, pos, _unit(np.array([*c, an.z_acromion - 0.05]) - pos),
                          spec.alpha_wall, spec.q_wall, th, float(wall.wall_s_of_theta(th))))

    # diagonais: alto da parede, mirando o peito/costas (z = 0,62 H), intercalados com os de ombro
    z_dg = p.wall_height - spec.diag_top_offset
    z_aim = 0.62 * Hs
    r_b = mean_rb(0.55 * Hs, 0.80 * Hs)
    angs_dg = _ring_angles(wall, st, z_dg, r_b, spec.alpha_diag, spec.m_theta, spec.end_margin,
                           Rw, stagger=True, D_extra=z_dg - z_aim)
    if len(angs_dg) < len(angs_sh) - 1:      # no mínimo intercalado 1:1 com o anel de ombros
        angs_dg = 0.5 * (angs_sh[:-1] + angs_sh[1:])
    for th in angs_dg:
        xy = Rw * np.array([np.cos(th), np.sin(th)])
        k, c = nearest(xy)
        pos = np.array([*xy, z_dg])
        out.append(Nozzle("diagonais", k, pos, _unit(np.array([*c, z_aim]) - pos),
                          spec.alpha_diag, spec.q_diag, th, float(wall.wall_s_of_theta(th))))

    # teto: disco de chuva (hexagonal) + anel inclinado sobre os ombros, por estação
    zc = p.ceiling_z
    r_sh = 0.5 * (an.shoulder_breadth / 2 + 0.12)          # ponto-alvo médio sobre o ombro
    for k, c in enumerate(st):
        # disco de chuva
        pts = [np.zeros(2)]
        nring = int(np.floor(spec.rain_radius / spec.rain_pitch + 1e-9))
        for j in range(1, nring + 1):
            for m in range(6 * j):
                ang = TAU * m / (6 * j)
                pts.append(j * spec.rain_pitch * np.array([np.cos(ang), np.sin(ang)]))
        for xy in pts:
            out.append(Nozzle("teto", k, np.array([*(c + xy), zc]), np.array([0, 0, -1.0]),
                              spec.alpha_rain, spec.q_rain))
        # anel
        slant = np.hypot(spec.ring_radius - r_sh, zc - an.z_acromion)
        foot = slant * np.tan(spec.alpha_ring / 2)
        n_ring = max(3, int(np.ceil(TAU * r_sh / (2 * foot / spec.m_theta))))
        for m in range(n_ring):
            ang = TAU * (m + 0.5) / n_ring
            e = np.array([np.cos(ang), np.sin(ang)])
            pos = np.array([*(c + spec.ring_radius * e), zc])
            tgt = np.array([*(c + r_sh * e), an.z_acromion])
            out.append(Nozzle("teto", k, pos, _unit(tgt - pos), spec.alpha_ring, spec.q_ring))
    # 2 pessoas: remover bicos de teto que caem fora do cilindro ou colidem
    out = [n for n in out if n.theta is not None or np.hypot(*n.pos[:2]) < p.R - 0.05]
    return out


def nozzle_table(nozzles: Sequence[Nozzle]):
    """Lista de dicionários (para CSV/JSON da hidráulica)."""
    rows = []
    for i, n in enumerate(nozzles):
        rows.append(dict(id=i, zone=n.zone, station=n.station,
                         x=n.pos[0], y=n.pos[1], z=n.pos[2], ux=n.dir[0], uy=n.dir[1], uz=n.dir[2],
                         alpha_deg=np.rad2deg(n.alpha), q_lpm=n.q,
                         theta_deg=None if n.theta is None else np.rad2deg(n.theta) % 360,
                         s_dev=n.s_dev))
    return rows


def zone_summary(nozzles: Sequence[Nozzle]):
    """{zona: (n_bicos, vazão total L/min)}."""
    out = {}
    for z in ZONES:
        sel = [n for n in nozzles if n.zone == z]
        out[z] = (len(sel), float(sum(n.q for n in sel)))
    return out


def zone_groups(zone_flows: dict, Q_max: float):
    """Agrupa zonas em 'passos' simultâneos com vazão <= Q_max (first-fit decreasing).
    Zona com vazão > Q_max é marcada (precisa reduzir q ou dividir a zona)."""
    items = sorted(zone_flows.items(), key=lambda kv: -kv[1])
    groups: list[list] = []
    loads: list[float] = []
    too_big = []
    for z, q in items:
        if q > Q_max:
            too_big.append(z)
            continue
        for g in range(len(groups)):
            if loads[g] + q <= Q_max + 1e-9:
                groups[g].append(z)
                loads[g] += q
                break
        else:
            groups.append([z])
            loads.append(q)
    return groups, loads, too_big


# ---------------------------------------------------------------------------------------------
# 8. Cobertura (Monte Carlo sobre a superfície do corpo)
# ---------------------------------------------------------------------------------------------
@dataclass
class CoverageResult:
    zones: tuple
    flux: np.ndarray        # (M, Z) fluxo por zona [L/(min m^2) = mm/min], q nominal
    weights: np.ndarray     # (M,) área [m^2]
    z: np.ndarray           # (M,) altura dos pontos
    body_id: np.ndarray     # (M,)
    yaw_id: np.ndarray      # (M,)
    n_yaws: int

    def total(self, lam=None):
        lam = np.ones(len(self.zones)) if lam is None else np.asarray(lam)
        return self.flux @ lam

    def covered_fraction(self, lam=None, mask=None, threshold=0.0):
        f = self.total(lam)
        w = self.weights if mask is None else self.weights * mask
        return float(np.sum(w * (f > threshold)) / np.sum(w))

    def christiansen(self, lam=None, mask=None):
        """CU = 1 - sum w|f - fbar| / sum w f   (Christiansen, ponderado por área; inclui zeros)."""
        f = self.total(lam)
        w = self.weights if mask is None else self.weights * mask
        fbar = np.sum(w * f) / np.sum(w)
        return float(1 - np.sum(w * np.abs(f - fbar)) / (np.sum(w) * fbar)) if fbar > 0 else 0.0

    def rotation_averaged(self, lam=None):
        """Fluxo médio sobre as orientações (usuário girando): (f_med (M0*nb,), w, z).
        Os mesmos pontos locais são reutilizados em cada yaw, logo a média é ponto a ponto."""
        f = self.total(lam).reshape(self.n_yaws, -1).mean(axis=0)
        n0 = f.size
        return f, self.weights[:n0] * self.n_yaws, self.z[:n0]

    def christiansen_rot(self, lam=None, mask=None):
        f, w, _ = self.rotation_averaged(lam)
        if mask is not None:
            w = w * mask[:f.size]
        fbar = np.sum(w * f) / np.sum(w)
        return float(1 - np.sum(w * np.abs(f - fbar)) / (np.sum(w) * fbar)) if fbar > 0 else 0.0

    def zone_band_coverage(self, bands: dict):
        """Para cada zona, fração da sua faixa-alvo de altura coberta SÓ por ela."""
        res = {}
        for j, zname in enumerate(self.zones):
            if zname not in bands:
                continue
            z0, z1 = bands[zname]
            m = ((self.z >= z0) & (self.z <= z1)).astype(float)
            lam = np.zeros(len(self.zones)); lam[j] = 1
            res[zname] = self.covered_fraction(lam, m)
        return res


def zone_bands(anthro: Anthropometry):
    H = anthro.stature
    return dict(pernas=(0.0, DC_HIP * H), torso=(DC_HIP * H, 0.80 * H),
                ombros=(0.78 * H, 0.87 * H), teto=(0.80 * H, H), diagonais=(0.55 * H, 0.82 * H))


def coverage(p: EnclosureParams, nozzles: Sequence[Nozzle], body: BodyModel = BodyModel(),
             yaws=tuple(np.arange(8) * np.pi / 4), n_t=48, n_z=72, seed=0,
             occlusion=True, n_seg=14, wall=None) -> CoverageResult:
    """Fluxo superficial de cada zona em cada ponto amostrado do(s) corpo(s).

    Bico = cone de meia-abertura a, vazão q distribuída uniformemente no ângulo sólido
    Omega = 2 pi (1 - cos a). Fluxo areal no ponto P de normal n:
        f = q / (Omega d^2) * max(0, -v.n),   se  v.u >= cos a,  v = (P - X)/d
    Oclusão: segmento bico->ponto testado contra todos os corpos (amostrado em n_seg pontos).
    """
    wall = wall or make_wall(p)
    st = stations(p, wall)
    P0, N0, W0 = body.sample_surface(n_t, n_z, seed)
    X = np.array([n.pos for n in nozzles])
    U = np.array([n.dir for n in nozzles])
    ca = np.cos(np.array([n.alpha for n in nozzles]) / 2)
    Om = TAU * (1 - ca)
    q = np.array([n.q for n in nozzles])
    zidx = np.array([ZONES.index(n.zone) for n in nozzles])
    flux_all, w_all, z_all, b_all, y_all = [], [], [], [], []
    for iy, yaw in enumerate(yaws):
        frames = []
        for kb, c in enumerate(st):
            ang = yaw + (np.pi if kb == 1 else 0.0)   # 2 pessoas: de costas uma p/ a outra
            Rm = np.array([[np.cos(ang), -np.sin(ang), 0], [np.sin(ang), np.cos(ang), 0], [0, 0, 1]])
            frames.append((Rm, np.array([c[0], c[1], 0.0])))
        for kb, (Rm, c3) in enumerate(frames):
            P = P0 @ Rm.T + c3
            Nn = N0 @ Rm.T
            V = P[:, None, :] - X[None, :, :]
            d = np.linalg.norm(V, axis=2)
            Vh = V / d[..., None]
            cosg = np.einsum("mkj,kj->mk", Vh, U)
            inc = -np.einsum("mkj,mj->mk", Vh, Nn)
            ok = (cosg >= ca[None]) & (inc > 0)
            if occlusion:
                ss = np.linspace(0.03, 0.96, n_seg)
                for (Rj, cj) in frames:
                    mi, ki = np.nonzero(ok)
                    if mi.size == 0:
                        break
                    S = X[ki][:, None, :] + ss[None, :, None] * (P[mi] - X[ki])[:, None, :]
                    Sl = (S - cj) @ Rj          # para coordenadas locais (R^T aplicado à direita)
                    hit = body.inside(Sl, shrink=0.005).any(axis=1)
                    ok[mi[hit], ki[hit]] = False
            f = np.where(ok, q[None] / (Om[None] * d**2) * inc, 0.0)
            F = np.zeros((len(P), len(ZONES)))
            for j in range(len(ZONES)):
                F[:, j] = f[:, zidx == j].sum(axis=1)
            flux_all.append(F); w_all.append(W0); z_all.append(P0[:, 2])
            b_all.append(np.full(len(P), kb)); y_all.append(np.full(len(P), iy))
    return CoverageResult(ZONES, np.vstack(flux_all), np.concatenate(w_all) / len(yaws),
                          np.concatenate(z_all), np.concatenate(b_all), np.concatenate(y_all), len(yaws))


def body_mask(cov: CoverageResult, anthro: Anthropometry, z_max_frac: float = 0.85):
    """Máscara do 'corpo' (exclui cabeça/pescoço, servidos pelo teto)."""
    return (cov.z <= z_max_frac * anthro.stature).astype(float)


def balance_zone_flows(cov: CoverageResult, zone_flows: dict, mask=None):
    """Multiplicadores lambda_z >= 0 das vazões de zona que minimizam
    sum_i m_i w_i (sum_z lambda_z f_iz - fbar)^2 (NNLS), normalizados para a mesma vazão total.
    Retorna (lambda, CU antes, CU depois) -- CU calculado na mesma máscara."""
    from scipy.optimize import nnls
    m = np.ones_like(cov.weights) if mask is None else mask
    w = cov.weights * m
    sw = np.sqrt(w)
    target = np.sum(w * cov.total()) / np.sum(w)
    lam, _ = nnls(cov.flux * sw[:, None], target * sw)
    Q = np.array([zone_flows[z] for z in cov.zones])
    if lam @ Q > 0:
        lam *= Q.sum() / (lam @ Q)
    return lam, cov.christiansen(mask=m), cov.christiansen(lam, mask=m)


# ---------------------------------------------------------------------------------------------
# 9. Linha de visão (verificação por traçado de raios)
# ---------------------------------------------------------------------------------------------
def _segments_intersect(A, B, C, D):
    """Interseção de segmentos AB (M,2) com CD (K,2): matriz booleana (M,K)."""
    def cross(u, v):
        return u[..., 0] * v[..., 1] - u[..., 1] * v[..., 0]
    r = (B - A)[:, None, :]
    s = (D - C)[None, :, :]
    qp = C[None] - A[:, None]
    den = cross(r, s)
    with np.errstate(divide="ignore", invalid="ignore"):
        tt = cross(qp, s) / den
        uu = cross(qp, r) / den
    return (np.abs(den) > 1e-14) & (tt >= 0) & (tt <= 1) & (uu >= 0) & (uu <= 1)


def visible_rays(wall, n_rays=20000, seed=1, R_obs=6.0, target_frac=0.97, n_poly=900):
    """Fração de pares (observador externo, ponto interno) com linha de visão livre."""
    rng = np.random.default_rng(seed)
    poly = wall.wall_polygon(n_poly)
    C, D = poly[:-1], poly[1:]
    a = rng.uniform(0, TAU, n_rays)
    A = R_obs * np.stack([np.cos(a), np.sin(a)], 1)
    rr = wall.p.R * target_frac * np.sqrt(rng.random(n_rays))
    b = rng.uniform(0, TAU, n_rays)
    B = np.stack([rr * np.cos(b), rr * np.sin(b)], 1)
    vis = np.zeros(n_rays, bool)
    for i in range(0, n_rays, 2000):
        vis[i:i + 2000] = ~_segments_intersect(A[i:i + 2000], B[i:i + 2000], C, D).any(axis=1)
    return float(vis.mean())


# ---------------------------------------------------------------------------------------------
# 10. Configurações de referência
# ---------------------------------------------------------------------------------------------
CONFIGS = {
    "espiral_1p": dict(n_people=1, variant="spiral"),
    "espiral_2p": dict(n_people=2, variant="spiral"),
    "cilindro_porta_1p": dict(n_people=1, variant="cylinder"),
    "cilindro_porta_2p": dict(n_people=2, variant="cylinder"),
}


def build(name: str, anthro: Anthropometry = Anthropometry(), spec: NozzleSpec = NozzleSpec(),
          **overrides):
    p = design(anthro=anthro, **CONFIGS[name], **overrides)
    wall = make_wall(p)
    noz = layout_nozzles(p, wall, spec, BodyModel(anthro))
    return p, wall, noz

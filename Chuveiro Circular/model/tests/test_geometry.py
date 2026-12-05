"""Testes numéricos da geometria (pytest).  Rodar:  cd model && python -m pytest -q"""
import os
import sys

import numpy as np
import pytest
from scipy.integrate import quad

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import geometry as g  # noqa: E402

TAU = 2 * np.pi
SPIRALS = [g.design(1, "spiral"), g.design(2, "spiral"),
           g.design(1, "spiral", blend_space="r"), g.design(1, "spiral", blend_order=7),
           g.design(1, "spiral", R=0.75, t=0.10, corridor_width=0.80)]


# ---------------------------------------------------------------- smoothstep
@pytest.mark.parametrize("k,nz", [(3, 1), (5, 2), (7, 3)])
def test_smoothstep_boundary_derivatives(k, nz):
    """S_k(0)=0, S_k(1)=1 e as derivadas 1..nz se anulam nas pontas (verificado por dif. finitas)."""
    S, dS, d2S = g.smoothstep(np.array([0.0, 1.0]), k)
    assert np.allclose(S, [0, 1])
    h = 1e-4
    u = np.array([h, 1 - h])
    _, d1, d2 = g.smoothstep(u, k)
    assert np.all(np.abs(d1) < 1e-3)
    if nz >= 2:
        assert np.all(np.abs(d2) < 1e-2)
    else:
        assert np.all(np.abs(d2) > 1)          # k=3: S'' não se anula -> só C1
    # derivadas analíticas == diferenças finitas no interior
    x = np.linspace(0.05, 0.95, 50)
    S0, S1, S2 = g.smoothstep(x, k)
    Sp, _, _ = g.smoothstep(x + 1e-6, k)
    Sm, _, _ = g.smoothstep(x - 1e-6, k)
    assert np.allclose((Sp - Sm) / 2e-6, S1, atol=1e-6)
    _, S1p, _ = g.smoothstep(x + 1e-6, k)
    _, S1m, _ = g.smoothstep(x - 1e-6, k)
    assert np.allclose((S1p - S1m) / 2e-6, S2, atol=1e-5)


# ---------------------------------------------------------------- G1 / G2
def _one_sided_geometry(wall, phi0, side, h=1e-4):
    """Tangente e curvatura em phi0 a partir de PONTOS de um só lado (independe das fórmulas
    analíticas): diferenças finitas unilaterais de 2ª ordem em phi."""
    sgn = 1 if side > 0 else -1
    ph = phi0 + sgn * h * np.arange(5)
    P = wall.point(ph)
    # derivadas unilaterais (stencil de 5 pontos, ordem 4 na 1a, ordem 3 na 2a)
    c1 = np.array([-25, 48, -36, 16, -3]) / (12 * h) * sgn
    c2 = np.array([35, -104, 114, -56, 11]) / (12 * h**2)
    d1 = c1 @ P
    d2 = c2 @ P
    T = d1 / np.linalg.norm(d1)
    kappa = (d1[0] * d2[1] - d1[1] * d2[0]) / np.linalg.norm(d1) ** 3
    return P[0], T, kappa


@pytest.mark.parametrize("p", SPIRALS, ids=lambda p: f"{p.n_people}p-{p.blend_space}{p.blend_order}-R{p.R}")
def test_G0_G1_G2_at_junctions(p):
    wall = g.SpiralWall(p)
    for phi0 in wall.junctions():
        P_l, T_l, k_l = _one_sided_geometry(wall, phi0, -1)
        P_r, T_r, k_r = _one_sided_geometry(wall, phi0, +1)
        assert np.linalg.norm(P_l - P_r) < 1e-12                       # G0
        assert np.arccos(np.clip(T_l @ T_r, -1, 1)) < 1e-7             # G1 (ângulo < 1e-7 rad)
        assert abs(k_l - k_r) < 1e-4 * abs(k_l)                        # G2
        # curvatura analítica concorda com a numérica
        assert abs(wall.curvature(phi0) - k_l) < 1e-4 * abs(k_l)


def test_cubic_blend_is_only_G1():
    """Controle negativo: com S_3 a curvatura SALTA na junção (G1 mas não G2)."""
    wall = g.SpiralWall(g.design(1, "spiral", blend_order=3, min_bend_radius=0.0))
    phi0 = wall.junctions()[0]
    _, T_l, k_l = _one_sided_geometry(wall, phi0, -1)
    _, T_r, k_r = _one_sided_geometry(wall, phi0, +1)
    assert np.arccos(np.clip(T_l @ T_r, -1, 1)) < 1e-7
    assert abs(k_l - k_r) > 0.05 * abs(k_l)


def test_archimedean_spiral_cannot_be_G1():
    """r = a + b*phi (b != 0) encontra o círculo r = a com ângulo arctan(b/a) != 0."""
    a, b = 0.63, 0.71 / np.pi
    T_circle = np.array([0.0, 1.0])                      # tangente do círculo em phi=0
    T_arch = np.array([b, a]) / np.hypot(a, b)           # d/dphi (r cos, r sin) em phi=0
    ang = np.arccos(T_circle @ T_arch)
    assert np.isclose(ang, np.arctan(b / a))
    assert ang > 0.1


def test_curvature_formula_vs_menger():
    """Curvatura polar analítica vs curvatura de Menger (circunferência por 3 pontos)."""
    wall = g.SpiralWall(g.design(1, "spiral"))
    phi = np.linspace(wall.phi0 + 0.01, wall.phi1 - 0.01, 300)
    h = 1e-4
    A, B, C = wall.point(phi - h), wall.point(phi), wall.point(phi + h)
    ab, bc, ca = (np.linalg.norm(B - A, axis=1), np.linalg.norm(C - B, axis=1),
                  np.linalg.norm(A - C, axis=1))
    cr = (B - A)[:, 0] * (C - A)[:, 1] - (B - A)[:, 1] * (C - A)[:, 0]
    k_menger = 2 * cr / (ab * bc * ca)
    assert np.allclose(k_menger, wall.curvature(phi), rtol=1e-4)


@pytest.mark.parametrize("p", SPIRALS[:2], ids=["1p", "2p"])
def test_convexity_threshold_is_sharp(p):
    """psi_r,min da fórmula fechada (u''+u>0) é o limiar: abaixo dele aparece kappa < 0."""
    wall = g.SpiralWall(p)
    psr = wall.psi_r_min
    x = np.linspace(0, 1, 20001)
    for fac, sign in ((1.02, +1), (0.98, -1)):
        S, dS, d2S = g.smoothstep(x, 5)
        u0, D = 1 / wall.Rc, 1 / wall.Rc - 1 / (wall.Rc + wall.H)
        ps = fac * psr
        u, du, d2u = u0 - D * S, -D * dS / ps, -D * d2S / ps**2
        r, dr, d2r = 1 / u, -du / u**2, 2 * du**2 / u**3 - d2u / u**2
        kmin = g.polar_curvature(r, dr, d2r).min()
        assert np.sign(kmin) == sign


def test_convexity_lower_bound_tangent_line():
    """Qualquer transição convexa precisa varrer >= arccos(Rc/(Rc+H)) (fica do lado do centro
    da tangente inicial x = Rc).  A nossa respeita a cota."""
    for p in SPIRALS[:2]:
        w = g.SpiralWall(p)
        assert w.psi_r_min >= np.arccos(w.Rc / (w.Rc + w.H))


# ---------------------------------------------------------------- comprimentos e áreas
@pytest.mark.parametrize("p", SPIRALS, ids=lambda p: f"{p.n_people}p-{p.blend_space}{p.blend_order}-R{p.R}")
def test_arc_length_vs_quad_and_polyline(p):
    wall = g.SpiralWall(p)
    L = wall.arc_length()
    Lq = quad(lambda ph: float(wall.speed(ph)), wall.phi0, wall.phi1,
              points=list(wall.junctions()), limit=500, epsabs=1e-13, epsrel=1e-13)[0]
    P = wall.point(np.linspace(wall.phi0, wall.phi1, 400001))
    Lp = np.sum(np.linalg.norm(np.diff(P, axis=0), axis=1))
    assert abs(L - Lq) < 1e-10
    assert abs(L - Lp) < 1e-7
    # sub-intervalos somam
    segs = wall.segment_lengths()
    assert np.isclose(sum(segs.values()), L, atol=1e-12)


@pytest.mark.parametrize("p", SPIRALS[:2], ids=["1p", "2p"])
def test_offset_face_lengths(p):
    """L_face = L -+ (t/2) * giro total, conferido contra o polígono das faces deslocadas."""
    wall = g.SpiralWall(p)
    Lin, L, Lout = wall.face_lengths()
    for side, Lf in ((-1, Lin), (+1, Lout)):
        P = wall.face_polyline(side, 400001)
        Lp = np.sum(np.linalg.norm(np.diff(P, axis=0), axis=1))
        assert abs(Lp - Lf) < 1e-6


def test_total_turning_equals_polar_sweep():
    wall = g.SpiralWall(g.design(1, "spiral"))
    phi = np.linspace(wall.phi0, wall.phi1, 200001)
    T = wall.tangent(phi)
    ang = np.unwrap(np.arctan2(T[:, 1], T[:, 0]))
    assert abs((ang[-1] - ang[0]) - wall.total_turning) < 1e-9


def test_areas():
    wall = g.SpiralWall(g.design(1, "spiral"))
    A = wall.areas()
    assert np.isclose(A["interior"], np.pi * 0.6**2)
    ri, ro = 0.66, 0.66 + 0.65
    assert np.isclose(A["corridor"], 0.5 * (ro**2 - ri**2) * (wall.psi_end - wall.theta_s))
    assert A["footprint"] > A["interior"] + A["corridor"]


def test_cylinder_lengths_and_door():
    p = g.design(1, "cylinder")
    c = g.CylinderWall(p)
    assert np.isclose(2 * p.R * np.sin(c.theta_d / 2), p.door_width)
    assert np.isclose(c.arc_length(), p.Rc * (TAU - c.theta_d))
    a0, a1 = c.leaf(1.0)
    assert a1 <= TAU - 1e-9 and a0 >= c.theta_d - 2 * p.door_overlap / c.R_track - 1e-9


# ---------------------------------------------------------------- ergonomia e privacidade
@pytest.mark.parametrize("n", [1, 2])
@pytest.mark.parametrize("variant", ["spiral", "cylinder"])
def test_ergonomic_constraints(n, variant):
    an = g.Anthropometry()
    p = g.design(n, variant)
    Rmin, s = g.required_radius(an, n)
    assert p.R >= Rmin
    assert p.corridor_width >= 0.60 and p.door_width >= 0.60
    assert p.wall_height >= an.z_eye + 0.25
    assert p.ceiling_z - an.stature >= 0.20
    if n == 2:
        assert 2 * s >= an.elbow_radius + an.shoulder_radius - 1e-12
    if variant == "spiral":
        w = g.SpiralWall(p)
        assert w.doorway()["chord"] >= p.door_width


@pytest.mark.parametrize("p", SPIRALS[:2], ids=["1p", "2p"])
def test_no_line_of_sight_into_interior(p):
    wall = g.SpiralWall(p)
    assert g.visible_rays(wall, n_rays=20000, seed=3) == 0.0


def _with_corridor(wall, Lam):
    w = g.SpiralWall.__new__(g.SpiralWall)
    w.__dict__.update(wall.__dict__)
    w.psi_end = wall.theta_s + Lam
    w.phi1 = TAU + w.psi_end
    return w


@pytest.mark.parametrize("n", [1, 2])
def test_line_of_sight_threshold_is_sharp(n):
    """Limiar exato Lambda*(rho) = arccos(rho/r_o) - arccos(rho/r_i) para o disco-alvo r < rho.
    Acima (x1,05) nenhum raio alcança o disco; abaixo (x0,8) aparecem raios visíveis."""
    w0 = g.SpiralWall(g.design(n, "spiral"))
    frac = 0.97                                   # visible_rays usa alvos em r < 0,97 R
    lam = w0.sight_threshold(frac * w0.p.R)
    assert g.visible_rays(_with_corridor(w0, 1.05 * lam), n_rays=60000, seed=5, target_frac=frac) == 0.0
    assert g.visible_rays(_with_corridor(w0, 0.80 * lam), n_rays=60000, seed=5, target_frac=frac) > 0.0
    # e o critério 'disk' (rho = r_i) e o 'strong' são mais conservadores
    assert w0.sight_limit_angle("disk") >= lam and w0.sight_limit_angle("strong") >= lam


# ---------------------------------------------------------------- bicos e cobertura
@pytest.mark.parametrize("name", list(g.CONFIGS))
def test_layout_and_coverage(name):
    p, wall, noz = g.build(name)
    zs = g.zone_summary(noz)
    assert all(zs[z][0] > 0 for z in g.ZONES)
    for n in noz:
        assert np.isclose(np.linalg.norm(n.dir), 1)
        assert np.hypot(*n.pos[:2]) < p.R                      # dentro do box
        assert 0 < n.pos[2] < p.wall_height
        if n.theta is not None:                                # nunca no vão/porta
            th = n.theta % TAU
            lo, hi = wall.usable_arc()
            assert lo - 1e-9 <= th <= hi + 1e-9
    cov = g.coverage(p, noz, wall=wall, n_t=32, n_z=48, yaws=(0.0, np.pi / 2))
    assert cov.covered_fraction() > 0.97
    bands = cov.zone_band_coverage(g.zone_bands(g.Anthropometry()))
    assert bands["pernas"] > 0.95 and bands["torso"] > 0.9 and bands["ombros"] > 0.9


def test_flux_conservation_single_nozzle():
    """Um cone apontado para um plano perpendicular: a integral do fluxo no plano = q."""
    a = np.deg2rad(30)
    q, d = 1.0, 0.4
    n = g.Nozzle("torso", 0, np.zeros(3), np.array([1.0, 0, 0]), 2 * a, q)
    yy, zz = np.meshgrid(np.linspace(-0.3, 0.3, 801), np.linspace(-0.3, 0.3, 801))
    P = np.stack([np.full(yy.size, d), yy.ravel(), zz.ravel()], 1)
    V = P - n.pos
    r = np.linalg.norm(V, axis=1)
    cosg = V[:, 0] / r
    Om = TAU * (1 - np.cos(a))
    f = np.where(cosg >= np.cos(a), q / (Om * r**2) * cosg, 0)
    dA = (0.6 / 800) ** 2
    assert abs(f.sum() * dA - q) < 0.01 * q


def test_zone_groups_respect_capacity():
    flows = dict(teto=7.5, ombros=4, torso=7, pernas=11, diagonais=3)
    groups, loads, big = g.zone_groups(flows, 15.0)
    assert not big and max(loads) <= 15.0
    assert sorted(z for gr in groups for z in gr) == sorted(flows)


@pytest.mark.parametrize("n", [1, 2])
def test_line_of_sight_threshold_exact(n):
    """Justeza DETERMINISTICA do limiar (revisao M6): a reta critica (pela quina externa da boca,
    tangente ao circulo rho) e construida explicitamente; com 0,99 Lambda* ela passa livre e chega
    ao disco, com 1,01 Lambda* ela e bloqueada pela parede."""
    w0 = g.SpiralWall(g.design(n, "spiral"))
    p = w0.p
    ri = p.R + p.t
    ro = ri + p.corridor_width
    rho = 0.97 * p.R - 1e-4
    lam = w0.sight_threshold(0.97 * p.R)

    def critical_ray_free(fac):
        w = _with_corridor(w0, fac * lam)
        C0 = ro * np.array([np.cos(w.psi_end), np.sin(w.psi_end)])
        al = w.psi_end - np.arccos(rho / ro)
        Tp = rho * np.array([np.cos(al), np.sin(al)])
        d = (Tp - C0) / np.linalg.norm(Tp - C0)
        A, B = C0 * (1 - 1e-6) - 6 * d, Tp     # 1 um para dentro do corredor: nao tocar a quina no extremo
        poly = w.wall_polygon(6000)
        return not g._segments_intersect(A[None], B[None], poly[:-1], poly[1:]).any()
    assert critical_ray_free(0.99)
    assert not critical_ray_free(1.01)

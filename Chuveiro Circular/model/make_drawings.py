"""
make_drawings.py -- gera os desenhos técnicos (SVG) e as tabelas de bicos das 4 configurações.

    cd blueprint/model && python make_drawings.py            # tudo
    python make_drawings.py espiral_1p                        # só uma

Saídas em blueprint/drawings/:
    <cfg>_planta.svg        vista superior cotada
    <cfg>_planificada.svg   parede desenvolvida (linha média) com furação dos bicos
    <cfg>_corte.svg         corte vertical A-A pelas estações (elevação), jatos e silhueta
    <cfg>_cobertura.svg     mapa de fluxo médio (usuário girando) no corpo desenrolado
    data/<cfg>_bicos.csv    tabela de bicos (posição, direção, cone, vazão, coordenada na chapa)
    data/resumo.json        dimensões, contagens por zona, métricas de cobertura
"""
from __future__ import annotations

import csv
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Arc, Circle, Polygon  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import geometry as g  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "drawings")
TAU = 2 * np.pi
INK, INK2, GRID = "#191919", "#666666", "#d0d0d0"
WALL_FILL = "#c8c8c8"
# paleta categórica validada (ordem fixa) + marcador por zona (codificação secundária)
ZCOL = dict(teto="#257de0", ombros="#f47230", torso="#00b894", pernas="#f2a600", diagonais="#ee7fac")
ZMARK = dict(teto="o", ombros="^", torso="s", pernas="D", diagonais="v")
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "svg.fonttype": "none",
                     "axes.edgecolor": INK2, "text.color": INK})


# ------------------------------------------------------------------ helpers de cota
def dim_linear(ax, p1, p2, off, text, fs=7.5):
    p1, p2 = np.asarray(p1, float), np.asarray(p2, float)
    d = p2 - p1
    n = np.array([-d[1], d[0]]) / np.linalg.norm(d)
    a, b = p1 + off * n, p2 + off * n
    for p, q in ((p1, a), (p2, b)):
        ax.plot(*np.c_[p + 0.01 * np.sign(off) * n, q + 0.015 * np.sign(off) * n], color=INK2, lw=0.4)
    ax.annotate("", a, b, arrowprops=dict(arrowstyle="<|-|>", color=INK, lw=0.6, mutation_scale=7,
                                          shrinkA=0, shrinkB=0))
    m = 0.5 * (a + b) + 0.025 * np.sign(off) * n
    ang = np.degrees(np.arctan2(d[1], d[0]))
    if ang > 90 or ang < -90:
        ang += 180
    ax.text(*m, text, ha="center", va="center", rotation=ang, fontsize=fs,
            bbox=dict(fc="white", ec="none", pad=0.6))


def dim_radial(ax, c, r, ang, text, r0=0.0):
    e = np.array([np.cos(ang), np.sin(ang)])
    ax.annotate("", c + r * e, c + r0 * e, arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.6,
                                                           mutation_scale=7, shrinkA=0, shrinkB=0))
    m = c + (r0 + 0.55 * (r - r0)) * e
    ax.text(*m, text, ha="center", va="center", fontsize=7.5, bbox=dict(fc="white", ec="none", pad=0.6))


def dim_angle(ax, c, r, a0, a1, text):
    ax.add_patch(Arc(c, 2 * r, 2 * r, theta1=np.degrees(a0), theta2=np.degrees(a1), color=INK, lw=0.6))
    for a in (a0, a1):
        e = np.array([np.cos(a), np.sin(a)])
        ax.plot(*np.c_[c, c + (r + 0.04) * e], color=INK2, lw=0.4, ls=(0, (6, 2, 1, 2)))
    am = 0.5 * (a0 + a1)
    ax.text(*(c + (r + 0.09) * np.array([np.cos(am), np.sin(am)])), text, ha="center", va="center",
            fontsize=7.5, bbox=dict(fc="white", ec="none", pad=0.6))


def title_block(fig, name, view, lines):
    fig.text(0.01, 0.985, f"{name.replace('_', ' ').upper()}  |  {view}", fontsize=11, weight="bold",
             va="top")
    fig.text(0.01, 0.955, "   ".join(lines), fontsize=7.5, color=INK2, va="top")
    fig.text(0.99, 0.01, "cotas em m (ângulos em graus)  |  modelo: blueprint/model/geometry.py",
             fontsize=6.5, color=INK2, ha="right")


def zone_legend(ax, noz, loc="lower right"):
    zs = g.zone_summary(noz)
    hs = [ax.scatter([], [], s=28, marker=ZMARK[z], c=ZCOL[z], edgecolors=INK, linewidths=0.4,
                     label=f"{z}: {zs[z][0]} bicos, {zs[z][1]:.1f} L/min") for z in g.ZONES]
    ax.legend(handles=hs, loc=loc, fontsize=7, frameon=True, framealpha=0.95, title="zonas",
              title_fontsize=7.5)


# ------------------------------------------------------------------ planta
def draw_plan(name, p, wall, noz, fname):
    fig, ax = plt.subplots(figsize=(11, 8.5))
    A = wall.areas()
    an = g.Anthropometry()
    ax.add_patch(Polygon(wall.wall_polygon(1500), closed=True, fc=WALL_FILL, ec=INK, lw=0.8,
                         hatch="////"))
    c0 = np.zeros(2)
    ax.plot([-0.08, 0.08], [0, 0], color=INK2, lw=0.5)
    ax.plot([0, 0], [-0.08, 0.08], color=INK2, lw=0.5)
    st = g.stations(p, wall)
    for k, c in enumerate(st):
        ax.add_patch(Circle(c, an.elbow_radius - an.clearance, fill=False, ls="--", lw=0.6, ec=INK2))
        ax.add_patch(Circle(c, an.shoulder_breadth / 2, fill=False, ls=":", lw=0.6, ec=INK2))
        ax.text(*(c + np.array([0, -0.06])), f"P{k + 1}", ha="center", fontsize=8, color=INK2)
    # bicos (projeção)
    for iz, z in enumerate(g.ZONES):
        P = []
        for n in noz:
            if n.zone != z:
                continue
            xy = n.pos[:2].copy()
            if n.theta is not None:   # deslocamento radial só gráfico, p/ não empilhar anéis
                xy *= (p.R - 0.03 - 0.045 * (iz - 1)) / np.linalg.norm(xy)
            P.append(xy)
        P = np.array(P)
        ax.scatter(P[:, 0], P[:, 1], s=22, marker=ZMARK[z], c=ZCOL[z], edgecolors=INK,
                   linewidths=0.4, zorder=5)
    spec = g.NozzleSpec()
    for c in st:
        ax.add_patch(Circle(c, spec.ring_radius, fill=False, ls="-.", lw=0.5, ec=ZCOL["teto"]))
    if p.variant == "spiral":
        th_open = wall.theta_s
        ri, ro = p.R + p.t, p.R + p.t + p.corridor_width
        dim_radial(ax, c0, p.R, np.deg2rad(200), f"R = {p.R:.2f}")
        am = wall.psi_end - 0.25
        e = np.array([np.cos(am), np.sin(am)])
        ax.annotate("", ro * e, ri * e, arrowprops=dict(arrowstyle="<|-|>", lw=0.6, color=INK,
                                                        mutation_scale=7, shrinkA=0, shrinkB=0))
        ax.text(*(0.5 * (ri + ro) * e + 0.06 * np.array([-e[1], e[0]])), f"w = {p.corridor_width:.2f}",
                ha="center", va="center", fontsize=7.5, rotation=np.degrees(am) % 180 - 0,
                bbox=dict(fc="white", ec="none", pad=0.6))
        dim_angle(ax, c0, 0.30, 0.0, wall.theta_s, f"θs = {np.degrees(wall.theta_s):.1f}°")
        dim_angle(ax, c0, 0.5 * (ri + ro) + 0.12, wall.theta_s, wall.psi_end,
                  f"Λ = {np.degrees(wall.psi_end - wall.theta_s):.1f}°")
        # junções G2
        for ph, lab in zip(wall.junctions(), ("J1 (G2)", "J2 (G2)")):
            q = wall.point(ph)
            ax.plot(*q, "o", ms=4, mfc="white", mec=INK, zorder=6)
            ax.text(*(q * 1.0 + 0.07 * q / np.linalg.norm(q)), lab, fontsize=7, ha="center")
        tip = wall.point(wall.phi1)
        lip = wall.point(wall.phi0)
        ax.text(*(lip * 0.8), "lábio", fontsize=7, ha="center", color=INK2)
        e_m = np.array([np.cos(wall.psi_end), np.sin(wall.psi_end)])
        tm = np.array([-e_m[1], e_m[0]])
        mouth = 0.5 * (ri + ro) * e_m
        ax.annotate("ENTRADA", mouth + 0.05 * tm, mouth + 0.45 * tm, ha="center", fontsize=9,
                    weight="bold", arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.0))
        # trajeto de entrada (linha média do corredor)
        ph = np.linspace(wall.psi_end + 0.15, wall.theta_s, 100)
        rm = 0.5 * (ri + ro)
        ax.plot(rm * np.cos(ph), rm * np.sin(ph), color=INK2, lw=0.6, ls=(0, (2, 2)))
        x0, x1, y0, y1 = A["bbox"]
        sub = (f"varredura total {np.degrees(wall.total_turning):.1f}°, L(linha média) = "
               f"{wall.arc_length():.3f} m, ρmin = {1 / wall.curvature(np.linspace(wall.phi0, wall.phi1, 3000)).max():.2f} m")
        lines = [f"R={p.R:.2f}", f"t={p.t:.3f}", f"w={p.corridor_width:.2f}",
                 f"θs={np.degrees(wall.theta_s):.1f}°", f"Λ={np.degrees(wall.psi_end - wall.theta_s):.1f}°",
                 f"A_int={A['interior']:.2f} m²", f"A_corr={A['corridor']:.2f} m²",
                 f"pegada={A['footprint']:.2f} m²", f"blend: 1/r, S{p.blend_order}"]
    else:
        a0, a1 = wall.leaf(0.0)
        b0, b1 = wall.leaf(1.0)
        th = np.linspace(a0, a1, 200)
        ax.plot(wall.R_track * np.cos(th), wall.R_track * np.sin(th), color=INK, lw=2.4,
                solid_capstyle="butt", label="folha (fechada)")
        th = np.linspace(b0, b1, 200)
        ax.plot((wall.R_track + 0.03) * np.cos(th), (wall.R_track + 0.03) * np.sin(th), color=INK2,
                lw=1.2, ls="--")
        ax.text(*((wall.R_track + 0.12) * np.array([np.cos(0.5 * (b0 + b1)), np.sin(0.5 * (b0 + b1))])),
                "folha aberta", fontsize=7, color=INK2, ha="center")
        th = np.linspace(0, TAU, 400)
        ax.plot((wall.R_track) * np.cos(th), (wall.R_track) * np.sin(th), color=INK2, lw=0.3, ls=":")
        dim_radial(ax, c0, p.R, np.deg2rad(200), f"R = {p.R:.2f}")
        q0 = p.R * np.array([1, 0.0])
        q1 = p.R * np.array([np.cos(wall.theta_d), np.sin(wall.theta_d)])
        dim_linear(ax, q0, q1, -0.12, f"vão {p.door_width:.2f}")
        dim_angle(ax, c0, 0.3, 0, wall.theta_d, f"θd = {np.degrees(wall.theta_d):.1f}°")
        md = (wall.R_track + 0.25) * np.array([np.cos(wall.theta_d / 2), np.sin(wall.theta_d / 2)])
        ax.text(*md, "ENTRADA", fontsize=9, weight="bold", ha="center")
        x0, x1, y0, y1 = A["bbox"]
        sub = f"trilho Rt = {wall.R_track:.3f} m, folha {np.degrees(wall.leaf_angle):.1f}° = {wall.R_track * wall.leaf_angle:.3f} m (transpasse {p.door_overlap:.2f} m/lado)"
        lines = [f"R={p.R:.2f}", f"t={p.t:.3f}", f"vão={p.door_width:.2f}",
                 f"θd={np.degrees(wall.theta_d):.1f}°", f"A_int={A['interior']:.2f} m²",
                 f"pegada Ø{2 * (wall.R_track + p.door_thickness / 2):.2f}"]
    pad = 0.18
    dim_linear(ax, (x0, y0), (x1, y0), -pad, f"{x1 - x0:.3f}")
    dim_linear(ax, (x1, y0), (x1, y1), -pad, f"{y1 - y0:.3f}")
    zone_legend(ax, noz, loc="upper left")
    ax.text(0.99, 0.01, "marcadores de parede deslocados radialmente por zona (só legibilidade)\n-- cotovelos abertos (Ø %.2f)   ··· ombros (Ø %.2f)   -.- anel do teto\n%s"
            % (an.elbow_span, an.shoulder_breadth, sub), transform=ax.transAxes, ha="right",
            va="bottom", fontsize=7, color=INK2)
    ax.set_aspect("equal")
    m = 0.45
    ax.set_xlim(x0 - m, x1 + m)
    ax.set_ylim(y0 - m, y1 + m)
    ax.axis("off")
    title_block(fig, name, "PLANTA (vista superior)", lines)
    fig.savefig(fname, bbox_inches="tight")
    plt.close(fig)


# ------------------------------------------------------------------ planificada
def draw_developed(name, p, wall, noz, fname):
    L = wall.arc_length()
    Hw = p.wall_height
    fig_h = 4.8 if p.variant == "spiral" else 6.2
    fig, ax = plt.subplots(figsize=(max(8, 1.25 * L + 2), fig_h))
    ax.add_patch(Polygon([(0, 0), (L, 0), (L, Hw), (0, Hw)], closed=True, fc="#f4f4f4", ec=INK, lw=0.9))
    if p.variant == "spiral":
        j0, j1 = wall.junctions()
        s0, s1 = wall.arc_length(None, j0), wall.arc_length(None, j1)
        for s, lab in ((s0, "J1 círculo→espiral (G2)"), (s1, "J2 espiral→volta externa (G2)")):
            ax.plot([s, s], [0, Hw], color=INK2, lw=0.6, ls=(0, (6, 2, 1, 2)))
            ax.text(s + 0.02, Hw - 0.05, lab, rotation=90, va="top", fontsize=6.5, color=INK2)
        segs = wall.segment_lengths()
        xs = [0, s0, s1, L]
        for (a, b), (k, v) in zip(zip(xs[:-1], xs[1:]), segs.items()):
            dim_linear(ax, (a, Hw), (b, Hw), 0.12, f"{ {'circle': 'cilindro', 'transition': 'transição', 'outer': 'volta externa'}[k]} {v:.3f}")
        ax.text(s0 / 2, -0.17, "face com bicos = face côncava (interior)", ha="center", fontsize=7, color=INK2)
    dim_linear(ax, (0, 0), (L, 0), -0.32, f"L (linha média) = {L:.3f}   |  face int. {wall.face_lengths()[0]:.3f}  ext. {wall.face_lengths()[2]:.3f}")
    dim_linear(ax, (0, 0), (0, Hw), 0.25, f"h = {Hw:.2f}")
    wn = [n for n in noz if n.s_dev is not None]
    heights = sorted({round(n.pos[2], 4) for n in wn})
    for z in heights:
        ss = np.sort([n.s_dev for n in wn if abs(n.pos[2] - z) < 1e-3])
        extra = f"  {len(ss)}× passo {np.mean(np.diff(ss)):.3f}, 1º s={ss[0]:.3f}" if len(ss) > 1 else f"  1× s={ss[0]:.3f}"
        ax.plot([L, L + 0.06], [z, z], color=INK2, lw=0.4)
        ax.text(L + 0.08, z, f"z={z:.3f}{extra}", va="center", fontsize=6.5, color=INK2)
    for zname in g.ZONES:
        P = np.array([(n.s_dev, n.pos[2]) for n in wn if n.zone == zname])
        if len(P):
            ax.scatter(P[:, 0], P[:, 1], s=30, marker=ZMARK[zname], c=ZCOL[zname], edgecolors=INK,
                       linewidths=0.4, zorder=5)
    if p.variant == "cylinder":
        # folha da porta desenhada abaixo, mesma escala
        Ll = wall.R_track * wall.leaf_angle
        y0 = -Hw - 0.6
        ax.add_patch(Polygon([(0, y0), (Ll, y0), (Ll, y0 + Hw), (0, y0 + Hw)], closed=True,
                             fc="#eaf2fb", ec=INK, lw=0.9))
        ax.text(Ll / 2, y0 + Hw / 2, f"FOLHA CURVA (vidro {p.door_thickness * 1000:.0f} mm)\nraio {wall.R_track:.3f}, arco {np.degrees(wall.leaf_angle):.1f}°\nsem bicos",
                ha="center", va="center", fontsize=7.5)
        dim_linear(ax, (0, y0), (Ll, y0), -0.15, f"{Ll:.3f}")
        ax.set_ylim(y0 - 0.45, Hw + 0.4)
    else:
        ax.set_ylim(-0.6, Hw + 0.4)
    zs = g.zone_summary(noz)
    hs = [ax.scatter([], [], s=28, marker=ZMARK[z], c=ZCOL[z], edgecolors=INK, linewidths=0.4,
                     label=f"{z}: {zs[z][0]} bicos, {zs[z][1]:.1f} L/min") for z in g.ZONES]
    ax.legend(handles=hs, loc="upper center", bbox_to_anchor=(0.5, 0.02), ncol=5, fontsize=7,
              frameon=False)
    ax.set_xlim(-0.45, L + 1.6)
    ax.set_aspect("equal")
    ax.axis("off")
    title_block(fig, name, "PAREDE PLANIFICADA (linha neutra) com furação",
                [f"s = 0 na ponta {'interna (lábio)' if p.variant == 'spiral' else 'do vão (θ = θd)'}",
                 "coordenadas dos furos: (s, z) na linha média", f"{len(wn)} furos de parede"])
    fig.savefig(fname, bbox_inches="tight")
    plt.close(fig)


# ------------------------------------------------------------------ corte
def draw_section(name, p, wall, noz, fname):
    an = g.Anthropometry()
    body = g.BodyModel(an)
    st = g.stations(p, wall)
    th = wall.opening_direction() + np.pi / 2           # plano de corte passa pelas estações
    e = np.array([np.cos(th), np.sin(th)])
    fig, ax = plt.subplots(figsize=(9, 8))
    # parede cortada nos dois lados
    for sgn in (+1, -1):
        x0 = sgn * p.R
        x1 = sgn * (p.R + p.t)
        ax.add_patch(Polygon([(x0, 0), (x1, 0), (x1, p.wall_height), (x0, p.wall_height)],
                             closed=True, fc=WALL_FILL, ec=INK, hatch="////", lw=0.8))
    ax.plot([-p.R - 0.4, p.R + 0.4], [0, 0], color=INK, lw=1.2)
    # silhuetas
    zt, at, bt = body.profile()
    for c in st:
        xc = c @ e
        ax.fill(np.r_[xc + at, (xc - at)[::-1]], np.r_[zt, zt[::-1]], fc="#eeeeee", ec=INK2, lw=0.6)
    # bicos: projeção no plano; jatos (eixo + geratrizes) dos que estão a < 35° do plano
    for n in noz:
        x = n.pos[:2] @ e
        ax.scatter(x, n.pos[2], s=26, marker=ZMARK[n.zone], c=ZCOL[n.zone], edgecolors=INK,
                   linewidths=0.4, zorder=6)
        near = abs(np.cross(np.r_[e, 0], n.pos / max(np.linalg.norm(n.pos[:2]), 1e-9))[2]) < np.sin(np.deg2rad(35)) if n.theta is not None else abs(n.pos[:2] @ np.array([-e[1], e[0]])) < 0.05
        if not near:
            continue
        u2 = np.array([n.dir[:2] @ e, n.dir[2]])
        if np.linalg.norm(u2) < 1e-6:
            continue
        u2 /= np.linalg.norm(u2)
        Ljet = 0.45
        for da in (-n.alpha / 2, 0, n.alpha / 2):
            R2 = np.array([[np.cos(da), -np.sin(da)], [np.sin(da), np.cos(da)]])
            v = R2 @ u2
            ax.plot([x, x + Ljet * v[0]], [n.pos[2], n.pos[2] + Ljet * v[1]], color=ZCOL[n.zone],
                    lw=0.9 if da == 0 else 0.4, ls="-" if da == 0 else "--", alpha=0.9)
    ax.plot([-p.R, p.R], [p.ceiling_z, p.ceiling_z], color=ZCOL["teto"], lw=0.8, ls="-.")
    xr = p.R + p.t
    marks = [(p.wall_height, "topo parede"), (p.ceiling_z, "plano teto"), (an.stature, "estatura"),
             (an.z_eye, "olhos"), (an.z_acromion, "acrômio"), (an.z_hip, "quadril"), (an.z_knee, "joelho")]
    for k, (z, lab) in enumerate(marks):
        x = xr + 0.12 + 0.0 * k
        ax.plot([p.R + p.t + 0.02, x + 0.03], [z, z], color=INK2, lw=0.3)
        ax.text(x + 0.05, z, f"{z:.3f}  {lab}", va="center", fontsize=6.5, color=INK2)
    dim_linear(ax, (-p.R, 0), (p.R, 0), -0.12, f"Ø int. {2 * p.R:.2f}")
    if p.n_people == 2:
        dim_linear(ax, (st[1] @ e, an.stature + 0.08), (st[0] @ e, an.stature + 0.08), 0.04,
                   f"2s = {2 * p.station_offset:.3f}")
    zs = g.zone_summary(noz)
    hs = [ax.scatter([], [], s=28, marker=ZMARK[z], c=ZCOL[z], edgecolors=INK, linewidths=0.4,
                     label=f"{z}: {zs[z][0]} bicos, {zs[z][1]:.1f} L/min") for z in g.ZONES]
    ax.legend(handles=hs, loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=3, fontsize=7,
              frameon=False)
    ax.set_aspect("equal")
    ax.set_xlim(-p.R - 0.5, p.R + 0.9)
    ax.set_ylim(-0.35, p.wall_height + 0.2)
    ax.axis("off")
    title_block(fig, name, "CORTE A-A (elevação pelas estações)",
                [f"jatos desenhados: bicos a < 35° do plano de corte", "cone: eixo (—) e geratrizes (--)",
                 f"H usuário {an.stature:.2f}"])
    fig.savefig(fname, bbox_inches="tight")
    plt.close(fig)


# ------------------------------------------------------------------ cobertura
def draw_coverage(name, p, wall, noz, cov, lam, fname):
    an = g.Anthropometry()
    f, w, z = cov.rotation_averaged(lam)
    body = g.BodyModel(an)
    nt, nz = 48, 72
    nb = p.n_people
    f = f.reshape(nb, nt, nz)
    fig, axs = plt.subplots(1, nb, figsize=(4.2 * nb + 1.2, 6), squeeze=False)
    vmax = np.percentile(f, 97)
    for k in range(nb):
        ax = axs[0, k]
        im = ax.imshow(f[k].T, origin="lower", aspect="auto", cmap="Blues", vmin=0, vmax=vmax,
                       extent=[0, 360, 0, an.stature])
        ax.set_xlabel("ângulo no corpo t (°)  [0 = lado direito, 90 = frente]")
        ax.set_ylabel("z (m)")
        ax.set_title(f"P{k + 1}: fluxo médio girando (mm/min)", fontsize=8.5)
        for zz, lab in ((an.z_hip, "quadril"), (an.z_acromion, "acrômio")):
            ax.axhline(zz, color=INK2, lw=0.4, ls=":")
            ax.text(2, zz + 0.01, lab, fontsize=6.5, color=INK)
    fig.colorbar(im, ax=axs[0, -1], label="L/(min·m²) = mm/min")
    m = g.body_mask(cov, an)
    fig.suptitle(f"{name}: cobertura {100 * cov.covered_fraction():.1f}% da área | CU (corpo, girando) "
                 f"nominal {cov.christiansen_rot(mask=m):.2f} → balanceado {cov.christiansen_rot(lam, mask=m):.2f}"
                 f"\nλ zonas (balanceado) = " + ", ".join(f"{z} {l:.2f}" for z, l in zip(g.ZONES, lam)),
                 fontsize=8.5)
    fig.savefig(fname, bbox_inches="tight")
    plt.close(fig)


# ------------------------------------------------------------------ main
def run(names):
    os.makedirs(os.path.join(OUT, "data"), exist_ok=True)
    resumo = {}
    rpath = os.path.join(OUT, "data", "resumo.json")
    if os.path.exists(rpath):
        resumo = json.load(open(rpath))
    an = g.Anthropometry()
    for name in names:
        p, wall, noz = g.build(name)
        cov = g.coverage(p, noz, wall=wall)
        zs = g.zone_summary(noz)
        zf = {k: v[1] for k, v in zs.items()}
        m = g.body_mask(cov, an)
        lam, cu0, cu1 = g.balance_zone_flows(cov, zf, m)
        draw_plan(name, p, wall, noz, os.path.join(OUT, f"{name}_planta.svg"))
        draw_developed(name, p, wall, noz, os.path.join(OUT, f"{name}_planificada.svg"))
        draw_section(name, p, wall, noz, os.path.join(OUT, f"{name}_corte.svg"))
        draw_coverage(name, p, wall, noz, cov, lam, os.path.join(OUT, f"{name}_cobertura.svg"))
        rows = g.nozzle_table(noz)
        with open(os.path.join(OUT, "data", f"{name}_bicos.csv"), "w", newline="") as fh:
            wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
            wr.writeheader()
            for r in rows:
                wr.writerow({k: (f"{v:.4f}" if isinstance(v, float) else v) for k, v in r.items()})
        groups = {str(Q): g.zone_groups(zf, Q) for Q in (15.0, 24.0, 33.0)}
        resumo[name] = dict(
            params={k: (float(v) if isinstance(v, (float, np.floating)) else v)
                    for k, v in p.__dict__.items()},
            wall={k: float(v) for k, v in wall.summary().items()},
            zones={z: dict(n=n, Q_lpm=q, lambda_balanced=float(l)) for (z, (n, q)), l in zip(zs.items(), lam)},
            n_total=len(noz), Q_all_nominal=float(sum(zf.values())),
            coverage=dict(covered=cov.covered_fraction(), CU_inst_all=cov.christiansen(),
                          CU_inst_body=cov.christiansen(mask=m),
                          CU_rot_body=cov.christiansen_rot(mask=m),
                          CU_rot_body_balanced=cov.christiansen_rot(lam, mask=m),
                          band=cov.zone_band_coverage(g.zone_bands(an))),
            zone_groups={Q: dict(groups=gr, loads=ld, over_capacity=big) for Q, (gr, ld, big) in groups.items()},
        )
        if p.n_people == 2:
            zst = {f"{n.zone}@P{n.station + 1}": 0.0 for n in noz}
            for n in noz:
                zst[f"{n.zone}@P{n.station + 1}"] += n.q
            resumo[name]["zones_by_station_Q"] = zst
            resumo[name]["zone_groups_by_station"] = {
                str(Q): dict(zip(("groups", "loads", "over_capacity"), g.zone_groups(zst, Q)))
                for Q in (15.0, 24.0, 33.0)}
        if p.variant == "spiral":
            resumo[name]["visible_ray_fraction"] = g.visible_rays(wall, 20000)
        print(f"{name}: ok  ({len(noz)} bicos)")
    with open(rpath, "w") as fh:
        json.dump(resumo, fh, indent=1, ensure_ascii=False, default=float)


if __name__ == "__main__":
    run(sys.argv[1:] or list(g.CONFIGS))

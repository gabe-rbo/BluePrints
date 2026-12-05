"""
draw_dosador.py -- gera os desenhos SVG do dosador em drawings/dosador/.
    python draw_dosador.py
Saídas: dosador_corte.svg, dosador_explodida.svg, agulha_perfil.svg,
        curva_dose.svg, arranjo_hidraulico.svg
Desenhos esquemáticos em escala aproximada (cotas em mm são as de projeto).
"""
from __future__ import annotations

import math
import os

import numpy as np

from dosing import (GroovedNeedleDoser, DoserDesign, cone_annulus_area, vgroove_area, LMIN)

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "drawings", "dosador")
INK, INK2, GRID = "#191919", "#666666", "#d9d9d9"
S1, S2, S3 = "#257de0", "#f47230", "#00b894"      # slots categóricos 1-3 (paleta validada)
WATER, ADD, STEEL, POLY, ELAST = "#cfe3f7", "#fde3c8", "#c8ccd2", "#e9e4d8", "#3a3a3a"

STYLE = f"""<style>
text{{font-family:Helvetica,Arial,sans-serif;fill:{INK};font-size:12px}}
.s{{font-size:10px;fill:{INK2}}} .t{{font-size:16px;font-weight:bold}} .b{{font-weight:bold}} .m{{font-family:Menlo,Consolas,monospace;font-size:10px;fill:{INK2}}}
.ln{{stroke:{INK};stroke-width:1.2;fill:none}} .thin{{stroke:{INK2};stroke-width:0.7;fill:none}}
.dash{{stroke:{INK2};stroke-width:0.8;fill:none;stroke-dasharray:4 3}}
.hatch{{fill:url(#h)}}
</style>
<defs><pattern id="h" width="6" height="6" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">
<line x1="0" y1="0" x2="0" y2="6" stroke="{INK2}" stroke-width="0.8"/></pattern>
<marker id="a" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">
<path d="M0,0 L10,5 L0,10 z" fill="{INK}"/></marker></defs>"""


class SVG:
    def __init__(self, w, h, title):
        self.w, self.h, self.items = w, h, []
        self.items.append(f'<rect x="0" y="0" width="{w}" height="{h}" fill="#ffffff"/>')
        self.text(20, 30, title, cls="t")

    def add(self, s):
        self.items.append(s)

    def rect(self, x, y, w, h, fill="none", stroke=INK, sw=1.2, rx=0, extra=""):
        self.add(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="{rx}" '
                 f'fill="{fill}" stroke="{stroke}" stroke-width="{sw}" {extra}/>')

    def line(self, x1, y1, x2, y2, cls="ln", arrow=False):
        m = ' marker-end="url(#a)"' if arrow else ""
        self.add(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" class="{cls}"{m}/>')

    def poly(self, pts, fill="none", stroke=INK, sw=1.2, close=True):
        p = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        tag = "polygon" if close else "polyline"
        self.add(f'<{tag} points="{p}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')

    def circle(self, x, y, r, fill="none", stroke=INK, sw=1.2):
        self.add(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r:.1f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')

    def text(self, x, y, s, cls="", anchor="start"):
        c = f' class="{cls}"' if cls else ""
        s = str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
        self.add(f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" xml:space="preserve"{c}>{s}</text>')

    def balloon(self, n, x, y, tx, ty):
        self.line(tx, ty, x, y, cls="thin")
        self.circle(tx, ty, 9, fill="#ffffff")
        self.text(tx, ty + 4, str(n), cls="b", anchor="middle")

    def save(self, name):
        os.makedirs(OUT, exist_ok=True)
        body = "\n".join(self.items)
        svg = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{self.w}" height="{self.h}" '
               f'viewBox="0 0 {self.w} {self.h}">\n{STYLE}\n{body}\n</svg>\n')
        with open(os.path.join(OUT, name), "w", encoding="utf-8") as f:
            f.write(svg)


BOM_SHORT = [
    (1, "Tampa baioneta PP + purgador de ar (parafuso inox + O-ring FKM)"),
    (2, "Casco: tubo inox 316L Ø90×1,5 × 280 mm (PN6)"),
    (3, "Bolsa (liner) LLDPE/EVA 1,5 L com bocal PP Ø20"),
    (4, "Flange-bloco inferior PP-H/PVDF (ou 316L usinado)"),
    (5, "Entrada de água do casco + retenção de esfera PTFE Ø4"),
    (6, "Câmara A (aditivo) + obturador com O-ring FKM de face"),
    (7, "Lâmina-sede 316L 0,10 mm, furo Ø4,00 H6 (aresta viva)"),
    (8, "Agulha Ø4 h5 316L com ranhura V 90° perfilada (δ ≤ 0,70 mm)"),
    (9, "Mola de fechamento inox 302, F0 ≈ 12 N (vence O-ring de face)"),
    (10, "Haste + 2 O-rings FKM 4×1,5 (vedação dinâmica)"),
    (11, "Came arquimediano POM-C (seco), 0,115 mm/grau"),
    (12, "Alavanca 'chopeira' 316L/madeira, raio 60 mm, mola torsional"),
    (13, "Catraca 5° + lingueta + pistão de trava Ø16 (p montante)"),
    (14, "Válvula-lançadeira FLUSH (bolsa→A / água→A), mola"),
    (15, "Linha de injeção PTFE/PFA 4×6 mm"),
    (16, "Retenção dupla de esfera PTFE (crack ≈ 56 Pa cada)"),
    (17, "Venturi 316L DN15, garganta Ø5,76 (β = 0,38)"),
    (18, "Tomada de alta (montante) → casco, tubo 4×6"),
    (19, "Misturador estático PP 6 elementos Ø12"),
    (20, "Quebra-vácuo atmosférico (AVB) DN15 no ponto alto"),
]


# -----------------------------------------------------------------------------
def corte():
    k = 2.0                  # px/mm
    X0, Y0 = 330, 70         # topo do casco (centro x)
    s = SVG(1100, 1140, "Dosador mecânico 'keg' + venturi + agulha ranhurada — CORTE A-A (esquemático, ~1:2)")
    R = 45 * k
    # tampa
    s.rect(X0 - 52 * k, Y0, 104 * k, 16 * k, fill=POLY)
    s.rect(X0 + 25 * k, Y0 - 8 * k, 8 * k, 8 * k, fill=STEEL)           # purgador
    s.balloon(1, X0 + 29 * k, Y0 - 4 * k, X0 + 120 * k, Y0 - 6 * k)
    # casco
    top, bot = Y0 + 16 * k, Y0 + 296 * k
    s.rect(X0 - R, top, 2 * R, bot - top, fill=WATER)
    s.rect(X0 - R, top, 1.5 * k * 2, bot - top, fill=STEEL, sw=0.6)
    s.rect(X0 + R - 3 * k, top, 3 * k, bot - top, fill=STEEL, sw=0.6)
    s.balloon(2, X0 + R, top + 120 * k, X0 + 120 * k, top + 110 * k)
    # bolsa
    s.add(f'<path d="M{X0-36*k:.1f},{top+10*k:.1f} Q{X0:.1f},{top+2*k:.1f} {X0+36*k:.1f},{top+10*k:.1f} '
          f'L{X0+38*k:.1f},{bot-22*k:.1f} Q{X0+20*k:.1f},{bot-6*k:.1f} {X0+10*k:.1f},{bot-4*k:.1f} '
          f'L{X0-10*k:.1f},{bot-4*k:.1f} Q{X0-20*k:.1f},{bot-6*k:.1f} {X0-38*k:.1f},{bot-22*k:.1f} Z" '
          f'fill="{ADD}" stroke="{INK}" stroke-width="1"/>')
    s.text(X0, top + 140 * k, "sabonete 1:4", anchor="middle", cls="b")
    s.text(X0, top + 150 * k, "(φ = 0,20)", anchor="middle", cls="s")
    s.text(X0 - R + 8, top + 20 * k, "água (p montante)", cls="s")
    s.balloon(3, X0 - 30 * k, top + 80 * k, X0 - 120 * k, top + 80 * k)
    # flange-bloco
    fb_t, fb_b = bot, bot + 40 * k
    s.rect(X0 - 60 * k, fb_t, 150 * k, 40 * k, fill=POLY)
    s.balloon(4, X0 - 55 * k, fb_t + 30 * k, X0 - 120 * k, fb_t + 30 * k)
    # bocal da bolsa -> câmara A
    s.rect(X0 - 8 * k, bot - 4 * k, 16 * k, 14 * k, fill=ADD)
    yA = fb_t + 20 * k
    s.rect(X0 - 3 * k, bot + 10 * k, 6 * k, 10 * k, fill=ADD, sw=0.8)
    s.rect(X0 - 6 * k, yA - 6 * k, 22 * k, 12 * k, fill=ADD)              # câmara A
    s.balloon(6, X0 + 2 * k, yA, X0 + 10 * k, fb_t - 40 * k)
    # obturador
    s.rect(X0 + 4 * k, yA - 5 * k, 3 * k, 10 * k, fill=STEEL)
    s.rect(X0 + 7 * k, yA - 4 * k, 1.5 * k, 2 * k, fill=ELAST, sw=0.3)
    s.rect(X0 + 7 * k, yA + 2 * k, 1.5 * k, 2 * k, fill=ELAST, sw=0.3)
    # mola (zigue-zague) à esquerda do obturador
    pts = [(X0 - 5 * k + i * 1.5 * k, yA + (3 if i % 2 else -3) * k) for i in range(7)]
    s.poly(pts, close=False, sw=1)
    s.balloon(9, X0 - 2 * k, yA + 3 * k, X0 - 40 * k, fb_t + 60 * k)
    # lâmina-sede
    xs = X0 + 16 * k
    s.rect(xs, yA - 9 * k, 1.2 * k, 18 * k, fill=STEEL)
    s.balloon(7, xs, yA - 9 * k, xs + 10 * k, fb_t - 22 * k)
    # câmara B + agulha + haste
    s.rect(xs + 1.2 * k, yA - 5 * k, 14 * k, 10 * k, fill=WATER)
    s.rect(X0 + 7 * k, yA - 2 * k, 66 * k, 4 * k, fill=STEEL)              # agulha/haste Ø4
    s.poly([(xs - 2 * k, yA - 2 * k), (xs + 8 * k, yA - 2 * k), (xs + 8 * k, yA - 0.6 * k)], fill=ADD, sw=0.6)
    s.balloon(8, xs + 4 * k, yA - 2 * k, xs + 30 * k, fb_t - 22 * k)
    for dx in (24, 28):
        s.rect(X0 + dx * k + 10 * k, yA - 3.5 * k, 1.5 * k, 1.5 * k, fill=ELAST, sw=0.3)
        s.rect(X0 + dx * k + 10 * k, yA + 2 * k, 1.5 * k, 1.5 * k, fill=ELAST, sw=0.3)
    s.balloon(10, X0 + 35 * k, yA + 3 * k, X0 + 50 * k, fb_b + 22 * k)
    # came + alavanca
    xc, yc = X0 + 82 * k, yA
    s.add(f'<path d="M{xc-6*k:.1f},{yc:.1f} A{8*k:.1f},{8*k:.1f} 0 1,1 {xc+2*k:.1f},{yc+8*k:.1f} '
          f'A{12*k:.1f},{12*k:.1f} 0 0,1 {xc-6*k:.1f},{yc:.1f} Z" fill="{POLY}" stroke="{INK}"/>')
    s.circle(xc + 2 * k, yc, 2 * k, fill=STEEL)
    s.balloon(11, xc + 6 * k, yc - 6 * k, xc + 40 * k, yc - 40 * k)
    # alavanca chopeira (desce em ângulo)
    ang = math.radians(20)
    lx, ly = xc + 2 * k + 55 * k * math.sin(ang), yc + 55 * k * math.cos(ang)
    s.add(f'<line x1="{xc+2*k:.1f}" y1="{yc:.1f}" x2="{lx:.1f}" y2="{ly:.1f}" stroke="{INK}" stroke-width="{6*k:.1f}" stroke-linecap="round"/>')
    s.add(f'<line x1="{xc+2*k:.1f}" y1="{yc:.1f}" x2="{lx:.1f}" y2="{ly:.1f}" stroke="#8a6a44" stroke-width="{4*k:.1f}" stroke-linecap="round"/>')
    s.balloon(12, lx, ly, lx + 50 * k, ly)
    # setores
    for th, lab in ((0, "OFF"), (8, "θ0"), (60, "MÁX"), (-25, "FLUSH")):
        a = math.radians(20 + th)
        x2, y2 = xc + 2 * k + 68 * k * math.sin(a), yc + 68 * k * math.cos(a)
        s.line(xc + 2 * k + 60 * k * math.sin(a), yc + 60 * k * math.cos(a), x2, y2, cls="thin")
        s.text(x2 + 6 * math.sin(a), y2 + 12 * math.cos(a) + 4, lab, cls="s", anchor="middle")
    s.text(xc + 45 * k, yc + 40 * k, "puxar p/ frente = dose (catraca 5°)", cls="s")
    s.text(xc + 45 * k, yc + 48 * k, "empurrar p/ trás = FLUSH (momentâneo)", cls="s")
    # catraca + pistão
    s.circle(xc + 2 * k, yc, 14 * k, stroke=INK2, sw=0.8)
    s.rect(xc + 12 * k, yc - 26 * k, 8 * k, 12 * k, fill=STEEL)
    s.balloon(13, xc + 16 * k, yc - 20 * k, xc + 60 * k, yc - 20 * k)
    # lançadeira FLUSH
    s.rect(X0 - 40 * k, yA - 12 * k, 30 * k, 8 * k, fill=STEEL, sw=0.8)
    s.balloon(14, X0 - 25 * k, yA - 8 * k, X0 - 120 * k, yA - 30 * k)
    # entrada de água do casco com retenção
    s.rect(X0 - 60 * k, fb_t + 26 * k, 20 * k, 5 * k, fill=WATER, sw=0.8)
    s.circle(X0 - 44 * k, fb_t + 28.5 * k, 2 * k, fill="#ffffff")
    s.balloon(5, X0 - 50 * k, fb_t + 30 * k, X0 - 120 * k, fb_t + 55 * k)
    # linha de injeção para baixo
    xi = xs + 8 * k
    s.rect(xi - 2 * k, yA + 5 * k, 4 * k, (fb_b - yA) + 100 * k, fill=ADD, sw=0.8)
    s.balloon(15, xi + 2 * k, fb_b + 30 * k, xi - 40 * k, fb_b + 45 * k)
    # venturi
    yv = fb_b + 120 * k
    xL, xR = X0 - 110 * k, X0 + 230 * k
    s.poly([(xL, yv - 7.5 * k), (xi - 25 * k, yv - 7.5 * k), (xi - 3 * k, yv - 2.9 * k), (xi + 3 * k, yv - 2.9 * k),
            (xi + 70 * k, yv - 7.5 * k), (xR, yv - 7.5 * k), (xR, yv + 7.5 * k), (xi + 70 * k, yv + 7.5 * k),
            (xi + 3 * k, yv + 2.9 * k), (xi - 3 * k, yv + 2.9 * k), (xi - 25 * k, yv + 7.5 * k), (xL, yv + 7.5 * k)],
           fill=WATER)
    s.balloon(17, xi + 30 * k, yv + 5 * k, xi + 30 * k, yv + 30 * k)
    # retenções de esfera na injeção
    for dy in (-16, -8):
        s.circle(xi, yv + dy * k - 2 * k, 2 * k, fill="#ffffff")
    s.balloon(16, xi + 2 * k, yv - 18 * k, xi + 40 * k, yv - 25 * k)
    s.line(xL - 30 * k, yv, xL, yv, arrow=True)
    s.text(xL - 30 * k, yv + 30, "do carretel de CIP (registro, EC e reguladores a montante)", cls="s")
    s.line(xR, yv, xR + 30 * k, yv, arrow=True)
    s.text(xR - 20 * k, yv + 26 * k, "→ misturador estático (19) → AVB (20) → arcos do torso", cls="s")
    # tomada de alta
    xt = xL + 20 * k
    s.poly([(xt, yv - 7.5 * k), (xt, fb_t + 28.5 * k), (X0 - 60 * k, fb_t + 28.5 * k)], close=False, sw=2.5, stroke=S1)
    s.balloon(18, xt, yv - 60 * k, xt - 25 * k, yv - 60 * k)
    s.text(xt + 4, yv - 12 * k, "p₁ (montante)", cls="s")
    s.text(xi + 6, yv - 3.5 * k, "garganta p₂", cls="s")
    s.text(20, 1080, "Lei: q = C_d A(θ) √(2Δp/ρ_a),  Δp = p₁ − p₂ = ρQ²(1−β⁴)/(2C_v²A_t²)  ⇒  q/Q = const. Projeto: Δp = 10 kPa na vazão regulada do torso (7 L/min, 1p); perda permanente no grafo hidráulico (T18).")
    s.text(20, 1100, "Hidrostática cancela (bolsa imersa em água: só (ρ_a−ρ_w) g Δz ≈ 0,7 Pa/cm). Sem ar no casco (purgar) ⇒ gotejamento pós-fechamento < 0,1 mL.", cls="s")
    s.text(20, 1118, "Cores: azul = água; bege = aditivo; cinza = inox 316L; creme = PP/POM-C; preto = elastômero FKM.", cls="s")
    s.save("dosador_corte.svg")


# -----------------------------------------------------------------------------
def explodida():
    s = SVG(1000, 1100, "Dosador — VISTA EXPLODIDA (eixo vertical do keg, eixo horizontal da válvula) e lista curta")
    cx, y = 170, 70
    parts = [(1, 120, 22, POLY), (2, 100, 240, STEEL), (3, 80, 200, ADD), (4, 150, 50, POLY)]
    for n, w, h, f in parts:
        s.rect(cx - w / 2, y, w, h, fill=f, rx=4 if n == 3 else 0)
        s.balloon(n, cx + w / 2, y + h / 2, cx + w / 2 + 30, y + h / 2)
        y += h + 22
        s.line(cx, y - 20, cx, y - 2, cls="dash")
    # eixo da válvula horizontal
    yv, x = y + 60, 40
    row = [(9, 30, 14, "#ffffff"), (6, 26, 24, ADD), (7, 6, 36, STEEL), (8, 120, 10, STEEL), (10, 26, 16, ELAST),
           (11, 40, 40, POLY), (12, 160, 16, "#8a6a44"), (13, 40, 40, STEEL)]
    for n, w, h, f in row:
        s.rect(x, yv - h / 2, w, h, fill=f)
        s.balloon(n, x + w / 2, yv - h / 2, x + w / 2, yv - h / 2 - 40)
        s.line(x + w + 2, yv, x + w + 14, yv, cls="dash")
        x += w + 16
    yb = yv + 70
    for n, w, h, f in [(14, 60, 14, STEEL), (5, 40, 14, WATER), (16, 40, 14, "#ffffff"), (15, 160, 8, ADD),
                       (17, 180, 22, WATER), (19, 90, 18, POLY), (20, 40, 40, STEEL), (18, 160, 8, S1)]:
        s.rect(40, yb, w, h, fill=f)
        s.balloon(n, 40 + w, yb + h / 2, 40 + w + 20, yb + h / 2)
        yb += max(h, 18) + 14
    # lista
    tx = 520
    s.text(tx, 70, "Nº  Peça (ver BOM completa na memória, tab. 8)", cls="b")
    for i, (n, t) in enumerate(BOM_SHORT):
        s.text(tx, 92 + 20 * i, f"{n:>2}  {t}", cls="s")
    s.save("dosador_explodida.svg")


# -----------------------------------------------------------------------------
def _axes(s, x0, y0, w, h, xr, yr, xl, yl, xt, yt):
    s.rect(x0, y0, w, h, fill="#ffffff", stroke=GRID, sw=1)
    fx = lambda v: x0 + (v - xr[0]) / (xr[1] - xr[0]) * w
    fy = lambda v: y0 + h - (v - yr[0]) / (yr[1] - yr[0]) * h
    for v in xt:
        s.line(fx(v), y0, fx(v), y0 + h, cls="thin")
        s.text(fx(v), y0 + h + 16, f"{v:g}", cls="s", anchor="middle")
    for v in yt:
        s.add(f'<line x1="{x0}" y1="{fy(v):.1f}" x2="{x0+w}" y2="{fy(v):.1f}" stroke="{GRID}" stroke-width="1"/>')
        s.text(x0 - 6, fy(v) + 4, f"{v:g}", cls="s", anchor="end")
    s.text(x0 + w / 2, y0 + h + 36, xl, anchor="middle")
    s.add(f'<text x="{x0-48}" y="{y0+h/2}" transform="rotate(-90 {x0-48} {y0+h/2})" text-anchor="middle">{yl}</text>')
    return fx, fy


def _path(s, xs, ys, fx, fy, color, width=2, dash=None):
    d = " ".join(("M" if i == 0 else "L") + f"{fx(x):.1f},{fy(y):.1f}" for i, (x, y) in enumerate(zip(xs, ys)))
    da = f' stroke-dasharray="{dash}"' if dash else ""
    s.add(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da} stroke-linejoin="round"/>')


def perfil(D: GroovedNeedleDoser):
    d = D.d
    s = SVG(1000, 760, "Perfil da agulha ranhurada: profundidade δ(z) para dose LINEAR no ângulo (projeto em Q = 7 L/min)")
    z = D.z_prof * 1e3
    dl = D.delta_prof * 1e3
    fx, fy = _axes(s, 90, 70, 480, 300, (0, 6), (0, 0.8), "z — curso da agulha [mm]  (z = 0,115 mm/° × (θ − 8°))",
                   "δ — profundidade da ranhura [mm]", [0, 1, 2, 3, 4, 5, 6], [0, 0.2, 0.4, 0.6, 0.8])
    _path(s, z, dl, fx, fy, S1, 2.5)
    # referência sem correção de Cd (δ ∝ sqrt(z) aproximado)
    A_end = vgroove_area(D.delta_prof[-1], d.R_pin, d.gamma)
    dl0 = [brent_delta(A_end * zz / z[-1], d) * 1e3 for zz in z]
    _path(s, z, dl0, fx, fy, S2, 2, "6 4")
    s.text(fx(3.0), fy(0.40), "as duas curvas quase coincidem: Re ≥ 470 em Q_ref (μ ≈ 1,1 mPa·s)", cls="s")
    s.rect(370, 80, 190, 44, fill="#ffffff", stroke=GRID)
    s.add(f'<line x1="380" y1="94" x2="404" y2="94" stroke="{S1}" stroke-width="2.5"/>')
    s.text(410, 98, "perfil adotado δ(z)", cls="s")
    s.add(f'<line x1="380" y1="114" x2="404" y2="114" stroke="{S2}" stroke-width="2" stroke-dasharray="6 4"/>')
    s.text(410, 118, "sem correção viscosa", cls="s")
    # seção da ranhura
    ox, oy, sc = 780, 210, 55
    s.circle(ox, oy, d.R_pin * 1e3 * sc, fill=STEEL)
    for frac, col in ((1.0, ADD), (0.5, "#f6c89a"), (0.2, "#f09a50")):
        dd = float(np.interp(frac * d.stroke, D.z_prof, D.delta_prof)) * 1e3
        Rm = d.R_pin * 1e3
        xa = Rm - dd
        h = d.gamma / 2
        b = xa * math.cos(h)
        sv = -b + math.sqrt(b * b - (xa * xa - Rm * Rm))
        xp, yp = xa + sv * math.cos(h), sv * math.sin(h)
        s.poly([(ox + xa * sc, oy), (ox + xp * sc, oy - yp * sc), (ox + xp * sc, oy + yp * sc)], fill=col, sw=0.8)
    s.circle(ox, oy, d.R_pin * 1e3 * sc, sw=1.5)
    s.text(ox, oy + 140, "Seção da ranhura V 90° no plano da aresta", anchor="middle", cls="s")
    s.text(ox, oy + 154, "(pino Ø4; sombras: 20 %, 50 %, 100 % do curso)", anchor="middle", cls="s")
    # tabela de cotas
    s.text(90, 440, "Cotas de fabricação (retificar ranhura por CNC; tolerância ±5 µm em δ)", cls="b")
    zs = np.linspace(0, d.stroke, 13)
    for i, zz in enumerate(zs):
        dd = float(np.interp(zz, D.z_prof, D.delta_prof)) * 1e3
        A = vgroove_area(dd / 1e3, d.R_pin, d.gamma) * 1e6
        col, row = i // 7, i % 7
        s.text(90 + 300 * col, 466 + 20 * row, f"z = {zz*1e3:4.1f} mm   δ = {dd:5.3f} mm   A = {A:5.3f} mm²", cls="m")
    # cone vs linear
    s.text(90, 640, "Por que não um cone: com agulha cônica numa sede, A(z) = π s (2R_s − s cos α), s = z sen α  ⇒  A é quadrática", cls="s")
    zz = np.linspace(0, 1, 6)
    A_c = cone_annulus_area(zz * 0.6e-3 / math.sin(math.radians(10)), 0.75e-3, math.radians(10))
    nl = max(abs(A_c / A_c[-1] - zz))
    s.text(90, 658, f"(côncava) em z; ex.: R_s = 0,75 mm, α = 10°: desvio máximo da reta = {nl*100:.0f} % do fundo de escala. A agulha anular de área linear é um paraboloide", cls="s")
    s.text(90, 676, "r(z) = √(R_s² − A_max z/(π s)), mas tem Re pequeno (D_h = 2h); a ranhura V mantém D_h ≈ 0,83 δ ⇒ Re 3-5× maior ⇒ C_d estável (orifício).", cls="s")
    s.text(90, 700, "OFF: z < 0 (pré-curso 0–8°): parte lisa do pino na lâmina + obturador FKM de face fechado pela mola e pela própria Δp.", cls="s")
    s.text(90, 718, "FLUSH: θ = −25° leva a agulha ao curso máximo e a lançadeira troca a alimentação da câmara A da bolsa para água limpa.", cls="s")
    s.save("agulha_perfil.svg")


def brent_delta(A, d):
    from scipy.optimize import brentq
    if A <= 0:
        return 0.0
    return brentq(lambda x: vgroove_area(x, d.R_pin, d.gamma) - A, 1e-9, 0.95 * d.R_pin)


def curva(D: GroovedNeedleDoser):
    d = D.d
    s = SVG(1000, 820, "Dose de produto [ppm v/v] × ângulo da alavanca × vazão da zona (φ = 0,20; aditivo 25 °C)")
    th = np.linspace(d.theta_0, d.theta_max, 27)
    fx, fy = _axes(s, 100, 70, 520, 330, (0, 65), (0, 2200), "θ — ângulo da alavanca [graus]", "c [ppm de produto]",
                   [0, 8, 20, 30, 40, 50, 60], [0, 500, 1000, 1500, 2000])
    for Ql, col in ((3, S2), (7, S1), (20, S3)):
        c = [D.c_ppm_Lmin(t, Ql) for t in th]
        _path(s, [0, d.theta_0] + list(th), [0, 0] + c, fx, fy, col, 2)
        s.text(fx(61), fy(c[-1]) + (14 if Ql == 3 else -4 if Ql == 20 else 5), f"{Ql} L/min", cls="s")
    s.rect(130, 80, 170, 70, fill="#ffffff", stroke=GRID)
    for i, (lab, col) in enumerate((("Q = 3 L/min", S2), ("Q = 7 L/min (projeto)", S1), ("Q = 20 L/min", S3))):
        s.add(f'<line x1="140" y1="{96+20*i}" x2="164" y2="{96+20*i}" stroke="{col}" stroke-width="2"/>')
        s.text(170, 100 + 20 * i, lab, cls="s")
    # erro relativo vs Q
    fx2, fy2 = _axes(s, 100, 480, 520, 250, (2, 21), (-15, 5), "Q — vazão da zona-sabonete [L/min]",
                     "erro de dose vs. reta [%]", [3, 5, 7, 10, 14, 20], [-15, -10, -5, 0, 5])
    Qs = np.linspace(2.5, 20, 30)
    for t, col in ((10, S2), (20, S1), (60, S3)):
        c_lin = d.c_max_ppm * (t - d.theta_0) / (d.theta_max - d.theta_0)
        e = [100 * (D.c_ppm_Lmin(t, q) / c_lin - 1) for q in Qs]
        _path(s, Qs, e, fx2, fy2, col, 2)
    s.rect(430, 640, 180, 76, fill="#ffffff", stroke=GRID)
    for i, (lab, col) in enumerate((("θ = 10° (4 % da escala)", S2), ("θ = 20°", S1), ("θ = 60° (máx.)", S3))):
        s.add(f'<line x1="440" y1="{656+20*i}" x2="464" y2="{656+20*i}" stroke="{col}" stroke-width="2"/>')
        s.text(470, 660 + 20 * i, lab, cls="s")
    # tabela à direita
    s.text(660, 90, "Tabela c [ppm] (T_água 38 °C)", cls="b")
    s.text(660, 110, "θ \\ Q     3     5     7    10    14    20", cls="m")
    for i, t in enumerate((10, 20, 30, 40, 50, 60)):
        vals = "".join(f"{D.c_ppm_Lmin(t, q):6.0f}" for q in (3, 5, 7, 10, 14, 20))
        s.text(660, 130 + 18 * i, f"{t:>4}°  {vals}", cls="m")
    s.text(660, 260, "Sensibilidade (θ = 34°, Q = 7):", cls="b")
    base = D.c_ppm_Lmin(34, 7)
    for i, (lab, kw) in enumerate((("aditivo 15 °C", dict(T_add=15)), ("aditivo 35 °C", dict(T_add=35)),
                                   ("água 30 °C", dict(T=30)), ("água 45 °C", dict(T=45)))):
        v = D.c_ppm_Lmin(34, 7, **kw)
        s.text(660, 280 + 18 * i, f"{lab}: {v:.0f} ppm ({100*(v/base-1):+.1f} %)", cls="s")
    s.text(660, 370, "φ (diluição na bolsa) escala a dose", cls="s")
    s.text(660, 386, "linearmente: c ∝ φ.", cls="s")
    s.save("curva_dose.svg")


def arranjo():
    s = SVG(1180, 640, "Arranjo hidráulico do ramal do TORSO: proteção contra refluxo (NBR 5626 / EN 1717), dosador e CIP desconectado")
    y = 300
    boxes = [(20, "Caixa + bomba", WATER), (130, "VRP + alívio", WATER),
             (240, "Aquecedor travado\nem 45 °C", "#f2d0c0"), (350, "Registro geral\n→ DIST", STEEL),
             (460, "Registro do\ntorso (serviço)", STEEL), (570, "Retenção\ndupla EC", STEEL), (680, "Reguladores\nde vazão", STEEL),
             (790, "Carretel de\nCIP (removível)", "#d9f0e0"), (900, "Venturi + keg\n(dosador)", ADD), (1010, "Mist. estático\n→ AVB (ponto alto)", ADD)]
    for x, lab, f in boxes:
        s.rect(x, y - 30, 100, 60, fill=f, rx=4)
        for i, part in enumerate(lab.split("\n")):
            s.text(x + 50, y - 6 + 16 * i, part, anchor="middle", cls="s")
    for (x1, *_), (x2, *_) in zip(boxes[:-1], boxes[1:]):
        s.line(x1 + 100, y, x2, y, arrow=True)
    s.text(290, y + 50, "ajuste travado em 45 °C + cortes ASSE 1062 por ramal", cls="s", anchor="middle")
    s.line(1060, y + 30, 1060, y + 120, arrow=True)
    s.rect(990, y + 120, 150, 50, fill=WATER, rx=4)
    s.text(1065, y + 142, "arcos do torso", anchor="middle", cls="s")
    s.text(1065, y + 158, "(bicos ao ar livre)", anchor="middle", cls="s")
    s.line(400, y + 30, 400, y + 110, cls="ln")
    s.text(330, y + 130, "→ ramal das pernas (reguladores + carretel) e zonas do híbrido: SEM sabonete", cls="s")
    s.line(840, y - 30, 840, y - 110, cls="dash")
    s.text(560, y - 150, "CIP (cítrico 0,5 %): unidade de SERVIÇO desconectada — balde + bomba portátil + mangueira.", cls="s")
    s.text(560, y - 134, "O engate só rosqueia no lado do ramo com o carretel RETIRADO; o lado potável recebe tampão cego.", cls="s")
    s.text(560, y - 118, "Não existe ligação física entre o ácido e a rede (equivale a separação atmosférica).", cls="s")
    s.text(30, 520, "Camadas contra refluxo do SABONETE (todas mecânicas): (1) saída livre dos bicos = separação atmosférica natural; (2) AVB no ponto alto do ramal do torso, a jusante", cls="s")
    s.text(30, 538, "da última válvula (nada fecha a jusante): rompe sifão e drena a zona; (3) retenção dupla de esfera na injeção; (4) retenção de esfera na entrada do casco (sumidouro);", cls="s")
    s.text(30, 556, "(5) obturador OFF com vedação positiva; (6) retenção dupla controlável EC no ramal do torso, a montante dos reguladores. Sabonete diluído ≈ categoria 3 (EN 1717).", cls="s")
    s.text(30, 574, "O ácido do CIP NÃO entra por este caminho: o Módulo T foi removido (revisão C3). Materiais a jusante do carretel: inox 316L, PP, PFA, FKM, EPDM, silicone, PEX; latão só DZR.", cls="s")
    s.save("arranjo_hidraulico.svg")


if __name__ == "__main__":
    D = GroovedNeedleDoser()
    corte(); explodida(); perfil(D); curva(D); arranjo()
    print("SVGs em", os.path.abspath(OUT))

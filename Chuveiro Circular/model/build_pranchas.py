"""
build_pranchas.py - monta pdf/pranchas.pdf (A3 paisagem, carimbo padronizado) a partir dos desenhos e dados do projeto.

Entradas (nada digitado): drawings/*.svg, drawings/dosador/*.svg, drawings/3d/<cfg>/render.png, drawings/data/resumo.json,
model/results.json, model/results_configs.json, bom/bom_<cfg>.csv, config.toml, docs/CHANGELOG_revisao.md (data da revisao).
Ferramentas: rsvg-convert (SVG -> PDF vetorial), reportlab (carimbo, tabelas, PNG) e pypdf (sobrepoe o vetor na prancha).
Uso: python model/build_pranchas.py [--out pdf/pranchas.pdf]
"""
from __future__ import annotations

import argparse
import csv
import datetime
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import tomllib

from pypdf import PdfReader, PdfWriter, Transformation
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_LEFT
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas
from reportlab.platypus import Paragraph, Table, TableStyle

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
PW, PH = 420 * mm, 297 * mm
M = 10 * mm                       # margem da moldura
STAMP_H = 20 * mm
PROJETO, REV, AUTOR = "Chuveiro Circular", "R3", "gabe-rbo"
CONFIGS = ["espiral_1p", "espiral_2p", "cilindro_porta_1p", "cilindro_porta_2p"]
NOME = {"espiral_1p": "Espiral 1 pessoa", "espiral_2p": "Espiral 2 pessoas",
        "cilindro_porta_1p": "Cilindro com porta, 1 pessoa", "cilindro_porta_2p": "Cilindro com porta, 2 pessoas"}
STD_SCALES = [5, 10, 12, 15, 20, 25, 30, 35, 40, 45, 50, 60, 75, 100, 150, 200]
INK = colors.HexColor("#1a1a1a")
GREY = colors.HexColor("#666666")

FONT, FONTB = "DV", "DVB"


def register_fonts():
    for name, cands in ((FONT, ["DejaVuSansCondensed.ttf", "DejaVuSans.ttf"]), (FONTB, ["DejaVuSansCondensed-Bold.ttf", "DejaVuSans-Bold.ttf"])):
        for d in ("/usr/share/fonts/truetype/dejavu", "/usr/share/fonts/dejavu", "/Library/Fonts", os.path.expanduser("~/Library/Fonts")):
            for c in cands:
                p = os.path.join(d, c)
                if os.path.exists(p):
                    pdfmetrics.registerFont(TTFont(name, p))
                    break
            else:
                continue
            break
        else:
            raise SystemExit(f"fonte {cands} nao encontrada (instale fonts-dejavu)")


def jload(*p):
    with open(os.path.join(ROOT, *p), encoding="utf-8") as fh:
        return json.load(fh)


def rev_date():
    try:
        with open(os.path.join(ROOT, "docs", "CHANGELOG_revisao.md"), encoding="utf-8") as fh:
            m = re.search(r"(\d{4})-(\d{2})-(\d{2})", fh.readline())
        if m:
            return f"{m.group(3)}/{m.group(2)}/{m.group(1)}"
    except OSError:
        pass
    return datetime.date.today().strftime("%d/%m/%Y")


def fmt(x, n=1):
    return f"{x:,.{n}f}".replace(",", "X").replace(".", ",").replace("X", ".")


# ---------------------------------------------------------------- SVG -> PDF e escala
class Figs:
    """Converte SVG em PDF vetorial (cache) e guarda as sobreposicoes para a segunda passada."""

    def __init__(self, tmp):
        self.tmp = tmp
        self.cache = {}
        self.overlays = []          # (page_index, pdfpath, tx, ty, s)
        if not shutil.which("rsvg-convert"):
            raise SystemExit("rsvg-convert nao encontrado (apt install librsvg2-bin / brew install librsvg)")

    def trimmed(self, svg):
        """Copia do SVG com a viewBox cortada ao conteudo (tira a margem branca; unidades e escala inalteradas)."""
        from PIL import Image, ImageChops
        png = os.path.join(self.tmp, "t.png")
        subprocess.run(["rsvg-convert", "-f", "png", "-b", "white", "-o", png, svg], check=True)
        im = Image.open(png).convert("RGB")
        bb = ImageChops.difference(im, Image.new("RGB", im.size, "white")).getbbox()
        with open(svg, encoding="utf-8") as fh:
            t = fh.read()
        m = re.search(r"<svg\b[^>]*>", t)
        root = m.group(0)
        vb = re.search(r'viewBox="([\d.\-]+) ([\d.\-]+) ([\d.\-]+) ([\d.\-]+)"', root)
        if not bb or not vb:
            return svg
        x0, y0, vw, vh = map(float, vb.groups())
        k = vw / im.size[0]
        pad = 6
        nx, ny = x0 + max(bb[0] - pad, 0) * k, y0 + max(bb[1] - pad, 0) * k
        nw = (min(bb[2] + pad, im.size[0]) - max(bb[0] - pad, 0)) * k
        nh = (min(bb[3] + pad, im.size[1]) - max(bb[1] - pad, 0)) * k
        unit = "pt" if re.search(r'width="[\d.]+pt"', root) else ""
        new = re.sub(r'width="[^"]*"', f'width="{nw:.3f}{unit}"', root, count=1)
        new = re.sub(r'height="[^"]*"', f'height="{nh:.3f}{unit}"', new, count=1)
        new = re.sub(r'viewBox="[^"]*"', f'viewBox="{nx:.3f} {ny:.3f} {nw:.3f} {nh:.3f}"', new, count=1)
        out = os.path.join(self.tmp, "trim_" + re.sub(r"\W", "_", os.path.relpath(svg, ROOT)) + ".svg")
        with open(out, "w", encoding="utf-8") as fh:
            fh.write(t.replace(root, new, 1))
        return out

    def pdf(self, svg):
        if svg not in self.cache:
            out = os.path.join(self.tmp, re.sub(r"\W", "_", os.path.relpath(svg, ROOT)) + ".pdf")
            subprocess.run(["rsvg-convert", "-f", "pdf", "-o", out, self.trimmed(svg)], check=True)
            r = PdfReader(out).pages[0]
            self.cache[svg] = (out, float(r.mediabox.width), float(r.mediabox.height))
        return self.cache[svg]


def axes_box(svg):
    """Retangulo (largura, altura em pt) da area de eixos do matplotlib (1o clipPath do SVG)."""
    with open(svg, encoding="utf-8") as fh:
        t = fh.read()
    m = re.search(r'<clipPath id="[^"]+">\s*<rect x="[\d.\-]+" y="[\d.\-]+" width="([\d.]+)" height="([\d.]+)"', t)
    return float(m.group(1)), float(m.group(2))


def box_fit(bw, bh, w, h):
    s = min(bw / w, bh / h)
    return s, (bw - w * s) / 2, (bh - h * s) / 2


class Sheet:
    def __init__(self, cv, figs, page_index, meta):
        self.cv, self.figs, self.pi, self.meta = cv, figs, page_index, meta

    # --- primitivas
    def caption(self, x, y, text, size=8.5, bold=True, color=INK):
        self.cv.setFillColor(color)
        self.cv.setFont(FONTB if bold else FONT, size)
        self.cv.drawString(x, y, text)

    def frame(self, x, y, w, h):
        self.cv.setStrokeColor(colors.HexColor("#bbbbbb"))
        self.cv.setLineWidth(0.3)
        self.cv.rect(x, y, w, h)

    def svg(self, path, x, y, w, h, label=None, scale_ppm=None, note=None):
        """Coloca o SVG na caixa (x,y,w,h) [pt, origem embaixo-esquerda]. scale_ppm = pt por metro no SVG -> escala padrao."""
        pdfp, fw, fh = self.figs.pdf(path)
        top = 11 if label else 0
        s_fit, _, _ = box_fit(w, h - top, fw, fh)
        esc = None
        s = s_fit
        if scale_ppm:
            n_fit = 1000.0 / (scale_ppm * s_fit * 25.4 / 72.0)
            esc = next((n for n in STD_SCALES if n >= n_fit - 1e-9), STD_SCALES[-1])
            s = 1000.0 / (esc * scale_ppm * 25.4 / 72.0)
            s = min(s, s_fit)
        tx = x + (w - fw * s) / 2
        ty = y + (h - top - fh * s) / 2
        self.figs.overlays.append((self.pi, pdfp, tx, ty, s))
        self.frame(x, y, w, h)
        if label:
            txt = label + (f"   |   Esc. 1:{esc}" if esc else "   |   sem escala (esquematico)" if scale_ppm is None else "")
            self.caption(x + 3, y + h - 8, txt)
        if note:
            self.cv.setFont(FONT, 6.5)
            self.cv.setFillColor(GREY)
            self.cv.drawRightString(x + w - 3, y + h - 8, note)
        return esc

    def png(self, path, x, y, w, h, label):
        from PIL import Image
        iw, ih = Image.open(path).size
        top = 11
        s, ox, oy = box_fit(w, h - top, iw, ih)
        self.cv.drawImage(path, x + ox, y + oy, iw * s, ih * s, mask="auto")
        self.frame(x, y, w, h)
        self.caption(x + 3, y + h - 8, label)

    def table(self, data, x, y_top, col_w, style_extra=None, font=7.5, hfont=None, align_num=None, row_h=None):
        sty = ParagraphStyle("c", fontName=FONT, fontSize=font, leading=font + 1.6, alignment=TA_LEFT)
        styh = ParagraphStyle("h", fontName=FONTB, fontSize=hfont or font, leading=(hfont or font) + 1.6, textColor=colors.white, alignment=TA_CENTER)
        rows = []
        for i, r in enumerate(data):
            rows.append([Paragraph(str(c), styh if i == 0 else sty) for c in r])
        t = Table(rows, colWidths=col_w, rowHeights=row_h, repeatRows=1)
        st = [("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1F3864")), ("GRID", (0, 0), (-1, -1), 0.3, colors.HexColor("#999999")),
              ("VALIGN", (0, 0), (-1, -1), "MIDDLE"), ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#eef2f9")]),
              ("TOPPADDING", (0, 0), (-1, -1), 1.8), ("BOTTOMPADDING", (0, 0), (-1, -1), 1.8), ("LEFTPADDING", (0, 0), (-1, -1), 3), ("RIGHTPADDING", (0, 0), (-1, -1), 3)]
        t.setStyle(TableStyle(st + (style_extra or [])))
        w, h = t.wrapOn(self.cv, sum(col_w), 10000)
        t.drawOn(self.cv, x, y_top - h)
        return h


# ---------------------------------------------------------------- carimbo
def stamp(cv, meta, folha, total, date):
    cv.setStrokeColor(INK)
    cv.setLineWidth(1.0)
    cv.rect(M, M, PW - 2 * M, PH - 2 * M)
    cv.setLineWidth(0.7)
    x0, y0, w = M, M, PW - 2 * M
    cv.rect(x0, y0, w, STAMP_H)
    cols = [("PROJETO", PROJETO, 50), ("TITULO", meta["title"], 128), ("CONFIGURACAO", meta.get("cfg", "todas"), 52), ("ESCALA", meta["scale"], 64),
            ("PRANCHA", f"{meta['code']}   ({folha}/{total})", 34), ("DATA", date, 22), ("REV.", REV, 12), ("AUTOR", AUTOR, 26)]
    tot = sum(c[2] for c in cols)
    f = w / (tot * mm)
    x = x0
    for lab, val, wm in cols:
        wc = wm * mm * f
        cv.line(x, y0, x, y0 + STAMP_H) if x > x0 else None
        cv.setFont(FONT, 6)
        cv.setFillColor(GREY)
        cv.drawString(x + 2, y0 + STAMP_H - 6.5, lab)
        cv.setFillColor(INK)
        size = 13 if lab in ("PROJETO", "TITULO") else 9
        fnt = FONTB if lab in ("PROJETO", "TITULO", "PRANCHA") else FONT
        # reduz a fonte ate caber
        while pdfmetrics.stringWidth(val, fnt, size) > wc - 5 and size > 5:
            size -= 0.5
        cv.setFont(fnt, size)
        cv.drawString(x + 2, y0 + 5.5, val)
        x += wc
    cv.setFont(FONT, 5.5)
    cv.setFillColor(GREY)
    cv.drawRightString(PW - M - 2, M + STAMP_H + 2, "Gerado por model/build_pranchas.py - cotas em m salvo indicacao")


# ---------------------------------------------------------------- dados
def load_all():
    d = dict(resumo=jload("drawings", "data", "resumo.json"), res=jload("model", "results.json"), resc=jload("model", "results_configs.json"))
    with open(os.path.join(ROOT, "config.toml"), "rb") as fh:
        d["toml"] = tomllib.load(fh)
    d["bom"] = {}
    for c in CONFIGS:
        with open(os.path.join(ROOT, "bom", f"bom_{c}.csv"), encoding="utf-8", newline="") as fh:
            d["bom"][c] = list(csv.DictReader(fh))
    return d


def geo_scales(cfg, D):
    p, w = D["resumo"][cfg]["params"], D["resumo"][cfg]["wall"]
    Wp, Hp = axes_box(os.path.join(ROOT, "drawings", f"{cfg}_planta.svg"))
    ppm_planta = Wp / (w["bbox_x"] + 0.9)
    Wc, _ = axes_box(os.path.join(ROOT, "drawings", f"{cfg}_corte.svg"))
    ppm_corte = Wc / (2 * p["R"] + 1.4)
    Wd, Hd = axes_box(os.path.join(ROOT, "drawings", f"{cfg}_planificada.svg"))
    yr = 2 * p["wall_height"] + 1.45 if p["variant"] == "spiral" else p["wall_height"] + 1.0
    ppm_dev = Hd / yr
    return ppm_planta, ppm_corte, ppm_dev


AX0, AX1 = M + 4 * mm, PW - M - 4 * mm           # area util em x
AY0, AY1 = M + STAMP_H + 4 * mm, PH - M - 4 * mm   # area util em y


def page_config(sh, cfg, D):
    dr = os.path.join(ROOT, "drawings")
    ppm = geo_scales(cfg, D)
    W = AX1 - AX0
    hmid = 128 * mm
    yb = AY1 - hmid
    e1 = sh.svg(os.path.join(dr, f"{cfg}_planta.svg"), AX0, yb, 170 * mm, hmid, "A - PLANTA COTADA", ppm[0])
    e2 = sh.svg(os.path.join(dr, f"{cfg}_corte.svg"), AX0 + 174 * mm, yb, W - 174 * mm, hmid, "B - CORTE / ELEVACAO", ppm[1])
    e3 = sh.svg(os.path.join(dr, f"{cfg}_planificada.svg"), AX0, AY0, W, yb - AY0 - 3 * mm, "C - PAREDE PLANIFICADA COM FURACAO DOS BICOS", ppm[2])
    return f"A 1:{e1} | B 1:{e2} | C 1:{e3}"


def page_zonas(sh, D):
    dr = os.path.join(ROOT, "drawings")
    W, H = AX1 - AX0, AY1 - AY0
    cw, ch = (W - 4 * mm) / 2, (H - 4 * mm) / 2
    for i, cfg in enumerate(CONFIGS):
        x = AX0 + (i % 2) * (cw + 4 * mm)
        y = AY1 - ch - (i // 2) * (ch + 4 * mm)
        imgw = cw * 0.64
        sh.svg(os.path.join(dr, f"{cfg}_cobertura.svg"), x, y, imgw, ch, f"{NOME[cfg]} - mapa de cobertura")
        r = D["resumo"][cfg]
        rows = [["zona", "bicos", "Q [L/min]", "cobertura da faixa"]]
        for z, v in r["zones"].items():
            rows.append([z, v["n"], fmt(v["Q_lpm"], 1), fmt(100 * r["coverage"]["band"].get(z, float("nan")), 1) + " %"])
        rows.append(["<b>total</b>", f"<b>{r['n_total']}</b>", f"<b>{fmt(r['Q_all_nominal'], 1)}</b>", f"<b>{fmt(100 * r['coverage']['covered'], 1)} %</b>"])
        tw = cw - imgw - 4 * mm
        h = sh.table(rows, x + imgw + 3 * mm, y + ch - 4 * mm, [tw * .27, tw * .17, tw * .26, tw * .30], font=7)
        cov = r["coverage"]
        txt = [f"Area coberta: {fmt(100 * cov['covered'], 1)} %",
               f"CU instantaneo (corpo): {fmt(cov['CU_inst_body'], 2)}",
               f"CU girando (corpo): {fmt(cov['CU_rot_body'], 2)}",
               f"CU girando balanceado: {fmt(cov['CU_rot_body_balanced'], 2)}",
               "Layout dos bicos por zona: ver planta e",
               "parede planificada (pranchas 01 a 04)."]
        sh.cv.setFont(FONT, 7)
        sh.cv.setFillColor(INK)
        yy = y + ch - 4 * mm - h - 8 * mm
        for t in txt:
            sh.cv.drawString(x + imgw + 3 * mm, yy, t)
            yy -= 9


def page_hidr(sh, cfg, D):
    dr = os.path.join(ROOT, "drawings")
    sh.svg(os.path.join(dr, f"hidraulico_{cfg}.svg"), AX0, AY0, AX1 - AX0, AY1 - AY0, f"ESQUEMA HIDRAULICO - {NOME[cfg]} (cenarios micro e hibrido)",
           note="cenario de projeto: ver titulo do esquema")


def page_dosador(sh, which):
    dd = os.path.join(ROOT, "drawings", "dosador")
    W, H = AX1 - AX0, AY1 - AY0
    cw = (W - 4 * mm) / 2
    a, b = (("dosador_corte", "CORTE DO DOSADOR"), ("dosador_explodida", "VISTA EXPLODIDA")) if which == 0 else \
           (("agulha_perfil", "PERFIL DA AGULHA"), ("curva_dose", "CURVA DE DOSE"))
    sh.svg(os.path.join(dd, a[0] + ".svg"), AX0, AY0, cw, H, a[1])
    sh.svg(os.path.join(dd, b[0] + ".svg"), AX0 + cw + 4 * mm, AY0, cw, H, b[1])


def page_3d(sh, D):
    W, H = AX1 - AX0, AY1 - AY0
    cw, ch = (W - 4 * mm) / 2, (H - 4 * mm) / 2
    for i, cfg in enumerate(CONFIGS):
        x = AX0 + (i % 2) * (cw + 4 * mm)
        y = AY1 - ch - (i // 2) * (ch + 4 * mm)
        info = jload("drawings", "3d", cfg, "info.json")
        sh.png(os.path.join(ROOT, "drawings", "3d", cfg, "render.png"), x, y, cw, ch,
               f"{NOME[cfg]}  |  R = {fmt(info['R'], 2)} m, {info['n_nozzles']} bicos, h = {fmt(info['wall_height'], 2)} m")


def page_resumo(sh, D):
    resc, res = D["resc"], D["res"]
    t = D["toml"]["instalacao"]
    W = AX1 - AX0
    sh.cv.setFont(FONT, 8)
    sh.cv.setFillColor(INK)
    sh.cv.drawString(AX0, AY1 - 8, f"Fonte: model/results_configs.json (4 configuracoes x micro/hibrido) e model/results.json (todos os cenarios da espiral). "
                                  f"Cenario base: {t['alimentacao']}, {t['combustivel']}, inverno (config.toml).")
    hdr = ["Configuracao", "Modo", "Aquecedor(es)", "Pressurizador", "Setpoint [bar]", "P requerida [kW]", "P util instalada [kW]",
           "Ajuste / trava [C]", "Gas por banho", "Custo do gas [R$]", "Atende (ok)"]
    rows = [hdr]
    for cfg in CONFIGS:
        for m in ("micro", "hibrido"):
            r = resc[f"{cfg}/{m}"]
            n = r.get("n_heaters", 1)
            g = r["gas_total"]
            rows.append([NOME[cfg], m, f"{n}x {r['heater']}", f"{r['n_pumps']}x {r['pump']}" if r.get("pump") else "sem bomba (rede)",
                         fmt(r["p_set_bar"], 1) if r.get("p_set_bar") else "-", fmt(r["P_req_kW"], 1), fmt(r["heater_P_util_kW"], 1),
                         f"{fmt(r['heater_setpoint_C'], 0)} / {fmt(r['T_lock_C'], 0)}", f"{fmt(g['qty'], 3)} {g['unit']} ({t['combustivel']})", fmt(g["cost"], 2), "sim" if r["ok"] else "NAO"])
    cw = [58, 16, 58, 48, 16, 20, 22, 22, 36, 22, 16]
    k = W / (sum(cw) * mm)
    h = sh.table(rows, AX0, AY1 - 14, [c * mm * k for c in cw], font=8, hfont=7.5)
    # tabela 2: todos os cenarios da espiral (results.json), duas colunas de blocos
    y2 = AY1 - 14 - h - 12 * mm
    sh.caption(AX0, y2 + 3 * mm, "Todos os cenarios da espiral (model/results.json): modo - alimentacao - combustivel - estacao", 8.5)
    hdr2 = ["Cenario", "Aquecedor(es)", "Pressurizador", "P req [kW]", "Gas/banho", "ok"]
    half = (len(res) + 1) // 2
    cw2 = [58, 44, 34, 14, 22, 8]
    gap = 6 * mm
    wblk = (W - gap) / 2
    k2 = wblk / (sum(cw2) * mm)
    for b in range(2):
        rr = [hdr2]
        for r in res[b * half:(b + 1) * half]:
            g = r["gas_total"]
            rr.append([r["label"].replace("(hardware inverno)", "(hw inv.)"), f"{r['n_heaters']}x {r['heater']}", r["pump"] or "sem bomba",
                       fmt(r["P_req_kW"], 1), f"{fmt(g['qty'], 3)} {g['unit']}", "sim" if r["ok"] else "nao"])
        sh.table(rr, AX0 + b * (wblk + gap), y2, [c * mm * k2 for c in cw2], font=6, hfont=6.2)


def page_bom(sh, D):
    W = AX1 - AX0
    sh.cv.setFont(FONT, 8)
    sh.cv.drawString(AX0, AY1 - 8, "Fonte: bom/bom_<config>.csv (gerado por model/bom.py). Totais em R$, sem interfaces (fora do BOM) e sem consumiveis anuais. "
                                  "'ambos' entra nos dois modos. Lista completa: bom/BOM_Chuveiro_Circular.xlsx.")
    subs = []
    tot = {}
    cnt = {}
    for c in CONFIGS:
        for r in D["bom"][c]:
            if r["subsistema"] == "total" or r["subsistema"].startswith("interface") or "/ano" in r["unidade"]:
                continue
            if r["subsistema"] not in subs:
                subs.append(r["subsistema"])
            for m in ("micro", "hibrido"):
                if r["cenario"] in ("ambos", m):
                    tot[(c, m, r["subsistema"])] = tot.get((c, m, r["subsistema"]), 0.0) + float(r["total_brl"])
                    cnt[(c, m)] = cnt.get((c, m), 0) + 1
    hdr = ["Subsistema"] + [f"{NOME[c]}<br/>{m}" for c in CONFIGS for m in ("micro", "hibrido")]
    rows = [hdr]
    for s in subs:
        rows.append([s] + [fmt(tot.get((c, m, s), 0.0), 0) if (c, m, s) in tot else "-" for c in CONFIGS for m in ("micro", "hibrido")])
    rows.append(["<b>TOTAL [R$]</b>"] + [f"<b>{fmt(sum(v for (cc, mm_, _), v in tot.items() if cc == c and mm_ == m), 0)}</b>" for c in CONFIGS for m in ("micro", "hibrido")])
    rows.append(["itens (linhas)"] + [str(cnt.get((c, m), 0)) for c in CONFIGS for m in ("micro", "hibrido")])
    cw = [64] + [40] * 8
    k = W / (sum(cw) * mm)
    ex = [("ALIGN", (1, 1), (-1, -1), "RIGHT")]
    h = sh.table(rows, AX0, AY1 - 14, [c * mm * k for c in cw], font=8.5, hfont=7.5, style_extra=ex)
    # equipamentos principais
    y2 = AY1 - 14 - h - 12 * mm
    sh.caption(AX0, y2 + 3 * mm, "Equipamentos principais por configuracao (model/results_configs.json)", 8.5)
    rr = [["Configuracao", "Modo", "Aquecedor(es)", "Pressurizador", "Ajuste do aquecedor / trava [C]", "Cortes ASSE 1062"]]
    for c in CONFIGS:
        for m in ("micro", "hibrido"):
            r = D["resc"][f"{c}/{m}"]
            rr.append([NOME[c], m, f"{r.get('n_heaters', 1)}x {r['heater']}", f"{r['n_pumps']}x {r['pump']}" if r.get("pump") else "sem bomba (rede)", f"{fmt(r['heater_setpoint_C'], 0)} / {fmt(r['T_lock_C'], 0)}",
                       f"{(r.get('tafr') or {}).get('n_total', 0)} un"])
    cw2 = [70, 22, 80, 70, 50, 30]
    k2 = W / (sum(cw2) * mm)
    sh.table(rr, AX0, y2, [c * mm * k2 for c in cw2], font=8)


def page_capa(sh, D, index):
    cv = sh.cv
    cv.setFillColor(INK)
    cv.setFont(FONTB, 34)
    cv.drawString(AX0 + 6 * mm, AY1 - 24 * mm, PROJETO.upper())
    cv.setFont(FONT, 15)
    cv.drawString(AX0 + 6 * mm, AY1 - 34 * mm, "Pranchas tecnicas - chuveiro de microjatos em espiral / cilindro")
    cv.setFont(FONT, 9)
    cv.setFillColor(GREY)
    t = D["toml"]["instalacao"]
    cv.drawString(AX0 + 6 * mm, AY1 - 42 * mm, f"Microjatos em arcos de inox, aquecedor a gas, dosador mecanico de sabonete.  Revisao {REV}.  Cenario base: {t['alimentacao']}, {t['combustivel']}.")
    rows = [["Prancha", "Titulo", "Configuracao", "Folha"]] + index
    cw = [22, 150, 70, 18]
    k = (200 * mm) / (sum(cw) * mm)
    sh.table(rows, AX0 + 6 * mm, AY1 - 52 * mm, [c * mm * k for c in cw], font=8.5)
    # coluna direita: configuracoes e modos
    x = AX0 + 220 * mm
    y = AY1 - 52 * mm
    cv.setFillColor(INK)
    cv.setFont(FONTB, 10)
    cv.drawString(x, y, "Configuracoes")
    cv.setFont(FONT, 9)
    y -= 13
    for c in CONFIGS:
        s = D["resumo"][c]
        cv.drawString(x, y, f"{c}:  {NOME[c]},  R = {fmt(s['params']['R'], 2)} m,  {s['n_total']} bicos")
        y -= 12
    y -= 8
    cv.setFont(FONTB, 10)
    cv.drawString(x, y, "Modos de uso")
    cv.setFont(FONT, 9)
    y -= 13
    for ln in ("micro: so os microjatos de parede (pernas + torso).", "hibrido: microjatos + teto, ombros e diagonais."):
        cv.drawString(x, y, ln)
        y -= 12
    y -= 8
    cv.setFont(FONTB, 10)
    cv.drawString(x, y, "Notas")
    cv.setFont(FONT, 8.5)
    y -= 13
    for ln in ("1. Cotas em metros, angulos em graus, salvo indicacao.",
               "2. As escalas de cada vista estao no seu titulo (escalas padrao).",
               "3. Todos os desenhos e numeros sao gerados do codigo: nada digitado.",
               "4. Regenerar: make all  (ou make pdf).",
               "5. Memoria de calculo: pdf/memoria_de_calculo.pdf.",
               "6. Lista de materiais: bom/BOM_Chuveiro_Circular.xlsx."):
        cv.drawString(x, y, ln)
        y -= 11.5


# ---------------------------------------------------------------- montagem
def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(ROOT, "pdf", "pranchas.pdf"))
    a = ap.parse_args(argv)
    register_fonts()
    D = load_all()
    date = rev_date()

    spec = [("00", "CAPA E INDICE", "-", "todas", "capa"),
            ] + [(f"{i + 1:02d}", f"PLANTA, CORTE E PAREDE PLANIFICADA - {NOME[c].upper()}", "ver vistas", c, "cfg") for i, c in enumerate(CONFIGS)] + [
            ("05", "LAYOUT E ZONAS DOS BICOS - MAPA DE COBERTURA", "s/ escala", "todas", "zonas")] + [
            (f"06{'ABCD'[i]}", f"ESQUEMA HIDRAULICO - {NOME[c].upper()}", "esquematico", c, "hidr") for i, c in enumerate(CONFIGS)] + [
            ("07A", "DOSADOR - CORTE E VISTA EXPLODIDA", "s/ escala", "todas", "dos0"),
            ("07B", "DOSADOR - PERFIL DA AGULHA E CURVA DE DOSE", "s/ escala", "todas", "dos1"),
            ("08", "RENDERS 3D DAS QUATRO CONFIGURACOES", "s/ escala", "todas", "3d"),
            ("09", "TABELA-RESUMO DOS CENARIOS", "-", "todas", "resumo"),
            ("10", "LISTA DE MATERIAIS RESUMIDA POR CONFIGURACAO", "-", "todas", "bom")]
    total = len(spec)
    index = [[c, t, NOME.get(cfg, "todas"), str(i + 1)] for i, (c, t, _, cfg, _) in enumerate(spec) if i > 0]
    tmp = tempfile.mkdtemp(prefix="pranchas_")
    try:
        figs = Figs(tmp)
        buf = io.BytesIO()
        cv = canvas.Canvas(buf, pagesize=(PW, PH))
        cv.setTitle(f"{PROJETO} - pranchas tecnicas")
        cv.setAuthor(AUTOR)
        cv.setSubject(f"Revisao {REV}")
        for i, (code, title, scale, cfg, kind) in enumerate(spec):
            meta = dict(code=code, title=title, scale=scale, cfg=NOME.get(cfg, "todas"))
            sh = Sheet(cv, figs, i, meta)
            if kind == "capa":
                page_capa(sh, D, index)
            elif kind == "cfg":
                meta["scale"] = page_config(sh, cfg, D)
            elif kind == "zonas":
                page_zonas(sh, D)
            elif kind == "hidr":
                page_hidr(sh, cfg, D)
            elif kind == "dos0":
                page_dosador(sh, 0)
            elif kind == "dos1":
                page_dosador(sh, 1)
            elif kind == "3d":
                page_3d(sh, D)
            elif kind == "resumo":
                page_resumo(sh, D)
            elif kind == "bom":
                page_bom(sh, D)
            stamp(cv, meta, i + 1, total, date)
            cv.showPage()
        cv.save()
        buf.seek(0)
        base = PdfReader(buf)
        wr = PdfWriter()
        cache = {}
        for i, pg in enumerate(base.pages):
            for (pi, pdfp, tx, ty, s) in figs.overlays:
                if pi != i:
                    continue
                src = PdfReader(pdfp).pages[0]
                pg.merge_transformed_page(src, Transformation().scale(s).translate(tx, ty))
            wr.add_page(pg)
        wr.add_metadata({"/Title": f"{PROJETO} - pranchas tecnicas", "/Author": AUTOR})
        os.makedirs(os.path.dirname(a.out), exist_ok=True)
        with open(a.out, "wb") as fh:
            wr.write(fh)
        print(f"gravado {a.out} ({total} paginas)")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())

"""
build_memoria.py - compila docs/*.md em pdf/memoria_de_calculo.pdf (pandoc + xelatex).

Ordem: visao geral, geometria, hidraulica/termica, dosador/espuma/limpeza, especificacao do sabonete, visualizacao 3D, CHANGELOG.
- equacoes `$$...$$` viram ambientes `equation` (numeradas por capitulo, referencia (cap.n));
- SVGs de drawings/ viram PDF vetorial (rsvg-convert) e entram como figuras (dosador no texto; geometria, hidraulica e 3D em anexos de capitulo);
- sumario automatico.
Os .md em docs/ NAO sao alterados: a copia preprocessada fica em pdf/build/.
Uso: python model/build_memoria.py
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DOCS = os.path.join(ROOT, "docs")
CONFIGS = ["espiral_1p", "espiral_2p", "cilindro_porta_1p", "cilindro_porta_2p"]
NOME = {"espiral_1p": "Espiral, 1 pessoa", "espiral_2p": "Espiral, 2 pessoas",
        "cilindro_porta_1p": "Cilindro com porta, 1 pessoa", "cilindro_porta_2p": "Cilindro com porta, 2 pessoas"}

# (arquivo, titulo do capitulo)
ORDER = [("00_visao_geral.md", "Visão geral"),
         ("geometria.md", "Geometria e layout dos bicos"),
         ("memoria_hidraulica_termica.md", "Hidráulica e térmica"),
         ("memoria_dosador_espuma_limpeza.md", "Dosador, espuma e limpeza"),
         ("especificacao_sabonete.md", "Especificação do sabonete"),
         ("visualizacao_3d.md", "Visualização 3D, CAD e maquete"),
         ("CHANGELOG_revisao.md", "CHANGELOG da revisão (R1, R2 e R3)")]

# figuras do dosador: (trecho que as menciona, [(arquivo, legenda)])
DOSADOR_FIGS = {
    "dosador_corte.svg": [("dosador_corte", "Dosador: corte esquemático (keg, venturi e agulha ranhurada)."),
                          ("dosador_explodida", "Dosador: vista explodida e lista curta de peças.")],
    "agulha_perfil.svg": [("agulha_perfil", "Perfil da agulha ranhurada: profundidade da ranhura em função do ângulo.")],
    "curva_dose.svg": [("curva_dose", "Curva de dose: concentração do produto em função do ângulo da alavanca.")],
    "arranjo_hidraulico.svg": [("arranjo_hidraulico", "Arranjo hidráulico do ramal do torso com o dosador.")],
}

HEADER = r"""
\usepackage{amsmath,amssymb}
\usepackage{graphicx}
\usepackage{float}
\usepackage{pdflscape}
\usepackage{etoolbox}
\usepackage{fvextra}
\usepackage{longtable,booktabs,array}
\usepackage{microtype}
\usepackage{xurl}
\numberwithin{equation}{chapter}
\newif\iflandtab
\AtBeginEnvironment{longtable}{\iflandtab\scriptsize\setlength{\tabcolsep}{1.8pt}\else\footnotesize\fi}
\setlength{\emergencystretch}{3em}
\DefineVerbatimEnvironment{Highlighting}{Verbatim}{breaklines,commandchars=\\\{\},fontsize=\footnotesize}
\fvset{breaklines=true}
\setcounter{secnumdepth}{0}
\sloppy
"""


def run(cmd, **kw):
    return subprocess.run(cmd, check=True, **kw)


def svg2pdf(name, outdir):
    for sub in ("dosador", ""):
        p = os.path.join(ROOT, "drawings", sub, name + ".svg")
        if os.path.exists(p):
            out = os.path.join(outdir, name + ".pdf")
            run(["rsvg-convert", "-f", "pdf", "-o", out, p])
            return out
    raise FileNotFoundError(name)


def fig(path, caption, width=r"0.92\linewidth", maxh=r"0.74\textheight"):
    return ("\n\\begin{figure}[H]\n\\centering\n"
            f"\\includegraphics[width={width},height={maxh},keepaspectratio]{{{path}}}\n"
            f"\\caption{{{caption}}}\n\\end{{figure}}\n")


def fig_land(path, caption):
    return "\n\\begin{landscape}\n" + fig(path, caption, width=r"0.96\linewidth", maxh=r"0.78\textheight") + "\\end{landscape}\n"


def convert_math(t):
    def body(b):
        b = b.strip()
        if re.search(r"\\\\|&", b) and not re.search(r"\\begin\{(aligned|cases|array|matrix|pmatrix|align|gathered|split)", b):
            b = "\\begin{aligned}\n" + b + "\n\\end{aligned}"
        return b

    def sub_multi(m):
        ind = m.group(1)
        return f"{ind}\\begin{{equation}}\n{body(m.group(2))}\n{ind}\\end{{equation}}"

    t = re.sub(r"^([ \t]*)\$\$[ \t]*\n(.*?)\n[ \t]*\$\$[ \t]*$", sub_multi, t, flags=re.M | re.S)
    t = re.sub(r"^([ \t]*)\$\$(.+?)\$\$[ \t]*$", sub_multi, t, flags=re.M)
    return t


MATH_RE = re.compile(r"(\\begin\{equation\}.*?\\end\{equation\}|(?<!\\)\$[^$\n]+?(?<!\\)\$)", re.S)
ACC = "áàâãäéèêëíìîïóòôõöúùûüçñÁÀÂÃÉÊÍÓÔÕÚÜÇ"
SYM_TEXT = {"≪": "$\\ll$", "≫": "$\\gg$", "≳": "$\\gtrsim$", "≲": "$\\lesssim$"}


def fix_unicode(t):
    """Acentos dentro de formulas viram \\text{..} (a fonte matematica nao os tem); simbolos que a fonte do texto nao tem viram matematica."""
    def in_math(m):
        return re.sub(rf"[A-Za-z{ACC}]*[{ACC}][A-Za-z{ACC}]*", lambda w: f"\\text{{{w.group(0)}}}", m.group(0))

    parts = MATH_RE.split(t)
    for i, seg in enumerate(parts):
        if i % 2:
            parts[i] = in_math(re.match(r".*", seg, re.S))
        else:
            for k, v in SYM_TEXT.items():
                seg = seg.replace(k, v)
            parts[i] = seg
    return "".join(parts)


SEP_RE = re.compile(r"^\s*\|?\s*:?-{3,}:?\s*(\|\s*:?-{3,}:?\s*)*\|?\s*$")


def split_row(ln):
    ln = ln.strip()
    if ln.startswith("|"):
        ln = ln[1:]
    if ln.endswith("|") and not ln.endswith("\\|"):
        ln = ln[:-1]
    return [c.strip() for c in re.split(r"(?<!\\)\|", ln)]


def table_widths(t):
    """Reescreve a linha separadora das tabelas pipe com tracos proporcionais ao conteudo de cada coluna
    (o pandoc usa esses tracos como larguras relativas quando a tabela e mais larga que a pagina)."""
    lines = t.split("\n")
    out = []
    i = 0
    fence = False
    while i < len(lines):
        ln = lines[i]
        if ln.lstrip().startswith("```"):
            fence = not fence
        if (not fence and ln.lstrip().startswith("|") and i + 1 < len(lines) and SEP_RE.match(lines[i + 1]) and "-" in lines[i + 1]):
            j = i + 2
            while j < len(lines) and lines[j].lstrip().startswith("|"):
                j += 1
            rows = [split_row(r) for r in [lines[i]] + lines[i + 2:j]]
            ncol = len(split_row(lines[i + 1]))
            seps = split_row(lines[i + 1])
            ws = []
            for c in range(ncol):
                cells = [r[c] for r in rows if c < len(r)]
                longest_word = max((len(w) for cell in cells for w in re.sub(r"[`*$]", "", cell).split()), default=3)
                tot = max((len(re.sub(r"[`*$]", "", cell)) for cell in cells[1:]), default=3)
                ws.append(max(min(tot, 30), longest_word, 4))
            new = []
            for c, sp in enumerate(seps):
                left = ":" if sp.startswith(":") else ""
                right = ":" if sp.endswith(":") else ""
                new.append(left + "-" * ws[c] + right)
            out.append(ln)
            out.append("|" + "|".join(new) + "|")
            out.extend(re.sub(r"[^\s|`]{13,}", lambda m: m.group(0).replace("/", "/\\allowbreak{}"), r) for r in lines[i + 2:j])
            i = j
            continue
        out.append(ln)
        i += 1
    return "\n".join(out)


def insert_after_paragraph(t, needle, block):
    """Insere `block` apos o primeiro paragrafo (fora de cerca de codigo) que contem `needle`."""
    lines = t.split("\n")
    fence = False
    start = 0
    for i, ln in enumerate(lines):
        if ln.lstrip().startswith("```"):
            fence = not fence
        if fence:
            continue
        if needle in ln:
            j = i
            f2 = False
            while j + 1 < len(lines) and lines[j + 1].strip() != "":
                j += 1
                if lines[j].lstrip().startswith("```"):
                    f2 = not f2
            lines[j] = lines[j] + "\n\n" + block + "\n"
            return "\n".join(lines)
    return t + "\n\n" + block


def build(out_pdf):
    for tool in ("pandoc", "xelatex", "rsvg-convert"):
        if not shutil.which(tool):
            raise SystemExit(f"{tool} nao encontrado")
    bdir = os.path.join(ROOT, "pdf", "build")
    shutil.rmtree(bdir, ignore_errors=True)
    os.makedirs(bdir)
    parts = []
    for fn, title in ORDER:
        with open(os.path.join(DOCS, fn), encoding="utf-8") as fh:
            t = fh.read()
        # titulo do capitulo: troca o 1o H1
        t = re.sub(r"^# .*$", f"# {title}", t, count=1, flags=re.M)
        t = re.sub(r"<!--.*?-->", "", t, flags=re.S)    # marcadores a:/b: do report.py (podem estar dentro de formulas)
        t = convert_math(t)
        t = fix_unicode(t)
        t = table_widths(t)
        if fn == "memoria_hidraulica_termica.md":
            t = t.replace("## Anexo A", "```{=latex}\n\\begin{landscape}\\landtabtrue\n```\n\n## Anexo A", 1).rstrip() + "\n\n```{=latex}\n\\landtabfalse\\end{landscape}\n```\n"
        t = re.sub(r"(?<!\\)([_^])(\\[a-zA-Z]+)(?![a-zA-Z{\[])", r"\1{\2}", t)   # _\max -> _{\max} (mathop sem chaves quebra no xelatex)
        if fn == "memoria_dosador_espuma_limpeza.md":
            for needle, figs in DOSADOR_FIGS.items():
                blk = "".join(fig(svg2pdf(n, bdir), cap) for n, cap in figs)
                t = insert_after_paragraph(t, needle, "```{=latex}\n" + blk + "\n```")
        extra = ""
        if fn == "geometria.md":
            extra += "\n\n## Anexo: desenhos das quatro configurações\n\n"
            for c in CONFIGS:
                for kind, lab in (("planta", "planta"), ("corte", "corte A-A"), ("planificada", "parede planificada com furação"), ("cobertura", "mapa de cobertura")):
                    extra += "```{=latex}\n" + fig(svg2pdf(f"{c}_{kind}", bdir), f"{NOME[c]}: {lab}.", maxh=r"0.62\textheight") + "\n```\n\n"
        if fn == "memoria_hidraulica_termica.md":
            extra += "\n\n## Anexo: esquemas hidráulicos\n\n"
            for c in CONFIGS:
                extra += "```{=latex}\n" + fig_land(svg2pdf(f"hidraulico_{c}", bdir), f"Esquema hidráulico: {NOME[c]} (cenários micro e híbrido).") + "\n```\n\n"
        if fn == "visualizacao_3d.md":
            extra += "\n\n## Renders das configurações\n\n"
            for c in CONFIGS:
                src = os.path.join(ROOT, "drawings", "3d", c, "render.png")
                dst = os.path.join(bdir, f"render_{c}.png")
                shutil.copyfile(src, dst)
                extra += "```{=latex}\n" + fig(dst, f"Render 3D: {NOME[c]}.", width=r"0.85\linewidth", maxh=r"0.45\textheight") + "\n```\n\n"
        parts.append(t.rstrip() + "\n" + extra)
    md = os.path.join(bdir, "memoria.md")
    meta = ('---\ntitle: "Chuveiro Circular: memória de cálculo"\nsubtitle: "Geometria, hidráulica, térmica, dosador e especificações (revisão R3)"\n'
            'author: "gabe-rbo"\n---\n\n')
    with open(md, "w", encoding="utf-8") as fh:
        fh.write(meta + "\n\n\\newpage\n\n".join(parts))
    hdr = os.path.join(bdir, "header.tex")
    with open(hdr, "w", encoding="utf-8") as fh:
        fh.write(HEADER)
    os.makedirs(os.path.dirname(out_pdf), exist_ok=True)
    cmd = ["pandoc", md, "-o", out_pdf, "--from", "markdown+raw_tex+tex_math_dollars+pipe_tables-strikeout", "--pdf-engine=xelatex",
           "--top-level-division=chapter", "--toc", "--toc-depth=2", "-H", hdr, "--resource-path", bdir,
           "-V", "documentclass=report", "-V", "papersize=a4", "-V", "geometry:margin=2.2cm", "-V", "fontsize=10pt",
           "-V", "lang=pt-BR", "-V", "mainfont=DejaVu Serif", "-V", "sansfont=DejaVu Sans", "-V", "monofont=DejaVu Sans Mono",
           "-V", "monofontoptions=Scale=0.82", "-V", "mainfontoptions=Scale=0.92", "-V", "colorlinks=true", "-V", "linkcolor=blue!50!black",
           "--highlight-style=tango"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode:
        sys.stderr.write(r.stdout + r.stderr)
        raise SystemExit("pandoc falhou")
    if r.stderr.strip():
        print(r.stderr.strip()[:2000])
    shutil.rmtree(bdir, ignore_errors=True)
    print("gravado", out_pdf)


if __name__ == "__main__":
    build(os.path.join(ROOT, "pdf", "memoria_de_calculo.pdf"))

"""
build_bom_xlsx.py - gera bom/BOM_Chuveiro_Circular.xlsx a partir de bom/bom_<config>.csv e model/results_configs.json.

Uma aba por configuracao (itens com total = quantidade x preco, por formula) e uma aba "Resumo" cujos totais
micro/hibrido sao SUMIFS sobre as abas de itens. Nada digitado: tudo vem dos CSV/JSON. Uso: python model/build_bom_xlsx.py
"""
from __future__ import annotations

import csv
import json
import os

from openpyxl import Workbook
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
CONFIGS = ["espiral_1p", "espiral_2p", "cilindro_porta_1p", "cilindro_porta_2p"]
HDR_FILL = PatternFill("solid", fgColor="1F3864")
HDR_FONT = Font(bold=True, color="FFFFFF", name="Calibri", size=10)
SUB_FILL = PatternFill("solid", fgColor="D9E2F3")
THIN = Side(style="thin", color="BFBFBF")
BORDER = Border(left=THIN, right=THIN, top=THIN, bottom=THIN)
BRL = '"R$" #,##0.00'

# (cabecalho, chave no CSV, largura)
COLS = [("ID", "id", 7), ("Subsistema", "subsistema", 18), ("Item", "item", 46), ("Especificacao", "especificacao", 52),
        ("Material", "material", 22), ("Qtd", "quantidade", 8), ("Un", "unidade", 7), ("Cenario", "cenario", 9),
        ("Preco unit. [R$]", "preco_unit_brl", 12), ("Total [R$]", None, 13), ("Entra no total", None, 9),
        ("Fonte / URL do preco", "preco_fonte", 40), ("Observacao (inclui URLs de catalogo)", "observacao", 60)]
I_QTD, I_PU, I_TOT, I_CONTA, I_CEN = 6, 9, 10, 11, 8


def read_items(cfg):
    with open(os.path.join(ROOT, "bom", f"bom_{cfg}.csv"), encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    items = [r for r in rows if r["subsistema"] != "total"]
    totals = {r["cenario"]: float(r["total_brl"]) for r in rows if r["subsistema"] == "total"}
    return items, totals


def conta(r):
    """Mesma regra de bom.py: fora do total as interfaces e os consumiveis anuais."""
    return 0 if (r["subsistema"].startswith("interface") or "/ano" in r["unidade"]) else 1


def num(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return s


def hdr(ws, row, titles):
    for j, t in enumerate(titles, 1):
        c = ws.cell(row=row, column=j, value=t)
        c.fill, c.font, c.border = HDR_FILL, HDR_FONT, BORDER
        c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
    ws.row_dimensions[row].height = 32


def sheet_items(wb, cfg, res):
    ws = wb.create_sheet(cfg)
    items, _ = read_items(cfg)
    h0 = 6                                   # linha do cabecalho
    first, last = h0 + 1, h0 + len(items)
    tot, cen, cnt = (f"${get_column_letter(I_TOT)}${first}:${get_column_letter(I_TOT)}${last}",
                     f"${get_column_letter(I_CEN)}${first}:${get_column_letter(I_CEN)}${last}",
                     f"${get_column_letter(I_CONTA)}${first}:${get_column_letter(I_CONTA)}${last}")
    ws["A1"] = f"BOM - Chuveiro Circular - {cfg}"
    ws["A1"].font = Font(bold=True, size=14, name="Calibri")
    ws["A2"] = "Total micro [R$] (itens 'ambos' + 'micro'; sem interfaces e consumiveis anuais)"
    ws["A3"] = "Total hibrido [R$] (itens 'ambos' + 'hibrido')"
    for r_, m in ((2, "micro"), (3, "hibrido")):
        ws.cell(row=r_, column=I_TOT, value=f'=SUMIFS({tot},{cen},"ambos",{cnt},1)+SUMIFS({tot},{cen},"{m}",{cnt},1)')
        ws.cell(row=r_, column=I_TOT).number_format = BRL
        ws.cell(row=r_, column=I_TOT).font = Font(bold=True)
        ws.cell(row=r_, column=1).font = Font(bold=True)
    ws["A4"] = "Filtros ativos no cabecalho; 'Total' = Qtd x Preco unit. (formula)."
    ws["A4"].font = Font(italic=True, color="595959", size=9)
    hdr(ws, h0, [c[0] for c in COLS])
    for i, r in enumerate(items):
        row = first + i
        for j, (_, key, _) in enumerate(COLS, 1):
            if j == I_TOT:
                v = f"={get_column_letter(I_QTD)}{row}*{get_column_letter(I_PU)}{row}"
            elif j == I_CONTA:
                v = conta(r)
            else:
                v = num(r[key])
                if v == "-":
                    v = ""
            c = ws.cell(row=row, column=j, value=v)
            c.border = BORDER
            c.alignment = Alignment(vertical="top", wrap_text=j in (3, 4, 5, 12, 13))
            if j == I_TOT or j == I_PU:
                c.number_format = BRL
            if j == I_QTD:
                c.number_format = "#,##0.##"
    for j, (_, _, w) in enumerate(COLS, 1):
        ws.column_dimensions[get_column_letter(j)].width = w
    ws.auto_filter.ref = f"A{h0}:{get_column_letter(len(COLS))}{last}"
    ws.freeze_panes = ws.cell(row=first, column=4)
    ws.sheet_view.zoomScale = 90
    ws.page_setup.orientation = "landscape"
    ws.page_setup.fitToWidth = 1
    ws.page_setup.fitToHeight = 0
    ws.sheet_properties.pageSetUpPr.fitToPage = True
    ws.print_title_rows = f"{h0}:{h0}"
    return ws, first, last


def main():
    with open(os.path.join(ROOT, "model", "results_configs.json"), encoding="utf-8") as fh:
        res = json.load(fh)
    wb = Workbook()
    rs = wb.active
    rs.title = "Resumo"
    ranges = {}
    for cfg in CONFIGS:
        _, first, last = sheet_items(wb, cfg, res)
        ranges[cfg] = (first, last)
    rs["A1"] = "BOM - Chuveiro Circular - resumo por configuracao"
    rs["A1"].font = Font(bold=True, size=14)
    rs["A2"] = "Totais por formula (SUMIFS sobre as abas de itens). Exclui interfaces e consumiveis anuais, como em model/bom.py."
    rs["A2"].font = Font(italic=True, color="595959", size=9)
    titles = ["Configuracao", "Total micro [R$]", "Total hibrido [R$]", "Diferenca hibrido - micro [R$]", "Itens (linhas)",
              "Conferencia vs bom.py (micro)", "Conferencia vs bom.py (hibrido)"]
    hdr(rs, 4, titles)
    r0 = 5
    for i, cfg in enumerate(CONFIGS):
        row = r0 + i
        f, l = ranges[cfg]
        T = f"'{cfg}'!$J${f}:$J${l}"
        C = f"'{cfg}'!$H${f}:$H${l}"
        K = f"'{cfg}'!$K${f}:$K${l}"
        _, totals = read_items(cfg)
        rs.cell(row=row, column=1, value=cfg)
        for col, m in ((2, "micro"), (3, "hibrido")):
            rs.cell(row=row, column=col, value=f'=SUMIFS({T},{C},"ambos",{K},1)+SUMIFS({T},{C},"{m}",{K},1)')
        rs.cell(row=row, column=4, value=f"=C{row}-B{row}")
        rs.cell(row=row, column=5, value=f"=COUNTA('{cfg}'!$A${f}:$A${l})")
        # total publicado pelo bom.py (constante lida do CSV) so para conferir a formula
        rs.cell(row=row, column=8, value=totals.get("micro"))
        rs.cell(row=row, column=9, value=totals.get("hibrido"))
        rs.cell(row=row, column=6, value=f'=IF(ABS(B{row}-H{row})<0.05,"OK","DIVERGE")')
        rs.cell(row=row, column=7, value=f'=IF(ABS(C{row}-I{row})<0.05,"OK","DIVERGE")')
    rs.cell(row=4, column=8, value="bom.py micro [R$]")
    rs.cell(row=4, column=9, value="bom.py hibrido [R$]")
    for c in (8, 9):
        x = rs.cell(row=4, column=c)
        x.fill, x.font, x.border = HDR_FILL, HDR_FONT, BORDER
        x.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
    last_r = r0 + len(CONFIGS) - 1
    tr = last_r + 1
    rs.cell(row=tr, column=1, value="SOMA das 4 configuracoes")
    for col in (2, 3, 4, 5):
        L = get_column_letter(col)
        rs.cell(row=tr, column=col, value=f"=SUM({L}{r0}:{L}{last_r})")
    for col in range(1, 10):
        c = rs.cell(row=tr, column=col)
        c.font, c.fill = Font(bold=True), SUB_FILL
    for row in range(r0, tr + 1):
        for col in range(1, 10):
            c = rs.cell(row=row, column=col)
            c.border = BORDER
            if col in (2, 3, 4, 8, 9):
                c.number_format = BRL
    # projeto por configuracao (lido do results_configs.json)
    p0 = tr + 3
    rs.cell(row=p0 - 1, column=1, value="Equipamentos selecionados (de model/results_configs.json)").font = Font(bold=True)
    hdr(rs, p0, ["Configuracao / modo", "Aquecedor(es)", "Pressurizador", "P requerida [kW]", "Gas por banho", "Un", "Cenario"])
    k = p0 + 1
    for cfg in CONFIGS:
        for m in ("micro", "hibrido"):
            r = res[f"{cfg}/{m}"]
            n = r.get("n_heaters", 1)
            vals = [f"{cfg} / {m}", f"{n}x {r['heater']}", r.get("pump") or "-", round(r["P_req_kW"], 1),
                    round(r["gas_total"]["qty"], 3), r["gas_total"]["unit"], r["label"]]
            for j, v in enumerate(vals, 1):
                c = rs.cell(row=k, column=j, value=v)
                c.border = BORDER
            k += 1
    for j, w in enumerate([30, 34, 30, 22, 22, 24, 40, 18, 18], 1):
        rs.column_dimensions[get_column_letter(j)].width = w
    rs.auto_filter.ref = f"A4:I{last_r}"
    rs.freeze_panes = "B5"
    out = os.path.join(ROOT, "bom", "BOM_Chuveiro_Circular.xlsx")
    wb.save(out)
    recalc(out)
    print("gravado", out)


def recalc(path):
    """Se houver LibreOffice, recalcula e regrava para que os valores em cache das formulas existam (visualizadores sem motor de calculo)."""
    import shutil
    import subprocess
    import tempfile
    so = shutil.which("soffice") or shutil.which("libreoffice")
    if not so:
        return
    with tempfile.TemporaryDirectory() as td:
        try:
            subprocess.run([so, "--headless", "--convert-to", "xlsx", "--outdir", td, path], check=True,
                           capture_output=True, timeout=180, env={**os.environ, "HOME": td})
            tmp = os.path.join(td, os.path.basename(path))
            if os.path.exists(tmp):
                shutil.copyfile(tmp, path)
        except (subprocess.SubprocessError, OSError):
            pass


if __name__ == "__main__":
    main()

"""Regressao dos NUMEROS PUBLICADOS (revisao C1).

Roda os cenarios a partir do config.toml e confere, contra o que o codigo calcula agora:
  * o Anexo A da memoria hidraulica (texto identico ao regenerado);
  * todo numero em prosa entre marcadores <!-- a:... --> / blocos <!-- b:... --> em docs/*.md e README.md;
  * as linhas do T7 (aquecedor, bomba, setpoint, potencia, vazoes, gas por banho), recalculadas aqui
    DIRETAMENTE por scenarios.design (caminho independente do report.py);
  * a BOM (bom/bom.json): projeto por configuracao (bomba, setpoint, aquecedor, potencia, gas, purga) e totais;
  * a faixa do dosador e o volume de purga publicados;
  * ausencia de numeros decimais digitados a mao nas secoes de resultados (5, 7, 8 da memoria hidraulica).
Se algum falhar: rode `make tables bom` (ou `make all`) e reveja a mudanca."""
import json
import os
import re

import pytest

import chuveiro_cli
import scenarios as S
import report as R
import bom as B

ROOT = os.path.join(os.path.dirname(__file__), "..")
MEMO = os.path.join(ROOT, "docs", "memoria_hidraulica_termica.md")
DOSADOR = os.path.join(ROOT, "docs", "memoria_dosador_espuma_limpeza.md")


@pytest.fixture(scope="module", autouse=True)
def cfg():
    c = chuveiro_cli.load_config(os.path.join(ROOT, "config.toml"))
    S.configure({k: v for k, v in c.items() if not k.startswith("_")})
    yield c
    S.configure(None)


def _read(p):
    with open(p, encoding="utf-8") as fh:
        return fh.read()


def test_annex_identical_to_regenerated():
    txt = _read(MEMO)
    head, annex = txt.split(R.ANEXO, 1)
    assert annex.strip() == R.annex_text().strip(), "Anexo A desatualizado: rode `make tables`"


@pytest.mark.parametrize("path", R.doc_paths(ROOT))
def test_markers_identical_to_regenerated(path):
    txt = _read(path)
    assert R.render_markers(txt, R.auto_values(), R.blocks()) == txt, f"numeros desatualizados em {path}"


def _t7_rows():
    txt = _read(MEMO)
    sec = txt.split("### T7. ", 1)[1].split("\n### ", 1)[0]
    rows = {}
    for line in sec.splitlines():
        if line.startswith("| ") and not line.startswith("| cenario"):
            cells = [c.strip() for c in line.strip("|").split("|")]
            rows[cells[0]] = cells
    return rows


def test_t7_rows_match_direct_design():
    """Aquecedor, bomba, setpoint, P instalada, P requerida, vazoes e gas: recalculo direto."""
    rows = _t7_rows()
    assert len(rows) == 32
    for prm in S.all_scenarios(seasons=("inverno",)):
        r = S.design(prm)
        rs = S.evaluate_summer(prm, r)
        for x, lab in ((r, r["label"]), (rs, rs["label"] + " (hardware do inverno)")):
            c = rows[lab]
            assert c[1] == ("sim" if x["ok"] else "NAO"), lab
            assert c[3] == (f"1x {x['pump']}" if x["pump"] else "-"), lab
            assert c[4] == (f"{x['p_set_bar']:.1f}" if x["p_set_bar"] else "nan"), lab
            assert c[5] == f"{x['n_heaters']}x {x['heater'].split(' (')[0]}", lab
            assert float(c[6]) == pytest.approx(round(x["heater_P_util_kW"], 1)), lab
            assert float(c[7]) == pytest.approx(round(x["P_req_kW"], 1)), lab
            assert float(c[8]) == pytest.approx(round(x["Q_micro_lpm"], 1)), lab
            assert float(c[9]) == pytest.approx(round(x["Q_all_lpm"], 1)), lab
            assert c[12] == f"{x['heater_setpoint_C']:.0f}", lab
            assert float(c[14]) == pytest.approx(round(x["gas_total"]["qty"], 3)), lab
            assert float(c[16]) == pytest.approx(round(x["gas_total"]["cost"], 2)), lab


def test_bom_matches_design():
    with open(os.path.join(ROOT, "bom", "bom.json"), encoding="utf-8") as fh:
        pub = json.load(fh)
    for cfg in B.CONFIGS:
        now = B.config_bom(cfg)
        for m in B.MODES:
            a, b = pub[cfg]["projeto"][m], now["projeto"][m]
            for k in ("pump", "p_set_bar", "heater", "P_req_kW", "gas_banho", "ajuste_C", "purga_L", "purga_cons_L", "cortes_termicos"):
                assert a[k] == (float(b[k]) if isinstance(b[k], float) else b[k]), (cfg, m, k)
            assert pub[cfg]["total_brl"][m] == pytest.approx(now["total_brl"][m], abs=0.005), (cfg, m)
        assert len(pub[cfg]["itens"]) == len(now["itens"])
        for it_pub, it_now in zip(pub[cfg]["itens"], now["itens"]):
            assert (it_pub["id"], it_pub["especificacao"], it_pub["quantidade"]) == \
                   (it_now["id"], it_now["especificacao"], float(it_now["quantidade"]) if isinstance(it_now["quantidade"], float) else it_now["quantidade"])


def test_bom_csv_totals_match_json():
    with open(os.path.join(ROOT, "bom", "bom.json"), encoding="utf-8") as fh:
        pub = json.load(fh)
    for cfg in B.CONFIGS:
        txt = _read(os.path.join(ROOT, "bom", f"bom_{cfg}.csv"))
        for m in B.MODES:
            line = next(l for l in txt.splitlines() if l.startswith("TOTAL") and f"/ {m} " in l)
            assert f",{pub[cfg]['total_brl'][m]}," in line


def test_doser_range_and_purge_published():
    """Faixa valida do dosador e volume de purga publicados = recalculo direto (1p)."""
    r = S.design(S.Params(persons=1, mode="micro"))
    env, ok, tol = R.doser_envelope(r)
    txt = _read(DOSADOR)
    assert f"<!-- a:purga_V_1p -->{R.br(r['purge']['V_total_L'], 2)}<!-- /a -->" in txt
    lo, hi = env["q_valid"]
    assert f"**{R.rng(lo, hi, 1, 'L/min')}**" in txt
    assert ok


def test_purge_range_and_heater_setpoints_published():
    """R2: faixa de purga (N5) e ajustes/travas dos aquecedores (N1) publicados = recalculo direto."""
    p = S.Params(persons=1, mode="micro")
    r = S.design(p)
    pr = S.torso_purge_range(p, r)
    txt = _read(DOSADOR)
    assert f"<!-- a:purga_faixa_1p -->{R.rng(pr['V_nom_L'], pr['V_cons_L'], 1, 'L')}<!-- /a -->" in txt
    assert f"<!-- a:purga_tproc_1p -->{R.br(pr['t_procedimento_s'], 0)}<!-- /a -->" in txt
    memo = _read(MEMO)
    t14d = memo.split("### T14d. ", 1)[1].split("\n### ", 1)[0]
    for h in S.HEATERS:
        line = next(l for l in t14d.splitlines() if l.startswith(f"| {h.name.split(' (')[0]} |"))
        assert ("NAO documentada" in line) == (not h.lockable)


def test_no_handtyped_decimals_in_result_sections():
    """Secoes 5, 7 e 8 da memoria hidraulica: nenhum numero decimal fora de marcador."""
    txt = _read(MEMO)
    for start, end in (("## 5. ", "## 6. "), ("## 7. ", "## 8. "), ("## 8. ", "## 9. ")):
        sec = txt.split(start, 1)[1].split(end, 1)[0]
        sec = re.sub(r"<!-- a:[\w\-]+ -->.*?<!-- /a -->", "", sec, flags=re.S)
        sec = re.sub(r"\$[^$]*\$", "", sec)                     # formulas (criterios, nao resultados)
        sec = re.sub(r"`[^`]*`", "", sec)
        found = re.findall(r"\d+,\d+", sec)
        assert not found, (start, found)


def test_r3_scald_protection_hammer_and_relief_published():
    """R3: corte termoativado, transitorio, golpe com margem de Michaud, desligamento a 2,7 L/min e
    alivio em abertura plena publicados = recalculo direto."""
    memo = _read(MEMO)
    v = R.auto_values()
    for k in ("tafr_model", "tafr_T", "tafr_qmax", "tafr_dp_range", "tafr_n_range", "tafr_margin", "transient_peak_range",
              "transient_V_range", "hammer_1s_eff", "hammer_spec_eff", "hammer_treq", "t_close_spec", "q_off",
              "q_heater_min_range", "relief_full_open_bar", "static_relief", "dp_tafr_trip"):
        assert f"<!-- a:{k} -->{v[k]}<!-- /a -->" in memo, k
    grav = [S.design(S.Params(persons=pe, mode=m)) for pe in (1, 2) for m in ("micro", "hibrido")]
    assert v["tafr_n_range"] == f"{min(r['tafr']['n_total'] for r in grav)} a {max(r['tafr']['n_total'] for r in grav)}"
    assert v["static_relief"] == R.br(max(r["checks"]["static_relief_mca"] for r in grav), 1)
    assert "### T14e. " in memo
    t14e = memo.split("### T14e. ", 1)[1].split("\n### ", 1)[0]
    for r in grav:
        assert any(l.startswith(f"| {r['label']} |") for l in t14e.splitlines()), r["label"]

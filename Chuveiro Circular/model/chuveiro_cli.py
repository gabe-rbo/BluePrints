"""
chuveiro_cli.py - linha de comando do projeto (`chuveiro ...` apos `pip install -e .`).

    chuveiro tests       roda o pytest
    chuveiro results     results.json (todos os cenarios) + results_configs.json (4 configuracoes)
    chuveiro tables      regenera o Anexo A da memoria e TODOS os numeros marcados em docs/*.md e README.md (report.py --inject)
    chuveiro bom         bom/bom.csv, bom/bom.json e bom/bom_<config>.csv
    chuveiro drawings    drawings/hidraulico_<config>.svg (+ desenhos de geometria se R for automatico)
    chuveiro all         tudo acima, nessa ordem
Opcao global: --config caminho/para/config.toml (default: ./config.toml na raiz do repositorio)
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tomllib

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def load_config(path=None) -> dict:
    """Le o TOML e traduz para as chaves de scenarios.configure()."""
    path = path or os.path.join(ROOT, "config.toml")
    with open(path, "rb") as fh:
        t = tomllib.load(fh)
    i, c, h = t.get("instalacao", {}), t.get("clima", {}), t.get("hidraulica", {})
    cfg = {"z_tank": i.get("altura_caixa_m", 3.5), "p_rede_mca": i.get("pressao_rede_mca", 15.0),
           "fuel": i.get("combustivel", "GLP"), "L_line": i.get("comprimento_linha_m", 8.0),
           "supply": i.get("alimentacao", "gravidade"),
           "T_cold_inverno": c.get("t_agua_fria_inverno_C", 17.0), "T_cold_verao": c.get("t_agua_fria_verao_C", 25.0),
           "regulators": bool(h.get("reguladores", True)), "reg_type": h.get("tipo_regulador", "E-LP")}
    if i.get("raio_m"):
        cfg["R"] = float(i["raio_m"])
    cfg["_configuracao"] = i.get("configuracao", "espiral_1p")
    return cfg


def _apply(path):
    import scenarios as S
    cfg = load_config(path)
    S.configure({k: v for k, v in cfg.items() if not k.startswith("_")})
    return cfg


def cmd_tests(a, cfg):
    return subprocess.call([sys.executable, "-m", "pytest", "-q", ROOT])


def cmd_results(a, cfg):
    import scenarios as S
    S.write_results(os.path.join(HERE, "results.json"), fuels=(cfg["fuel"],) if a.only_config_fuel else ("GLP", "GN"))
    out = {}
    for lay in ("espiral_1p", "espiral_2p", "cilindro_porta_1p", "cilindro_porta_2p"):
        for mode in ("micro", "hibrido"):
            r = S.design(S.Params(persons=2 if lay.endswith("2p") else 1, mode=mode, layout=lay))
            r.pop("_hw", None)
            out[f"{lay}/{mode}"] = r
    with open(os.path.join(HERE, "results_configs.json"), "w") as fh:
        json.dump(S._jsonable(out), fh, indent=1, default=str)
    print("results.json, results_configs.json gravados")
    return 0


def cmd_tables(a, cfg):
    import report
    report.inject(os.path.join(ROOT, "docs", "memoria_hidraulica_termica.md"))
    print("Anexo A e marcadores <!-- a:/b: --> regenerados em docs/*.md e README.md")
    return 0


def cmd_bom(a, cfg):
    import bom
    bom.build_all(os.path.join(ROOT, "bom"))
    return 0


def cmd_drawings(a, cfg):
    import draw_hidraulico
    import draw_dosador as DD
    for pth in draw_hidraulico.draw_all(os.path.join(ROOT, "drawings")):
        print(pth)
    D = DD.GroovedNeedleDoser()
    DD.corte(); DD.explodida(); DD.perfil(D); DD.curva(D); DD.arranjo()
    print("drawings/dosador/*.svg")
    if "R" in cfg:
        print("AVISO: raio R customizado; os desenhos de geometria (make_drawings.py) usam o raio automatico e nao foram regenerados.")
    else:
        import make_drawings
        import geometry
        make_drawings.run(list(geometry.CONFIGS))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(prog="chuveiro", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["tests", "results", "tables", "bom", "drawings", "all"])
    ap.add_argument("--config", default=None)
    ap.add_argument("--only-config-fuel", action="store_true", help="results.json so com o combustivel do config")
    ap.add_argument("--skip-tests", action="store_true")
    a = ap.parse_args(argv)
    cfg = _apply(a.config)
    print(f"config: {a.config or 'config.toml'} -> reguladores por ramal={cfg['regulators']} ({cfg['reg_type']}), {cfg['supply']}, {cfg['fuel']}, "
          f"caixa {cfg['z_tank']} m, linha {cfg['L_line']} m, configuracao {cfg['_configuracao']}")
    seq = {"tests": [cmd_tests], "results": [cmd_results], "tables": [cmd_tables], "bom": [cmd_bom], "drawings": [cmd_drawings],
           "all": ([] if a.skip_tests else [cmd_tests]) + [cmd_results, cmd_tables, cmd_bom, cmd_drawings]}[a.cmd]
    for f in seq:
        rc = f(a, cfg)
        if rc:
            return rc
    return 0


if __name__ == "__main__":
    sys.exit(main())

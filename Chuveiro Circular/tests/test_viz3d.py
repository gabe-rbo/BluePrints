"""Testes das visualizacoes 3D (model/viz3d.py)."""
import json
import os
import re

import numpy as np
import pytest

import geometry as g
import viz3d as v

NAMES = list(g.CONFIGS)
CFG = {"R": None, "configuracao": "espiral_1p"}


@pytest.fixture(scope="module")
def out(tmp_path_factory):
    d = tmp_path_factory.mktemp("3d")
    infos = {n: v.generate(n, str(d), CFG, step=False, png=False, verbose=False) for n in NAMES}
    return d, infos


def _scene(html_path):
    txt = open(html_path, encoding="utf-8").read()
    m = re.search(r'<script id="scene-data" type="application/json">(.*?)</script>', txt, re.S)
    return txt, json.loads(m.group(1).replace("<\\/", "</"))


@pytest.mark.parametrize("name", NAMES)
def test_files_generated(out, name):
    d, infos = out
    for f in infos[name]["files"]:
        if f in ("index.html", "info.json") or f.endswith(".stl"):
            assert os.path.getsize(d / name / f) > 0, f
    assert (d / name / "parede.stl").exists() and (d / name / "arcos.stl").exists()
    assert (d / name / "estrutura.stl").exists() and (d / name / "maquete_1a20_completa.stl").exists()
    assert ("porta.stl" in infos[name]["files"]) == name.startswith("cilindro")


@pytest.mark.parametrize("name", NAMES)
def test_stl_meshes_closed(out, name):
    d, infos = out
    stls = [f for f in infos[name]["files"] if f.endswith(".stl")]
    assert len(stls) >= 10
    for f in stls:
        V, F = v.read_stl(str(d / name / f))
        assert v.is_closed(V, F), f"{f} nao e fechada (watertight)"
        assert v.signed_volume(V, F) > 0, f"{f} com normais invertidas"
        assert infos[name]["closed"][f]
    try:
        import trimesh
    except ImportError:
        return
    for f in ("parede.stl", "maquete_1a20_parede.stl", "maquete_1a20_base.stl"):
        m = trimesh.load(str(d / name / f))
        assert m.is_watertight and m.is_winding_consistent and m.volume > 0


@pytest.mark.parametrize("name", NAMES)
def test_html_nozzle_count_matches_geometry(out, name):
    d, _ = out
    txt, S = _scene(d / name / "index.html")
    _, _, noz = g.build(name)
    assert len(S["nozzles"]) == len(noz)
    assert f'data-n-bicos="{len(noz)}"' in txt
    assert {n["zone"] for n in S["nozzles"]} == {n.zone for n in noz}
    for a, b in zip(S["nozzles"], noz):
        assert np.allclose(a["p"], b.pos, atol=1e-3) and np.allclose(a["d"], b.dir, atol=1e-4)
    assert "cdn.jsdelivr.net" in txt


@pytest.mark.parametrize("name", NAMES)
def test_wall_orientation_scale_and_nozzles_inside(out, name):
    d, _ = out
    p, wall, noz = g.build(name)
    V, F = v.read_stl(str(d / name / "parede.stl"))          # mm
    vol = v.signed_volume(V, F) / 1e9                         # m3
    esperado = wall.arc_length() * p.t * p.wall_height
    assert vol == pytest.approx(esperado, rel=0.02)           # parede nao invertida, escala em mm certa
    assert V[:, 2].max() == pytest.approx(p.wall_height * 1000, abs=1e-2)
    for n in noz:                                             # bicos de parede: dentro do furo, a poucos cm da face
        if n.theta is not None:
            r = np.hypot(*n.pos[:2])
            assert p.R - 0.05 < r < p.R


@pytest.mark.parametrize("name", NAMES)
def test_maquete_scale_and_min_wall(out, name):
    d, infos = out
    p, _, _ = g.build(name)
    m = infos[name]["maquete"]
    assert m["wall_thickness_mm"] >= v.MIN_WALL_MM
    assert m["height_mm"] == pytest.approx(p.wall_height * 1000 / v.SCALE_MAQUETE, abs=0.01)
    V, F = v.read_stl(str(d / name / "maquete_1a20_parede.stl"))
    assert V[:, 2].max() == pytest.approx(m["height_mm"], abs=1e-2)
    # espessura medida: area de secao = volume / (comprimento * altura) ~ t escalado
    _, wall, _ = g.build(name)
    t_med = v.signed_volume(V, F) / (wall.arc_length() * 1000 / v.SCALE_MAQUETE * m["height_mm"])
    assert t_med >= v.MIN_WALL_MM * 0.98


def test_thin_wall_is_thickened_in_maquete(tmp_path):
    info = v.generate("espiral_1p", str(tmp_path), {"R": None}, step=False, png=False, verbose=False)
    sc = v.build_scene("espiral_1p")
    sc["params"] = type(sc["params"])(**{**sc["params"].__dict__, "t": 0.015})   # 15 mm -> 0,75 mm na escala
    _, meta = v.build_maquete(sc)
    assert meta["wall_thickness_true_scaled_mm"] < v.MIN_WALL_MM <= meta["wall_thickness_mm"]
    assert info["n_nozzles"] > 0


def test_works_without_results(tmp_path):
    empty = tmp_path / "vazio"
    empty.mkdir()
    info = v.generate("espiral_1p", str(tmp_path / "o"), CFG, step=False, png=False, results_dir=str(empty), verbose=False)
    assert info["flow_modes"] == []
    _, S = _scene(tmp_path / "o" / "espiral_1p" / "index.html")
    assert S["flow_modes"] == [] and all(n["flow"] == {} for n in S["nozzles"])


def test_flow_results_used_when_present(out):
    d, infos = out
    if not infos["espiral_1p"]["flow_modes"]:
        pytest.skip("sem model/results*.json")
    _, S = _scene(d / "espiral_1p" / "index.html")
    micro = sum(n["flow"]["micro"] for n in S["nozzles"])
    r = v.load_results("espiral_1p")["micro"]
    assert micro == pytest.approx(r["Q_micro_lpm"], rel=0.02)


def test_radius_from_config(tmp_path):
    info = v.generate("cilindro_porta_1p", str(tmp_path), {"R": 0.85}, step=False, png=False, verbose=False)
    assert info["R"] == pytest.approx(0.85)


def test_png_and_index(tmp_path):
    info = v.generate("espiral_1p", str(tmp_path), CFG, step=False, png=True, verbose=False)
    png = tmp_path / "espiral_1p" / "render.png"
    assert png.exists() and png.stat().st_size > 20_000
    v.write_index(str(tmp_path), {"espiral_1p": info}, CFG)
    assert 'href="espiral_1p/index.html"' in (tmp_path / "index.html").read_text()


def test_step_export(tmp_path):
    pytest.importorskip("cadquery")
    info = v.generate("espiral_1p", str(tmp_path), CFG, step=True, png=False, verbose=False)
    assert info["step"] == "modelo.step"
    assert os.path.getsize(tmp_path / "espiral_1p" / "modelo.step") > 50_000

"""
viz3d.py -- Visualizacoes 3D do chuveiro (HTML interativo, STL/STEP, maquete 1:20, PNG).

Para cada configuracao de geometry.CONFIGS gera em drawings/3d/<config>/:
    index.html            three.js (CDN jsdelivr), orbita, camadas, legenda, cor por vazao (se houver results*.json)
    parede.stl, arcos.stl, estrutura.stl, bicos.stl, manequim.stl, [porta.stl]   escala 1:1, em mm
    modelo.step           (opcional; precisa de cadquery: pip install -e .[viz])
    maquete_1a20_*.stl    maquete para impressora 3D (escala 1:20, espessura de parede >= 1,2 mm)
    render.png            vista isometrica estatica (matplotlib) com os jatos visiveis
    info.json             metadados (n de bicos, espessuras, arquivos gerados)
e a pagina drawings/3d/index.html com os links.

Uso:
    python model/viz3d.py                  # as 4 configuracoes (+ STEP se cadquery instalado)
    python model/viz3d.py --only espiral_1p --no-step --no-png --out /tmp/3d

Tudo vem de geometry.build() e de config.toml ([instalacao].raio_m sobrescreve o raio R).
Somente numpy e matplotlib sao obrigatorios (STL e a checagem de malha fechada sao proprios).
Convencoes: z para cima, z = 0 no piso, metros nas estruturas internas; STL em mm.
"""
from __future__ import annotations

import argparse
import glob
import html as _html
import json
import os
import struct
import sys
import tomllib
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import geometry as g  # noqa: E402

OUT_DIR = os.path.join(ROOT, "drawings", "3d")

# ------------------------------------------------------------------------------------------
# constantes de apresentacao e de projeto (esquematicas, nao vem da geometria)
# ------------------------------------------------------------------------------------------
# zona do torso (nome unico desde a revisao I8 / M-b)
TORSO = "torso"
ZONE_COLORS = {"teto": "#4e79a7", "ombros": "#f28e2b", "torso": "#59a14f",
               "pernas": "#e15759", "diagonais": "#b07aa1"}
ZONE_LABELS = {"teto": "Teto (chuva + anel)", "ombros": "Ombros", "torso": "Torso",
               "pernas": "Pernas", "diagonais": "Diagonais"}
ZONE_ORDER = ("teto", "ombros", "diagonais", TORSO, "pernas")
MICRO_ZONES = ("pernas", "torso")

R_RING_PIPE = 0.006       # arcos de distribuicao: SS12 -> raio externo 6 mm
R_RISER_PIPE = 0.009      # tubos verticais e braco do teto: SS18
R_NOZZLE_BODY = 0.005     # corpo do bico (esquematico)
NOZZLE_BODY_LEN = 0.02
KEG_D, KEG_H = 0.115, 0.15          # keg de bolsa 1,5 L do dosador (esquematico)
BLOCK = (0.10, 0.07, 0.08)          # bloco venturi/agulha/AVB (esquematico)
FLOOR_MARGIN = 0.20
DRAIN_R = 0.06
FLOOR_T = 0.04

SCALE_MAQUETE = 20.0
MIN_WALL_MM = 1.2           # espessura minima de parede na maquete (na escala)
MIN_ROD_MM = 1.6            # diametro minimo de hastes/tubos na maquete
PEG_D_MM = 1.2              # diametro dos pinos de bico na maquete
PLATE_T_MM = 3.0            # espessura da base da maquete


# ------------------------------------------------------------------------------------------
# configuracao
# ------------------------------------------------------------------------------------------
def load_config(path: str | None = None) -> dict:
    path = path or os.path.join(ROOT, "config.toml")
    out = {"R": None, "configuracao": "espiral_1p"}
    try:
        with open(path, "rb") as fh:
            t = tomllib.load(fh)
        i = t.get("instalacao", {})
        if i.get("raio_m"):
            out["R"] = float(i["raio_m"])
        out["configuracao"] = i.get("configuracao", out["configuracao"])
    except FileNotFoundError:
        pass
    return out


# ------------------------------------------------------------------------------------------
# primitivas de malha (V: (n,3) float, F: (m,3) int). Todas retornam solidos fechados e orientados.
# ------------------------------------------------------------------------------------------
def _merge(meshes):
    meshes = [m for m in meshes if m is not None and len(m[1])]
    if not meshes:
        return np.zeros((0, 3)), np.zeros((0, 3), int)
    Vs, Fs, off = [], [], 0
    for V, F in meshes:
        Vs.append(V)
        Fs.append(F + off)
        off += len(V)
    return np.vstack(Vs), np.vstack(Fs)


def _quads(q):
    q = np.asarray(q, int).reshape(-1, 4)
    return np.vstack([q[:, [0, 1, 2]], q[:, [0, 2, 3]]])


def signed_volume(V, F):
    a, b, c = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
    return float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6.0)


def _orient(V, F):
    """Garante volume positivo (normais para fora)."""
    return (V, F[:, ::-1].copy()) if signed_volume(V, F) < 0 else (V, F)


def is_closed(V, F, tol: float = 1e-7) -> bool:
    """Malha fechada, orientavel e 2-manifold: cada aresta dirigida aparece uma vez e a oposta tambem."""
    if len(F) == 0:
        return False
    key = np.round(V / tol).astype(np.int64)
    _, inv = np.unique(key, axis=0, return_inverse=True)
    inv = inv.ravel()
    Fi = inv[F]
    if np.any((Fi[:, 0] == Fi[:, 1]) | (Fi[:, 1] == Fi[:, 2]) | (Fi[:, 0] == Fi[:, 2])):
        keep = ~((Fi[:, 0] == Fi[:, 1]) | (Fi[:, 1] == Fi[:, 2]) | (Fi[:, 0] == Fi[:, 2]))
        Fi = Fi[keep]
    e = np.concatenate([Fi[:, [0, 1]], Fi[:, [1, 2]], Fi[:, [2, 0]]])
    cnt = Counter(map(tuple, e))
    if any(c != 1 for c in cnt.values()):
        return False
    return all((b, a) in cnt for (a, b) in cnt)


def tube(path, r_n, r_b=None, n: int = 14, closed: bool = False, N0=None, caps: bool = True):
    """Varre uma secao (eliptica) ao longo de `path` (m,3). r_n, r_b: escalar ou (m,) nas direcoes N e B."""
    P = np.asarray(path, float)
    m = len(P)
    r_n = np.broadcast_to(np.asarray(r_n, float), (m,))
    r_b = r_n if r_b is None else np.broadcast_to(np.asarray(r_b, float), (m,))
    if closed:
        T = np.roll(P, -1, 0) - np.roll(P, 1, 0)
    else:
        T = np.gradient(P, axis=0)
    T /= np.linalg.norm(T, axis=1, keepdims=True)
    N = np.zeros_like(P)
    if N0 is None:
        a = np.array([0, 0, 1.0]) if abs(T[0, 2]) < 0.9 else np.array([1.0, 0, 0])
        N0 = np.cross(a, T[0])
    N0 = np.asarray(N0, float)
    N0 = N0 - T[0] * (N0 @ T[0])
    N[0] = N0 / np.linalg.norm(N0)
    for i in range(1, m):
        v = N[i - 1] - T[i] * (N[i - 1] @ T[i])
        N[i] = v / np.linalg.norm(v)
    B = np.cross(T, N)
    ph = 2 * np.pi * np.arange(n) / n
    ring = (N[:, None, :] * (r_n[:, None, None] * np.cos(ph)[None, :, None])
            + B[:, None, :] * (r_b[:, None, None] * np.sin(ph)[None, :, None]))
    V = (P[:, None, :] + ring).reshape(-1, 3)
    idx = np.arange(m * n).reshape(m, n)
    q = []
    last = m if closed else m - 1
    for i in range(last):
        i2 = (i + 1) % m
        for j in range(n):
            j2 = (j + 1) % n
            q.append([idx[i, j], idx[i, j2], idx[i2, j2], idx[i2, j]])
    F = _quads(q)
    if not closed and caps:
        c0, c1 = len(V), len(V) + 1
        V = np.vstack([V, P[0], P[-1]])
        cf = []
        for j in range(n):
            j2 = (j + 1) % n
            cf.append([c0, idx[0, j2], idx[0, j]])
            cf.append([c1, idx[-1, j], idx[-1, j2]])
        F = np.vstack([F, np.array(cf)])
    return _orient(V, F)


def cylinder(p0, p1, r, n: int = 14):
    return tube(np.array([p0, p1], float), r, n=n)


def box(center, size, axes):
    """Caixa orientada. axes: 3 vetores unitarios (colunas locais x, y, z)."""
    c = np.asarray(center, float)
    ax = np.asarray(axes, float)
    h = np.asarray(size, float) / 2
    V = []
    for sx in (-1, 1):
        for sy in (-1, 1):
            for sz in (-1, 1):
                V.append(c + sx * h[0] * ax[0] + sy * h[1] * ax[1] + sz * h[2] * ax[2])
    V = np.array(V)
    q = [[0, 1, 3, 2], [4, 6, 7, 5], [0, 4, 5, 1], [2, 3, 7, 6], [0, 2, 6, 4], [1, 5, 7, 3]]
    return _orient(V, _quads(q))


def strip(inner_xy, outer_xy, z0, z1):
    """Parede de espessura variavel: percurso anti-horario, `inner` a esquerda (lado do centro)."""
    I = np.asarray(inner_xy, float)
    O = np.asarray(outer_xy, float)
    m = len(I)
    Ib = np.c_[I, np.full(m, z0)]
    Ob = np.c_[O, np.full(m, z0)]
    It = np.c_[I, np.full(m, z1)]
    Ot = np.c_[O, np.full(m, z1)]
    V = np.vstack([Ib, Ob, It, Ot])
    ib, ob, it, ot = (np.arange(m) + k * m for k in range(4))
    q = []
    for i in range(m - 1):
        j = i + 1
        q.append([ib[j], ib[i], it[i], it[j]])          # face interna
        q.append([ob[i], ob[j], ot[j], ot[i]])          # face externa
        q.append([ib[i], ob[i], ob[j], ib[j]][::-1])    # fundo (-z)
        q.append([it[i], ot[i], ot[j], it[j]])          # topo (+z)
    q.append([ib[0], ob[0], ot[0], it[0]])              # tampa inicial
    q.append([it[-1], ot[-1], ob[-1], ib[-1]])          # tampa final
    return _orient(V, _quads(q))


def plate_with_hole(xmin, xmax, ymin, ymax, z0, z1, hole_c, hole_r, n_hole: int = 48):
    """Placa retangular com furo circular (ralo): malha fechada."""
    cx, cy = hole_c
    corners = [np.arctan2(y - cy, x - cx) % (2 * np.pi) for x, y in
               [(xmax, ymax), (xmin, ymax), (xmin, ymin), (xmax, ymin)]]
    ang = np.unique(np.round(np.concatenate([np.linspace(0, 2 * np.pi, n_hole, endpoint=False), corners]), 12))
    K = len(ang)
    d = np.stack([np.cos(ang), np.sin(ang)], 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        tx = np.where(d[:, 0] > 1e-12, (xmax - cx) / d[:, 0], np.where(d[:, 0] < -1e-12, (xmin - cx) / d[:, 0], np.inf))
        ty = np.where(d[:, 1] > 1e-12, (ymax - cy) / d[:, 1], np.where(d[:, 1] < -1e-12, (ymin - cy) / d[:, 1], np.inf))
    tt = np.minimum(tx, ty)
    Pxy = np.array([cx, cy]) + d * tt[:, None]
    Hxy = np.array([cx, cy]) + d * hole_r
    Ht, Hb = np.c_[Hxy, np.full(K, z1)], np.c_[Hxy, np.full(K, z0)]
    Pt, Pb = np.c_[Pxy, np.full(K, z1)], np.c_[Pxy, np.full(K, z0)]
    V = np.vstack([Ht, Hb, Pt, Pb])
    ht, hb, pt, pb = (np.arange(K) + k * K for k in range(4))
    q = []
    for k in range(K):
        k2 = (k + 1) % K
        q.append([ht[k], pt[k], pt[k2], ht[k2]])        # topo
        q.append([hb[k2], pb[k2], pb[k], hb[k]])        # fundo
        q.append([pb[k], pb[k2], pt[k2], pt[k]])        # lateral externa
        q.append([hb[k2], hb[k], ht[k], ht[k2]])        # parede do furo
    return _orient(V, _quads(q))


def xform(mesh, R=None, t=(0, 0, 0), s=1.0):
    V, F = mesh
    V = V * s
    if R is not None:
        V = V @ np.asarray(R, float).T
    return V + np.asarray(t, float), F


def rot_z(psi):
    c, s = np.cos(psi), np.sin(psi)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1.0]])


# ------------------------------------------------------------------------------------------
# E/S de malhas
# ------------------------------------------------------------------------------------------
def write_stl(path, mesh, scale: float = 1.0, name: str = "chuveiro"):
    """STL binario. `scale` multiplica as coordenadas (m -> mm: 1000)."""
    V, F = mesh
    V = V * scale
    tri = V[F]
    n = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    ln = np.linalg.norm(n, axis=1, keepdims=True)
    n = n / np.where(ln > 0, ln, 1.0)
    rec = np.zeros(len(F), dtype=[("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")])
    rec["n"], rec["v"] = n, tri
    with open(path, "wb") as fh:
        fh.write(name.encode()[:80].ljust(80, b" "))
        fh.write(struct.pack("<I", len(F)))
        fh.write(rec.tobytes())


def read_stl(path):
    """Le STL binario -> (V, F) com vertices unificados."""
    with open(path, "rb") as fh:
        fh.read(80)
        n = struct.unpack("<I", fh.read(4))[0]
        rec = np.frombuffer(fh.read(n * 50), dtype=[("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")])
    V = rec["v"].reshape(-1, 3).astype(float)
    key = np.round(V, 4)
    U, inv = np.unique(key, axis=0, return_inverse=True)
    return U, inv.ravel().reshape(-1, 3)


# ------------------------------------------------------------------------------------------
# resultados hidraulicos (opcionais)
# ------------------------------------------------------------------------------------------
def load_results(name: str, model_dir: str = HERE) -> dict:
    """{'micro': {...}, 'hibrido': {...}} a partir de model/results*.json (ausente -> {})."""
    found = {}
    for path in sorted(glob.glob(os.path.join(model_dir, "results*.json"))):
        try:
            with open(path) as fh:
                d = json.load(fh)
        except Exception:
            continue
        if isinstance(d, dict):
            for mode in ("micro", "hibrido"):
                r = d.get(f"{name}/{mode}")
                if isinstance(r, dict) and "regulators" in r:
                    found.setdefault(mode, r)
        elif isinstance(d, list):
            for r in d:
                if isinstance(r, dict) and r.get("layout") == name and "regulators" in r:
                    lab = r.get("label", "")
                    mode = "hibrido" if "-hibrido-" in lab else "micro" if "-micro-" in lab else None
                    if mode:
                        found.setdefault(mode, r)
    return found


def nozzle_flows(noz, rings, results: dict) -> dict:
    """Vazao por bico [L/min] por cenario. Micro (pernas+torso): vazao do regulador do arco / n bicos.
    Demais zonas: 0 no cenario micro; no hibrido, q nominal reescalado para fechar Q_all - Q_micro (estimativa)."""
    out = {}
    micro_rings = sorted([r for r in rings if r["zone"] in MICRO_ZONES], key=lambda r: r["z"])
    for mode, r in results.items():
        flows = r.get("regulators", {}).get("flows_lpm")
        if not flows or len(flows) != len(micro_rings):
            continue
        q = np.zeros(len(noz))
        for k, ring in enumerate(micro_rings):
            for i in ring["ids"]:
                q[i] = flows[k] / len(ring["ids"])
        if mode == "hibrido":
            others = [i for i, n in enumerate(noz) if n.zone not in MICRO_ZONES]
            extra = float(r.get("Q_all_lpm", 0)) - float(r.get("Q_micro_lpm", 0))
            nom = np.array([noz[i].q for i in others])
            if len(others) and extra > 0:
                q[others] = nom * extra / nom.sum()
        out[mode] = [round(float(x), 4) for x in q]
    return out


# ------------------------------------------------------------------------------------------
# construcao da cena
# ------------------------------------------------------------------------------------------
def _ring_groups(noz):
    groups = {}
    for i, n in enumerate(noz):
        if n.theta is not None:
            groups.setdefault((n.zone, round(float(n.pos[2]), 3)), []).append(i)
    rings = []
    for (zone, z), ids in sorted(groups.items(), key=lambda kv: kv[0][1]):
        th = np.array([noz[i].theta for i in ids])
        rings.append(dict(zone=zone, z=z, ids=ids, th0=float(th.min()), th1=float(th.max())))
    return rings


def _jet_length(n, st, an):
    if n.theta is not None:
        c = st[n.station]
        dh = np.linalg.norm(n.pos[:2] - c)
        dxy = np.linalg.norm(n.dir[:2])
        return float(min(dh / max(dxy, 1e-6), 1.8))
    dz = -n.dir[2]
    return float(max((n.pos[2] - an.z_acromion) / max(dz, 1e-6), 0.3))


def build_scene(name: str, R: float | None = None, results: dict | None = None):
    """Constroi geometria (malhas em metros) e metadados. R sobrescreve o raio (config.toml)."""
    anthro = g.Anthropometry()
    ov = {"R": R} if R else {}
    p, wall, noz = g.build(name, anthro=anthro, **ov)
    body = g.BodyModel(anthro)
    st = g.stations(p, wall)
    rings = _ring_groups(noz)
    Rc = p.R + p.t / 2
    theta_r = min(r["th0"] for r in rings) - 0.02 / p.R      # tubos verticais: junto ao labio da porta

    # ---- parede
    n = 900 if p.variant == "spiral" else 360
    inner, outer = wall.face_polyline(-1, n), wall.face_polyline(+1, n)
    wall_mesh = strip(inner, outer, 0.0, p.wall_height)
    door_mesh = None
    if p.variant == "cylinder":
        a0, a1 = wall.leaf(0.0)
        ph = np.linspace(a0, a1, 120)
        rin, rout = wall.R_track - p.door_thickness / 2, wall.R_track + p.door_thickness / 2
        door_mesh = strip(rin * np.c_[np.cos(ph), np.sin(ph)], rout * np.c_[np.cos(ph), np.sin(ph)],
                          0.0, p.wall_height)

    # ---- piso com ralo
    allxy = np.vstack([inner, outer] + ([door_mesh[0][:, :2]] if door_mesh else []))
    xmin, ymin = allxy.min(0) - FLOOR_MARGIN
    xmax, ymax = allxy.max(0) + FLOOR_MARGIN
    floor_mesh = plate_with_hole(xmin, xmax, ymin, ymax, -FLOOR_T, 0.0, (0.0, 0.0), DRAIN_R)
    bbox = (xmin, xmax, ymin, ymax)

    # ---- arcos de distribuicao, tubos verticais, bracos do teto, ramais
    arcs, stubs = [], []
    for r in rings:
        a1 = r["th1"] + 0.02 / p.R
        ph = np.linspace(theta_r, a1, max(8, int((a1 - theta_r) * 40)))
        arcs.append(tube(np.c_[Rc * np.cos(ph), Rc * np.sin(ph), np.full(len(ph), r["z"])], R_RING_PIPE, n=12))
        for i in r["ids"]:
            nz = noz[i]
            rad = np.array([np.cos(nz.theta), np.sin(nz.theta), 0.0])
            stubs.append(cylinder(np.r_[Rc * rad[:2], nz.pos[2]], nz.pos, 0.004, n=8))
    zc = p.ceiling_z
    z_pipe = zc + R_RISER_PIPE + 0.012
    riser_top = z_pipe
    riser = cylinder([Rc * np.cos(theta_r), Rc * np.sin(theta_r), 0.0],
                     [Rc * np.cos(theta_r), Rc * np.sin(theta_r), riser_top], R_RISER_PIPE)
    ceil = []
    r_sh = None
    for k, c in enumerate(st):
        a = np.array([Rc * np.cos(theta_r), Rc * np.sin(theta_r), z_pipe])
        b = np.array([c[0], c[1], z_pipe])
        ceil.append(cylinder(a, b, R_RISER_PIPE * 0.8))
        ph = np.linspace(0, 2 * np.pi, 72, endpoint=False)
        ceil.append(tube(np.c_[c[0] + 0.30 * np.cos(ph), c[1] + 0.30 * np.sin(ph), np.full(72, z_pipe)],
                         R_RING_PIPE * 0.8, n=10, closed=True))
        ceil.append(cylinder(np.r_[c, z_pipe], np.r_[c, zc], 0.005, n=8))     # prumo do disco de chuva
    for nz in noz:
        if nz.theta is None and np.linalg.norm(nz.pos[:2] - st[nz.station]) > 0.12:
            stubs.append(cylinder(nz.pos, np.r_[nz.pos[:2], z_pipe], 0.004, n=8))   # prumo dos bicos do anel

    # ---- dosador (esquematico): keg + bloco ao lado do tubo vertical, na altura do torso
    tr = [r for r in rings if r["zone"] == "torso"]
    z_d = float(np.mean([r["z"] for r in tr])) if tr else 1.2
    er = np.array([np.cos(theta_r), np.sin(theta_r), 0.0])
    et = np.array([-np.sin(theta_r), np.cos(theta_r), 0.0])
    ez = np.array([0, 0, 1.0])
    r_out = (wall.R_track + p.door_thickness / 2) if p.variant == "cylinder" else (p.R + p.t)
    r_keg = r_out + 0.03 + KEG_D / 2             # fora da parede (e do trilho da porta, no cilindro)
    keg_c = np.r_[r_keg * er[:2], z_d]
    keg = tube(np.array([keg_c - ez * KEG_H / 2, keg_c + ez * KEG_H / 2]), KEG_D / 2, n=24)
    blk = box(keg_c + ez * (KEG_H / 2 + BLOCK[2] / 2), BLOCK, [er, et, ez])
    branch = cylinder(np.r_[Rc * er[:2], z_d], keg_c, 0.007)
    doser = _merge([keg, blk, branch])
    doser_pos = keg_c

    # ---- manequim(s)
    face = wall.opening_direction()
    zt, _, _ = body.profile()
    zs = np.linspace(0.0, anthro.stature, 70)
    a_, b_, _, _ = body.axes(zs)
    mannequins = []
    for c in st:
        m = tube(np.c_[np.zeros(70), np.zeros(70), zs], np.maximum(a_, 1e-3), np.maximum(b_, 1e-3), n=36,
                 N0=[1, 0, 0])
        mannequins.append(xform(m, R=rot_z(face - np.pi / 2), t=(c[0], c[1], 0.0)))

    # ---- bicos: corpos (cilindros curtos)
    bodies = []
    for nz in noz:
        if nz.theta is not None:
            rad = np.array([np.cos(nz.theta), np.sin(nz.theta), 0.0])
            bodies.append(cylinder(nz.pos, nz.pos + rad * (NOZZLE_BODY_LEN + 0.005), R_NOZZLE_BODY, n=10))
        else:
            bodies.append(cylinder(nz.pos, nz.pos + ez * NOZZLE_BODY_LEN, R_NOZZLE_BODY, n=10))

    jets = [dict(id=i, L=_jet_length(nz, st, anthro)) for i, nz in enumerate(noz)]

    flows = nozzle_flows(noz, rings, results or {})
    return dict(params=p, wall=wall, noz=noz, stations=st, rings=rings, anthro=anthro, theta_r=theta_r,
                meshes=dict(parede=wall_mesh, piso=floor_mesh, porta=door_mesh,
                            arcos=_merge(arcs + stubs), subidas=riser, teto=_merge(ceil),
                            dosador=doser, manequim=_merge(mannequins), bicos=_merge(bodies)),
                parts=dict(arcs=arcs, stubs=stubs, ceil=ceil, riser=riser, bodies=bodies, mannequins=mannequins),
                jets=jets, flows=flows, doser_pos=doser_pos, bbox=bbox, z_d=z_d)


# ------------------------------------------------------------------------------------------
# HTML (three.js)
# ------------------------------------------------------------------------------------------
def _mesh_json(mesh, nd=4):
    if mesh is None:
        return None
    V, F = mesh
    return dict(v=np.round(V, nd).ravel().tolist(), f=F.astype(int).ravel().tolist())


def scene_json(name: str, sc: dict) -> dict:
    p, noz = sc["params"], sc["noz"]
    ring_of = {}
    for k, r in enumerate(sc["rings"]):
        for i in r["ids"]:
            ring_of[i] = k
    nozzles = []
    for i, n in enumerate(noz):
        nozzles.append(dict(id=i, zone=n.zone, station=int(n.station),
                            p=[round(float(x), 4) for x in n.pos], d=[round(float(x), 5) for x in n.dir],
                            alpha=round(float(np.degrees(n.alpha)), 2), q=round(float(n.q), 3),
                            L=round(sc["jets"][i]["L"], 3), ring=ring_of.get(i, -1),
                            flow={m: v[i] for m, v in sc["flows"].items()}))
    M = sc["meshes"]
    return dict(name=name, variant=p.variant, n_people=p.n_people,
                params=dict(R=round(p.R, 4), t=p.t, wall_height=p.wall_height, ceiling_z=round(p.ceiling_z, 4)),
                zone_colors=ZONE_COLORS, zone_labels=ZONE_LABELS, zone_order=list(ZONE_ORDER),
                wall=_mesh_json(M["parede"]), floor=_mesh_json(M["piso"]), door=_mesh_json(M["porta"]),
                arcos=_mesh_json(M["arcos"]), subidas=_mesh_json(M["subidas"]), teto=_mesh_json(M["teto"]),
                dosador=_mesh_json(M["dosador"]), manequim=_mesh_json(M["manequim"]),
                nozzles=nozzles, flow_modes=list(sc["flows"].keys()),
                bbox=[round(float(x), 3) for x in sc["bbox"]],
                doser=[round(float(x), 3) for x in sc["doser_pos"]])


HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="pt-BR"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Chuveiro __NAME__ - 3D</title>
<style>
html,body{margin:0;height:100%;overflow:hidden;font:13px/1.35 Helvetica,Arial,sans-serif;color:#1d1d1f;background:#eef1f5}
#c{position:absolute;inset:0}
.panel{position:absolute;background:rgba(255,255,255,.93);border:1px solid #cfd5dd;border-radius:8px;padding:10px 12px;box-shadow:0 1px 6px rgba(0,0,0,.12)}
#ctl{top:10px;left:10px;width:230px}
#leg{bottom:10px;left:10px;min-width:230px}
#info{top:10px;right:10px;max-width:260px;font-size:12px;color:#444}
h1{font-size:14px;margin:0 0 6px}
h2{font-size:12px;margin:8px 0 3px;color:#555;text-transform:uppercase;letter-spacing:.04em}
label{display:block;cursor:pointer;margin:2px 0}
.sw{display:inline-block;width:11px;height:11px;border-radius:50%;margin-right:6px;vertical-align:-1px}
button{font:inherit;margin:2px 3px 0 0;padding:2px 8px;border:1px solid #b9c1cc;border-radius:5px;background:#f6f8fa;cursor:pointer}
select,input[type=range]{width:100%}
#bar{height:10px;border-radius:4px;margin:4px 0 2px}
#tip{position:absolute;pointer-events:none;background:#1d1d1f;color:#fff;padding:4px 7px;border-radius:5px;font-size:12px;display:none;white-space:pre}
#err{position:absolute;inset:40% 10% auto 10%;text-align:center;color:#a00;display:none}
</style></head><body>
<canvas id="c"></canvas>
<div id="ctl" class="panel">
 <h1>__NAME__</h1>
 <h2>Camadas</h2>
 <label><input type="checkbox" data-layer="wall" checked> Parede (semitransparente)</label>
 <label><input type="checkbox" data-layer="door" checked> Porta curva de correr</label>
 <label><input type="checkbox" data-layer="pipes" checked> Arcos, tubos verticais e teto</label>
 <label><input type="checkbox" data-layer="nozzles" checked> Bicos</label>
 <label><input type="checkbox" data-layer="jetlines" checked> Eixo dos jatos</label>
 <label><input type="checkbox" data-layer="jetcones" checked> Cones dos jatos</label>
 <label><input type="checkbox" data-layer="body" checked> Manequim (1,90 m)</label>
 <label><input type="checkbox" data-layer="doser" checked> Dosador (esquematico)</label>
 <label><input type="checkbox" data-layer="floor" checked> Piso e ralo</label>
 <label><input type="checkbox" id="clip"> Corte vertical da parede (x &gt; 0)</label>
 <h2>Opacidade da parede</h2>
 <input type="range" id="op" min="0.05" max="1" step="0.05" value="0.35">
 <h2>Cor dos bicos</h2>
 <label><input type="radio" name="col" value="zone" checked> por zona</label>
 <div id="flowopts" style="display:none">
  <label><input type="radio" name="col" value="flow"> por vazao calculada (L/min)</label>
  <select id="mode"></select>
 </div>
 <h2>Vista</h2>
 <button data-view="iso">Isometrica</button><button data-view="top">Planta</button><button data-view="front">Frente</button>
</div>
<div id="leg" class="panel"><h2 style="margin-top:0">Zonas (clique para ocultar)</h2><div id="zl"></div>
 <div id="fl" style="display:none"><div id="bar"></div><div style="display:flex;justify-content:space-between"><span id="fmin"></span><span id="fmax"></span></div><div id="fnote" style="color:#666;font-size:11px"></div></div></div>
<div id="info" class="panel"><b>Bicos: <span id="nn" data-n-bicos="__NBICOS__">__NBICOS__</span></b><br>
 R = __R__ m &middot; parede __T__ mm &middot; h = __H__ m<br>__VAR__<br>
 <span style="color:#666">Arraste: orbita. Roda: zoom. Direito/Shift: desloca. Passe o mouse num bico para ver os dados.</span></div>
<div id="tip"></div><div id="err">Nao foi possivel carregar three.js do CDN (cdn.jsdelivr.net). Conecte-se a internet para ver o modelo.</div>
<script id="scene-data" type="application/json">__DATA__</script>
<script type="importmap">{"imports":{"three":"https://cdn.jsdelivr.net/npm/three@0.160.0/build/three.module.js","three/addons/":"https://cdn.jsdelivr.net/npm/three@0.160.0/examples/jsm/"}}</script>
<script type="module">
import * as THREE from 'three';
import {OrbitControls} from 'three/addons/controls/OrbitControls.js';
const S = JSON.parse(document.getElementById('scene-data').textContent);
const cv = document.getElementById('c');
const renderer = new THREE.WebGLRenderer({canvas: cv, antialias: true, preserveDrawingBuffer: true});
renderer.setPixelRatio(Math.min(devicePixelRatio, 2));
renderer.localClippingEnabled = true;
const scene = new THREE.Scene(); scene.background = new THREE.Color(0xeef1f5);
THREE.Object3D.DEFAULT_UP.set(0, 0, 1);
const camera = new THREE.PerspectiveCamera(40, 1, 0.05, 60); camera.up.set(0, 0, 1);
const ctr = new THREE.Vector3((S.bbox[0] + S.bbox[1]) / 2, (S.bbox[2] + S.bbox[3]) / 2, 1.0);
const controls = new OrbitControls(camera, renderer.domElement); controls.target.copy(ctr); controls.enableDamping = true;
scene.add(new THREE.HemisphereLight(0xffffff, 0x8899aa, 0.85));
const dl = new THREE.DirectionalLight(0xffffff, 0.9); dl.position.set(3, -4, 6); scene.add(dl);

function geo(m) {
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.Float32BufferAttribute(m.v, 3)); g.setIndex(m.f);
  g.computeVertexNormals(); return g;
}
function mesh(m, color, opts = {}) {
  if (!m) return null;
  const mat = new THREE.MeshStandardMaterial(Object.assign({color, roughness: 0.6, metalness: 0.1, side: THREE.DoubleSide}, opts));
  const o = new THREE.Mesh(geo(m), mat); return o;
}
const L = {};   // camadas
const clipPlane = new THREE.Plane(new THREE.Vector3(-1, 0, 0), 0);
L.wall = mesh(S.wall, 0x93a3b5, {transparent: true, opacity: 0.35, depthWrite: false});
L.door = mesh(S.door, 0x7fc4e8, {transparent: true, opacity: 0.25, depthWrite: false});
L.floor = mesh(S.floor, 0xe3e6ea, {roughness: 0.9});
L.pipes = new THREE.Group();
for (const k of ['arcos', 'subidas', 'teto']) { const o = mesh(S[k], k === 'arcos' ? 0x6b7685 : 0x4b5563, {metalness: 0.5, roughness: 0.35}); if (o) L.pipes.add(o); }
L.body = mesh(S.manequim, 0xd9b99b, {roughness: 0.8});
L.doser = mesh(S.dosador, 0xc99700, {roughness: 0.5});
// piso: ralo escuro
{ const d = new THREE.Mesh(new THREE.CircleGeometry(0.06, 32), new THREE.MeshBasicMaterial({color: 0x222222})); d.position.set(0, 0, -0.039); L.floor = L.floor || new THREE.Group(); const gp = new THREE.Group(); gp.add(L.floor, d); L.floor = gp; }
for (const k of ['wall', 'door', 'floor', 'pipes', 'body', 'doser']) if (L[k]) scene.add(L[k]);
L.nozzles = new THREE.Group(); L.jetlines = new THREE.Group(); L.jetcones = new THREE.Group(); scene.add(L.nozzles, L.jetlines, L.jetcones);

const noz = [], up = new THREE.Vector3(0, -1, 0);
for (const n of S.nozzles) {
  const col = new THREE.Color(S.zone_colors[n.zone]);
  const sp = new THREE.Mesh(new THREE.SphereGeometry(0.014, 12, 8), new THREE.MeshStandardMaterial({color: col}));
  sp.position.set(...n.p); sp.userData = n; L.nozzles.add(sp);
  const d = new THREE.Vector3(...n.d), p0 = new THREE.Vector3(...n.p);
  const lg = new THREE.BufferGeometry().setFromPoints([p0, p0.clone().addScaledVector(d, n.L)]);
  const ln = new THREE.Line(lg, new THREE.LineBasicMaterial({color: col})); L.jetlines.add(ln);
  const rad = n.L * Math.tan(n.alpha * Math.PI / 360);
  const cg = new THREE.ConeGeometry(rad, n.L, 28, 1, true); cg.translate(0, -n.L / 2, 0);   // apice na origem, eixo -y
  const cm = new THREE.Mesh(cg, new THREE.MeshBasicMaterial({color: col, transparent: true, opacity: 0.13, side: THREE.DoubleSide, depthWrite: false}));
  cm.quaternion.setFromUnitVectors(up, d); cm.position.copy(p0); L.jetcones.add(cm);
  noz.push({sp, ln, cm, n});
}
// legenda por zona
const hidden = new Set(), zl = document.getElementById('zl');
const cnt = {}; S.nozzles.forEach(n => cnt[n.zone] = (cnt[n.zone] || 0) + 1);
for (const z of S.zone_order) {
  if (!cnt[z]) continue;
  const r = document.createElement('label'); r.innerHTML = `<input type="checkbox" checked> <span class="sw" style="background:${S.zone_colors[z]}"></span>${S.zone_labels[z]} (${cnt[z]})`;
  r.querySelector('input').onchange = e => { e.target.checked ? hidden.delete(z) : hidden.add(z); refresh(); };
  zl.appendChild(r);
}
// cor por vazao
const stops = ['#440154', '#472d7b', '#3b528b', '#2c728e', '#21918c', '#28ae80', '#5ec962', '#addc30', '#fde725'];
function ramp(t) { t = Math.min(1, Math.max(0, t)); const x = t * (stops.length - 1), i = Math.min(stops.length - 2, Math.floor(x)); return new THREE.Color(stops[i]).lerp(new THREE.Color(stops[i + 1]), x - i); }
const modeSel = document.getElementById('mode');
if (S.flow_modes.length) {
  document.getElementById('flowopts').style.display = 'block';
  for (const m of S.flow_modes) { const o = document.createElement('option'); o.value = m; o.textContent = m === 'micro' ? 'cenario micro (so pernas+torso)' : 'cenario hibrido (todas as zonas; teto/ombros/diag. estimados)'; modeSel.appendChild(o); }
  document.getElementById('bar').style.background = 'linear-gradient(90deg,' + stops.join(',') + ')';
}
function colorMode() { return document.querySelector('input[name=col]:checked').value; }
function refresh() {
  const byFlow = colorMode() === 'flow' && S.flow_modes.length, mode = modeSel.value;
  let vmax = 1e-9; if (byFlow) S.nozzles.forEach(n => vmax = Math.max(vmax, n.flow[mode] || 0));
  for (const o of noz) {
    const vis = !hidden.has(o.n.zone); o.sp.visible = o.ln.visible = o.cm.visible = vis;
    let c = new THREE.Color(S.zone_colors[o.n.zone]);
    if (byFlow) { const f = o.n.flow[mode]; c = (f === undefined || f <= 0) ? new THREE.Color(0xb0b0b0) : ramp(f / vmax); }
    o.sp.material.color.copy(c); o.ln.material.color.copy(c); o.cm.material.color.copy(c);
  }
  document.getElementById('fl').style.display = byFlow ? 'block' : 'none';
  if (byFlow) { document.getElementById('fmin').textContent = '0 L/min'; document.getElementById('fmax').textContent = vmax.toFixed(2) + ' L/min';
    document.getElementById('fnote').textContent = 'cinza = bico sem vazao neste cenario'; }
}
document.querySelectorAll('input[name=col]').forEach(e => e.onchange = refresh); modeSel.onchange = refresh;
document.querySelectorAll('[data-layer]').forEach(e => e.onchange = () => { if (L[e.dataset.layer]) L[e.dataset.layer].visible = e.checked; });
document.getElementById('op').oninput = e => { if (L.wall) L.wall.material.opacity = +e.target.value; };
document.getElementById('clip').onchange = e => { const c = e.target.checked ? [clipPlane] : []; for (const k of ['wall', 'door']) if (L[k]) { L[k].material.clippingPlanes = c; L[k].material.needsUpdate = true; } };
function view(k) {
  const R = Math.max(S.bbox[1] - S.bbox[0], S.bbox[3] - S.bbox[2]) * 1.15 + 1.2;
  const t = ctr.clone(); controls.target.copy(t);
  if (k === 'top') camera.position.set(t.x + 0.001, t.y - 0.001, t.z + R * 1.9);
  else if (k === 'front') camera.position.set(t.x, t.y - R * 1.8, t.z + 0.1);
  else camera.position.set(t.x + R * 0.9, t.y - R * 1.2, t.z + R * 0.9);
  camera.lookAt(t); controls.update();
}
document.querySelectorAll('[data-view]').forEach(b => b.onclick = () => view(b.dataset.view));
view('iso'); refresh();
// tooltip
const ray = new THREE.Raycaster(), mouse = new THREE.Vector2(), tip = document.getElementById('tip');
cv.addEventListener('pointermove', e => {
  mouse.set(e.clientX / innerWidth * 2 - 1, -(e.clientY / innerHeight) * 2 + 1); ray.setFromCamera(mouse, camera);
  const hit = ray.intersectObjects(L.nozzles.children.filter(o => o.visible), false)[0];
  if (hit && L.nozzles.visible) { const n = hit.object.userData; const f = n.flow[modeSel.value];
    tip.textContent = `bico #${n.id}  zona ${n.zone}\ncone ${n.alpha} graus  q nominal ${n.q} L/min` + (f !== undefined ? `\nvazao calculada ${f.toFixed(2)} L/min` : '');
    tip.style.left = e.clientX + 12 + 'px'; tip.style.top = e.clientY + 12 + 'px'; tip.style.display = 'block';
  } else tip.style.display = 'none';
});
function resize() { renderer.setSize(innerWidth, innerHeight, false); camera.aspect = innerWidth / innerHeight; camera.updateProjectionMatrix(); }
addEventListener('resize', resize); resize();
(function loop() { requestAnimationFrame(loop); controls.update(); renderer.render(scene, camera); })();
window.__ready = true;
</script>
<script>addEventListener('error', function(e){ if(!window.__ready) document.getElementById('err').style.display='block'; }, true);</script>
</body></html>
"""


def write_html(path: str, name: str, sc: dict):
    data = scene_json(name, sc)
    p = sc["params"]
    var = "Espiral com corredor de entrada" if p.variant == "spiral" else "Cilindro com porta curva de correr"
    var += f" &middot; {p.n_people} pessoa(s)"
    txt = (HTML_TEMPLATE.replace("__DATA__", json.dumps(data, separators=(",", ":")).replace("</", "<\\/"))
           .replace("__NAME__", _html.escape(name)).replace("__NBICOS__", str(len(data["nozzles"])))
           .replace("__R__", f"{p.R:.2f}").replace("__T__", f"{p.t * 1000:.0f}").replace("__H__", f"{p.wall_height:.2f}")
           .replace("__VAR__", var))
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(txt)


# ------------------------------------------------------------------------------------------
# STL 1:1 e maquete 1:20
# ------------------------------------------------------------------------------------------
def export_stl_full(d: str, sc: dict) -> list[str]:
    M = sc["meshes"]
    parts = {"parede": M["parede"], "arcos": _merge([M["arcos"], M["teto"]]),
             "estrutura": _merge([M["subidas"], M["dosador"], M["piso"]]), "bicos": M["bicos"],
             "manequim": M["manequim"]}
    if M["porta"] is not None:
        parts["porta"] = M["porta"]
    files = []
    for k, m in parts.items():
        f = f"{k}.stl"
        write_stl(os.path.join(d, f), m, scale=1000.0, name=f"chuveiro {k} mm")
        files.append(f)
    return files


def build_maquete(sc: dict) -> dict:
    """Maquete 1:20 em mm (impressora 3D). Paredes e hastes respeitam as espessuras minimas.
    Retorna {parte: malha_mm} e metadados."""
    p, noz, st = sc["params"], sc["noz"], sc["stations"]
    s = 1000.0 / SCALE_MAQUETE                    # m -> mm na escala
    wall = sc["wall"]
    t_mm = p.t * s
    t_eff = max(t_mm, MIN_WALL_MM)
    # espessura minima: se t escalado < 1,2 mm, engrossa a parede para FORA (face interna preservada)
    n = 900 if p.variant == "spiral" else 360
    inner = wall.face_polyline(-1, n) * s
    outer_true = wall.face_polyline(+1, n) * s
    if t_eff > t_mm + 1e-9:
        dirn = outer_true - inner
        dirn /= np.linalg.norm(dirn, axis=1, keepdims=True)
        outer = inner + dirn * t_eff
    else:
        outer = outer_true
    H = p.wall_height * s
    parede = strip(inner, outer, 0.0, H)
    parts = {"parede": parede}
    if sc["meshes"]["porta"] is not None:
        a0, a1 = wall.leaf(0.0)
        ph = np.linspace(a0, a1, 120)
        th = max(p.door_thickness * s, MIN_WALL_MM)
        rin, rout = wall.R_track * s - th / 2, wall.R_track * s + th / 2
        parts["porta"] = strip(rin * np.c_[np.cos(ph), np.sin(ph)], rout * np.c_[np.cos(ph), np.sin(ph)], 0.0, H)
    # base com furo do ralo
    xmin, xmax, ymin, ymax = [v * s for v in sc["bbox"]]
    parts["base"] = plate_with_hole(xmin, xmax, ymin, ymax, -PLATE_T_MM, 0.0, (0.0, 0.0), max(DRAIN_R * s, 1.5))
    # tubos: hastes sobre a FACE EXTERNA (na escala a parede macica nao comporta tubo embutido)
    rr = max(R_RING_PIPE * s, MIN_ROD_MM / 2)
    rv = max(R_RISER_PIPE * s, MIN_ROD_MM / 2)
    Rt = p.R * s + t_eff + rr * 0.6                  # centro das hastes (encostadas e sobrepostas 40 %)
    th_r = sc["theta_r"]
    tubes = []
    for r in sc["rings"]:
        a1 = r["th1"] + 0.02 / p.R
        ph = np.linspace(th_r, a1, max(8, int((a1 - th_r) * 30)))
        tubes.append(tube(np.c_[Rt * np.cos(ph), Rt * np.sin(ph), np.full(len(ph), r["z"] * s)], rr, n=10))
    z_pipe = (p.ceiling_z + R_RISER_PIPE + 0.012) * s
    tubes.append(cylinder([Rt * np.cos(th_r), Rt * np.sin(th_r), 0.0],
                          [Rt * np.cos(th_r), Rt * np.sin(th_r), z_pipe], rv, n=12))
    for c in st:
        a = np.array([Rt * np.cos(th_r), Rt * np.sin(th_r), z_pipe])
        tubes.append(cylinder(a, [c[0] * s, c[1] * s, z_pipe], rr, n=10))
        ph = np.linspace(0, 2 * np.pi, 72, endpoint=False)
        tubes.append(tube(np.c_[(c[0] + 0.30 * np.cos(ph)) * s, (c[1] + 0.30 * np.sin(ph)) * s, np.full(72, z_pipe)],
                          rr, n=10, closed=True))
    # pinos de bico (decorativos, d = 1,2 mm): teto fica pendurado no braco, parede encosta no tubo
    rp = PEG_D_MM / 2
    pegs = []
    for nz in noz:
        P = nz.pos * s
        if nz.theta is not None:
            rad = np.array([np.cos(nz.theta), np.sin(nz.theta), 0.0])
            a = np.r_[(p.R * s + t_eff * 0.5) * rad[:2], P[2]]          # dentro da parede (fusao)
            b = np.r_[(p.R * s - 1.5) * rad[:2], P[2]]                    # sai 1,5 mm da face interna
            pegs.append(cylinder(a, b, rp, n=8))
        else:
            pegs.append(cylinder(P, np.r_[P[:2], z_pipe], rp, n=8))
    parts["arcos"] = _merge(tubes)
    parts["bicos"] = _merge(pegs)
    # manequim 1:20 (referencia de escala)
    parts["manequim"] = xform(sc["meshes"]["manequim"], s=s)
    meta = dict(scale=f"1:{int(SCALE_MAQUETE)}", wall_thickness_mm=round(float(t_eff), 3),
                wall_thickness_true_scaled_mm=round(float(t_mm), 3), min_wall_mm=MIN_WALL_MM,
                rod_diameter_mm=round(2 * rr, 3), riser_diameter_mm=round(2 * rv, 3),
                height_mm=round(float(H), 2), tubes_on="face externa (a maquete nao tem tubo embutido)")
    return parts, meta


def export_maquete(d: str, sc: dict):
    parts, meta = build_maquete(sc)
    files = []
    for k, m in parts.items():
        f = f"maquete_1a20_{k}.stl"
        write_stl(os.path.join(d, f), m, scale=1.0, name=f"maquete 1:20 {k} mm")
        files.append(f)
    full = _merge([parts[k] for k in ("base", "parede", "porta", "arcos", "bicos") if k in parts])
    f = "maquete_1a20_completa.stl"
    write_stl(os.path.join(d, f), full, scale=1.0, name="maquete 1:20 completa (sem manequim)")
    files.append(f)
    return files, meta


# ------------------------------------------------------------------------------------------
# STEP via CadQuery (opcional)
# ------------------------------------------------------------------------------------------
def have_cadquery() -> bool:
    try:
        import cadquery  # noqa: F401
        return True
    except Exception:
        return False


def export_step(path: str, sc: dict) -> str | None:
    """Monta uma assembly CadQuery (mm) e salva STEP. Retorna None se cadquery nao estiver instalado."""
    try:
        import cadquery as cq
    except Exception:
        return None
    p, wall, noz, st = sc["params"], sc["wall"], sc["noz"], sc["stations"]
    K = 1000.0
    V = lambda a: cq.Vector(*(np.asarray(a, float) * K))  # noqa: E731

    def wall_solid(inner, outer, z1):
        ni = inner * K
        no = outer * K
        w = (cq.Workplane("XY").moveTo(*ni[0]).spline([tuple(x) for x in ni[1:]], includeCurrent=True)
             .lineTo(*no[-1]).spline([tuple(x) for x in no[-2::-1]], includeCurrent=True).close().extrude(z1 * K))
        return w.val()

    def sub(a, m=140):
        idx = np.unique(np.linspace(0, len(a) - 1, m).astype(int))
        return a[idx]

    asm = cq.Assembly(name=f"chuveiro_{sc.get('name', '')}")
    def add(shape, nm, rgba):
        asm.add(shape, name=nm, color=cq.Color(*rgba))

    if p.variant == "cylinder":
        Ri, Ro = p.R * K, (p.R + p.t) * K
        a0, a1 = wall.phi0, wall.phi1
        pt = lambda r, a: (r * np.cos(a), r * np.sin(a))  # noqa: E731
        am = 0.5 * (a0 + a1)
        w = (cq.Workplane("XY").moveTo(*pt(Ri, a0)).threePointArc(pt(Ri, am), pt(Ri, a1)).lineTo(*pt(Ro, a1))
             .threePointArc(pt(Ro, am), pt(Ro, a0)).close().extrude(p.wall_height * K))
        wsolid = w.val()
    else:
        wsolid = wall_solid(sub(wall.face_polyline(-1, 1500), 160), sub(wall.face_polyline(+1, 1500), 160), p.wall_height)
    add(wsolid, "parede", (0.58, 0.64, 0.71, 0.5))

    if p.variant == "cylinder":
        a0, a1 = wall.leaf(0.0)
        r0, r1 = (wall.R_track - p.door_thickness / 2) * K, (wall.R_track + p.door_thickness / 2) * K
        am = 0.5 * (a0 + a1)
        pt = lambda r, a: (r * np.cos(a), r * np.sin(a))  # noqa: E731
        dsolid = (cq.Workplane("XY").moveTo(*pt(r0, a0)).threePointArc(pt(r0, am), pt(r0, a1)).lineTo(*pt(r1, a1))
                  .threePointArc(pt(r1, am), pt(r1, a0)).close().extrude(p.wall_height * K)).val()
        add(dsolid, "porta", (0.5, 0.77, 0.91, 0.35))

    Rc = (p.R + p.t / 2) * K
    th_r = sc["theta_r"]
    errs = 0
    for k, r in enumerate(sc["rings"]):
        a1 = r["th1"] + 0.02 / p.R
        try:
            am = 0.5 * (th_r + a1)
            pa = lambda a: cq.Vector(Rc * np.cos(a), Rc * np.sin(a), r["z"] * K)  # noqa: E731
            sweep_path = cq.Workplane("XY").workplane(offset=r["z"] * K).moveTo(Rc * np.cos(th_r), Rc * np.sin(th_r)) \
                .threePointArc((Rc * np.cos(am), Rc * np.sin(am)), (Rc * np.cos(a1), Rc * np.sin(a1)))
            tang = cq.Vector(-np.sin(th_r), np.cos(th_r), 0)
            prof = cq.Workplane(cq.Plane(origin=pa(th_r), xDir=cq.Vector(0, 0, 1), normal=tang)).circle(R_RING_PIPE * K)
            add(prof.sweep(sweep_path).val(), f"arco_{r['zone']}_{k}_z{int(r['z'] * 1000)}", (0.42, 0.46, 0.52, 1))
        except Exception:
            errs += 1
    z_pipe = (p.ceiling_z + R_RISER_PIPE + 0.012)
    add(cq.Solid.makeCylinder(R_RISER_PIPE * K, z_pipe * K, cq.Vector(Rc * np.cos(th_r), Rc * np.sin(th_r), 0), cq.Vector(0, 0, 1)),
        "tubo_vertical", (0.3, 0.33, 0.38, 1))
    for k, c in enumerate(st):
        a = np.array([Rc / K * np.cos(th_r), Rc / K * np.sin(th_r), z_pipe])
        b = np.array([c[0], c[1], z_pipe])
        d = b - a
        add(cq.Solid.makeCylinder(R_RISER_PIPE * 0.8 * K, np.linalg.norm(d) * K, V(a), cq.Vector(*d)), f"braco_teto_{k}",
            (0.3, 0.33, 0.38, 1))
        add(cq.Solid.makeTorus(0.30 * K, R_RING_PIPE * 0.8 * K, V([c[0], c[1], z_pipe]), cq.Vector(0, 0, 1)),
            f"anel_teto_{k}", (0.42, 0.46, 0.52, 1))
    for i, nz in enumerate(noz):
        if nz.theta is not None:
            rad = np.array([np.cos(nz.theta), np.sin(nz.theta), 0.0])
            a, d = nz.pos, rad * (NOZZLE_BODY_LEN + 0.005)
        else:
            a, d = nz.pos, np.array([0, 0, NOZZLE_BODY_LEN])
        col = tuple(int(g_ * 255) / 255 for g_ in [int(ZONE_COLORS[nz.zone][j:j + 2], 16) / 255 for j in (1, 3, 5)]) + (1,)
        add(cq.Solid.makeCylinder(R_NOZZLE_BODY * K, np.linalg.norm(d) * K, V(a), cq.Vector(*d)), f"bico_{i:03d}_{nz.zone}", col)
    # dosador
    kc = sc["doser_pos"]
    add(cq.Solid.makeCylinder(KEG_D / 2 * K, KEG_H * K, V(kc - np.array([0, 0, KEG_H / 2])), cq.Vector(0, 0, 1)), "dosador_keg",
        (0.79, 0.59, 0, 1))
    er = np.array([np.cos(th_r), np.sin(th_r), 0])
    bc = kc + np.array([0, 0, KEG_H / 2 + BLOCK[2] / 2])
    blk = cq.Solid.makeBox(BLOCK[0] * K, BLOCK[1] * K, BLOCK[2] * K,
                           V(bc - np.array([BLOCK[0] / 2, BLOCK[1] / 2, BLOCK[2] / 2])))
    blk = blk.rotate(V(bc), V(bc + np.array([0, 0, 1])), float(np.degrees(th_r)))
    add(blk, "dosador_bloco", (0.79, 0.59, 0, 1))
    # manequins (loft de elipses)
    face = wall.opening_direction()
    zs = np.linspace(0.0, sc["anthro"].stature, 16)
    a_, b_, _, _ = g.BodyModel(sc["anthro"]).axes(zs)
    for k, c in enumerate(st):
        wp = cq.Workplane("XY")
        z_prev = 0.0
        for z, a, b in zip(zs, a_, b_):
            wp = wp.workplane(offset=(z - z_prev) * K).ellipse(max(a, 1e-3) * K, max(b, 1e-3) * K)
            z_prev = z
        try:
            body = wp.loft(ruled=False).val()
            body = body.rotate(cq.Vector(0, 0, 0), cq.Vector(0, 0, 1), float(np.degrees(face - np.pi / 2)))
            body = body.translate(cq.Vector(c[0] * K, c[1] * K, 0))
            add(body, f"manequim_{k}", (0.85, 0.73, 0.61, 1))
        except Exception:
            errs += 1
    # piso
    xmin, xmax, ymin, ymax = [v * K for v in sc["bbox"]]
    fl = cq.Workplane("XY").workplane(offset=-FLOOR_T * K).center((xmin + xmax) / 2, (ymin + ymax) / 2) \
        .rect(xmax - xmin, ymax - ymin).extrude(FLOOR_T * K).faces(">Z").workplane().center(-(xmin + xmax) / 2, -(ymin + ymax) / 2) \
        .hole(2 * DRAIN_R * K)
    add(fl.val(), "piso", (0.79, 0.81, 0.84, 1))
    asm.export(path, exportType="STEP")
    return path


# ------------------------------------------------------------------------------------------
# PNG estatico (matplotlib)
# ------------------------------------------------------------------------------------------
def render_png(path: str, name: str, sc: dict, elev: float = 24, azim: float = -58):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Line3DCollection, Poly3DCollection

    M, noz = sc["meshes"], sc["noz"]
    fig = plt.figure(figsize=(11, 8.2), dpi=150)
    ax = fig.add_subplot(111, projection="3d", computed_zorder=False)
    light = np.array([0.4, -0.6, 0.7]); light /= np.linalg.norm(light)

    def poly(mesh, base, alpha, shade=True, zorder=1, edge=None):
        V, F = mesh
        tri = V[F]
        nrm = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
        nrm /= np.maximum(np.linalg.norm(nrm, axis=1, keepdims=True), 1e-12)
        k = 0.55 + 0.45 * np.abs(nrm @ light) if shade else np.ones(len(F))
        rgb = np.array(matplotlib.colors.to_rgb(base))
        fc = np.c_[np.clip(rgb[None, :] * k[:, None], 0, 1), np.full(len(F), alpha)]
        pc = Poly3DCollection(tri, facecolors=fc, edgecolors=edge if edge else "none", linewidths=0.2)
        pc.set_zorder(zorder)
        ax.add_collection3d(pc)

    poly(M["piso"], "#c9ced6", 1.0, zorder=0)
    poly(M["manequim"], "#c58f66", 1.0, zorder=2)
    poly(M["parede"], "#8fa1b5", 0.30, zorder=3)
    if M["porta"] is not None:
        poly(M["porta"], "#7fc4e8", 0.30, zorder=3)
    for k, col in (("arcos", "#59616d"), ("subidas", "#3d444e"), ("teto", "#3d444e")):
        poly(M[k], col, 1.0, zorder=4)
    poly(M["dosador"], "#c99700", 1.0, zorder=4)
    segs, cols = [], []
    for i, n in enumerate(noz):
        L = sc["jets"][i]["L"]
        segs.append([n.pos, n.pos + n.dir * L])
        cols.append(ZONE_COLORS[n.zone])
    cone_tris, cone_cols = [], []
    for i, n in enumerate(noz):
        L = sc["jets"][i]["L"]
        u = n.dir / np.linalg.norm(n.dir)
        a = np.cross(u, [0, 0, 1.0]) if abs(u[2]) < 0.9 else np.cross(u, [1.0, 0, 0])
        a /= np.linalg.norm(a)
        b = np.cross(u, a)
        rad = L * np.tan(n.alpha / 2)
        ph = np.linspace(0, 2 * np.pi, 13)
        ring = n.pos + u * L + rad * (np.outer(np.cos(ph), a) + np.outer(np.sin(ph), b))
        for j in range(12):
            cone_tris.append([n.pos, ring[j], ring[j + 1]])
            cone_cols.append(matplotlib.colors.to_rgba(ZONE_COLORS[n.zone], 0.07))
    cc = Poly3DCollection(cone_tris, facecolors=cone_cols, edgecolors="none")
    cc.set_zorder(5)
    ax.add_collection3d(cc)
    ax.add_collection3d(Line3DCollection(segs, colors=cols, linewidths=1.3, zorder=6))
    P = np.array([n.pos for n in noz])
    ax.scatter(P[:, 0], P[:, 1], P[:, 2], c=[ZONE_COLORS[n.zone] for n in noz], s=9, depthshade=False, zorder=7)

    x0, x1, y0, y1 = sc["bbox"]
    zmax = sc["params"].wall_height
    cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
    half = max(x1 - x0, y1 - y0) / 2
    ax.set_xlim(cx - half, cx + half)
    ax.set_ylim(cy - half, cy + half)
    zt = zmax + 0.1
    ax.set_zlim(0, zt)
    ax.set_box_aspect((2 * half, 2 * half, zt), zoom=1.4)
    ax.view_init(elev=elev, azim=azim)
    ax.set_axis_off()
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([0], [0], color=ZONE_COLORS[z], lw=3, label=ZONE_LABELS[z])
                       for z in ZONE_ORDER if any(n.zone == z for n in noz)],
              loc="lower left", frameon=False, fontsize=9)
    p = sc["params"]
    ax.set_title(f"{name}  |  R = {p.R:.2f} m, h = {p.wall_height:.2f} m, {len(noz)} bicos, manequim 1,90 m",
                 fontsize=11)
    fig.subplots_adjust(left=0, right=1, bottom=0, top=0.95)
    fig.savefig(path)
    plt.close(fig)


# ------------------------------------------------------------------------------------------
# orquestracao
# ------------------------------------------------------------------------------------------
def generate(name: str, out_root: str = OUT_DIR, cfg: dict | None = None, step: bool = True, png: bool = True,
             maquete: bool = True, results_dir: str = HERE, verbose: bool = True) -> dict:
    cfg = cfg if cfg is not None else load_config()
    res = load_results(name, results_dir)
    sc = build_scene(name, R=cfg.get("R"), results=res)
    sc["name"] = name
    d = os.path.join(out_root, name)
    os.makedirs(d, exist_ok=True)
    write_html(os.path.join(d, "index.html"), name, sc)
    files = ["index.html"] + export_stl_full(d, sc)
    info = dict(config=name, n_nozzles=len(sc["noz"]), R=sc["params"].R, t=sc["params"].t,
                wall_height=sc["params"].wall_height, flow_modes=list(sc["flows"].keys()),
                closed={}, stl_units="mm (escala 1:1)", step=None, notes=[])
    if maquete:
        mf, meta = export_maquete(d, sc)
        files += mf
        info["maquete"] = meta
    if step:
        if have_cadquery():
            try:
                export_step(os.path.join(d, "modelo.step"), sc)
                files.append("modelo.step")
                info["step"] = "modelo.step"
            except Exception as e:  # nao quebra o restante
                info["notes"].append(f"STEP falhou: {type(e).__name__}: {e}")
        else:
            info["notes"].append("STEP nao gerado: cadquery ausente (pip install -e .[viz]); use os STL no FreeCAD.")
    if png:
        render_png(os.path.join(d, "render.png"), name, sc)
        files.append("render.png")
    for f in files:
        if f.endswith(".stl"):
            V, F = read_stl(os.path.join(d, f))
            info["closed"][f] = bool(is_closed(V, F))
    info["files"] = files + ["info.json"]
    with open(os.path.join(d, "info.json"), "w") as fh:
        json.dump(info, fh, indent=1, ensure_ascii=False)
    if verbose:
        print(f"[3d] {name}: {len(sc['noz'])} bicos, {len(files)} arquivos -> {d}")
        for n in info["notes"]:
            print("     aviso:", n)
    return info


def write_index(out_root: str, infos: dict, cfg: dict):
    cards = []
    for name, info in infos.items():
        main = " (configuracao principal)" if name == cfg.get("configuracao") else ""
        links = " &middot; ".join(f'<a href="{name}/{f}">{f}</a>' for f in info["files"]
                                  if f.endswith((".stl", ".step", ".json")) and not f.startswith("maquete"))
        mq = " &middot; ".join(f'<a href="{name}/{f}">{f.replace("maquete_1a20_", "").replace(".stl", "")}</a>'
                               for f in info["files"] if f.startswith("maquete"))
        img = f'<a href="{name}/index.html"><img src="{name}/render.png" alt="{name}"></a>' if "render.png" in info["files"] else ""
        cards.append(f"""<section><h2><a href="{name}/index.html">{name}</a>{main}</h2>{img}
<p>{info['n_nozzles']} bicos &middot; R = {info['R']:.2f} m &middot; parede {info['t'] * 1000:.0f} mm</p>
<p><b>Interativo:</b> <a href="{name}/index.html">abrir 3D</a></p>
<p><b>CAD (mm, 1:1):</b> {links}</p><p><b>Maquete 1:20:</b> {mq}</p></section>""")
    page = f"""<!DOCTYPE html><html lang="pt-BR"><head><meta charset="utf-8"><title>Chuveiro - modelos 3D</title>
<style>body{{font:14px Helvetica,Arial,sans-serif;max-width:1100px;margin:24px auto;padding:0 16px;color:#1d1d1f}}
.g{{display:grid;grid-template-columns:repeat(auto-fit,minmax(480px,1fr));gap:18px}}
section{{border:1px solid #d5dae1;border-radius:10px;padding:12px 16px}} img{{width:100%;border-radius:6px}}
h2{{font-size:16px;margin:0 0 8px}} p{{margin:4px 0;font-size:13px}} a{{color:#1a5fb4}}</style></head><body>
<h1>Chuveiro espiral/cilindro de microjatos: modelos 3D</h1>
<p>Gerado por <code>model/viz3d.py</code> (<code>make 3d</code>) a partir de <code>geometry.build()</code> e <code>config.toml</code>.
O HTML interativo precisa de internet (three.js via cdn.jsdelivr.net). Veja <code>docs/visualizacao_3d.md</code>.</p>
<div class="g">{''.join(cards)}</div></body></html>"""
    with open(os.path.join(out_root, "index.html"), "w", encoding="utf-8") as fh:
        fh.write(page)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=OUT_DIR)
    ap.add_argument("--only", nargs="*", choices=list(g.CONFIGS), default=None)
    ap.add_argument("--config", default=None, help="config.toml alternativo")
    ap.add_argument("--no-step", action="store_true")
    ap.add_argument("--no-png", action="store_true")
    ap.add_argument("--no-maquete", action="store_true")
    a = ap.parse_args(argv)
    cfg = load_config(a.config)
    os.makedirs(a.out, exist_ok=True)
    infos = {}
    for name in (a.only or list(g.CONFIGS)):
        infos[name] = generate(name, a.out, cfg, step=not a.no_step, png=not a.no_png, maquete=not a.no_maquete)
    if not a.only:
        write_index(a.out, infos, cfg)
        print(f"[3d] indice: {os.path.join(a.out, 'index.html')}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

"""Tests de los cuerpos del Human Reference Atlas (dnainvent.anatomy.hra) con un GLB de juguete:
una mujer con piel (girada y escalada, como en el GLB de verdad), un ovario, una arteria uterina y
una placenta (que no se enseña); y de lo que se añadió con ellos (tres cuerpos, ASCT+B v2.5)."""

import json
import struct

import numpy as np
import pytest

from dnainvent import anatomy
from dnainvent.anatomy import cards, cells, hra
from dnainvent.anatomy.build import build_anatomy

CUBE = np.array([(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)], np.float32)
FACES = np.array([(0, 1, 2), (0, 2, 3), (4, 6, 5), (4, 7, 6), (0, 4, 5), (0, 5, 1),
                  (1, 5, 6), (1, 6, 2), (2, 6, 7), (2, 7, 3), (3, 7, 4), (3, 4, 0)], np.uint16)


def write_glb(path, nodes):
    """nodes: [(nombre, hijos, desplazamiento en m o None (grupo), transformación extra)]."""
    blob, views, accessors, meshes, out = b"", [], [], [], []
    for name, children, shift, extra in nodes:
        node = {"name": name}
        if children:
            node["children"] = children
        node.update(extra or {})
        if shift is not None:
            # cada triángulo con sus propios vértices, como en el GLB de verdad
            v = (CUBE * 0.02 + np.array(shift, np.float32))[FACES.reshape(-1)].astype(np.float32)
            idx = np.arange(len(v), dtype=np.uint16)
            for data, target in ((v.tobytes(), 34962), (idx.tobytes(), 34963)):
                views.append({"buffer": 0, "byteOffset": len(blob), "byteLength": len(data), "target": target})
                blob += data + b"\0" * (-len(data) % 4)
            accessors.append({"bufferView": len(views) - 2, "componentType": 5126, "count": len(v), "type": "VEC3",
                              "min": v.min(0).tolist(), "max": v.max(0).tolist()})
            accessors.append({"bufferView": len(views) - 1, "componentType": 5123, "count": len(idx), "type": "SCALAR"})
            meshes.append({"primitives": [{"attributes": {"POSITION": len(accessors) - 2}, "indices": len(accessors) - 1}]})
            node["mesh"] = len(meshes) - 1
        out.append(node)
    doc = {"asset": {"version": "2.0"}, "scene": 0, "scenes": [{"nodes": [0]}], "nodes": out, "meshes": meshes,
           "accessors": accessors, "bufferViews": views, "buffers": [{"byteLength": len(blob)}]}
    js = json.dumps(doc).encode()
    js += b" " * (-len(js) % 4)
    body = struct.pack("<II", len(js), 0x4E4F534A) + js + struct.pack("<II", len(blob), 0x004E4942) + blob
    path.write_bytes(struct.pack("<4sII", b"glTF", 2, 12 + len(body)) + body)


@pytest.fixture
def hra_files(tmp_path):
    glb, crosswalk = tmp_path / "3d-vh-f-united.glb", tmp_path / "crosswalk.csv"
    # (m, y arriba, delante +z): el ovario a la izquierda (+x), por detrás de la piel
    write_glb(glb, [
        ("VH_F", [1, 2, 6], None, None),
        ("VH_F_integumentary_system", [], None, None),
        ("VH_F_reproductive_system", [3, 4, 5], None, None),
        ("VH_F_left_ovary", [], (0.05, 0.9, 0.0), None),
        ("VH_F_left_uterine_artery", [], (0.03, 0.9, 0.0), None),
        ("VH_F_placenta", [], (0.0, 1.0, 0.1), None),
        ("VH_F_skin", [], (0.0, 0.0, 0.0), {"scale": [2, 2, 2]}),
    ])
    crosswalk.write_text(
        "node_name,OntologyID,label\n"
        "VH_F_integumentary_system,UBERON:0013754,integumentary system layer\n"
        "VH_F_reproductive_system,UBERON:0000474,female reproductive system\n"
        "VH_F_left_ovary,FMA:7214,Left ovary\n"
        "VH_F_left_uterine_artery,FMA:18831,Left uterine artery\n"
        "VH_F_skin,UBERON:0002097,skin of body\n", encoding="utf-8")
    return glb, crosswalk


@pytest.fixture
def uberon_map(tmp_path):
    path = tmp_path / "uberon-edit.obo"
    path.write_text("[Term]\nid: UBERON:0002097\nxref: FMA:7163\n\n[Term]\nid: UBERON:0000474\nxref: FMA:45663\n"
                    "\n[Term]\nid: UBERON:0000992\nxref: FMA:7209\n", encoding="utf-8")
    return cells.read_uberon_fma(path)


@pytest.fixture
def ovary_table(tmp_path):
    # como las tablas v2.5 del útero/ovario: el gen solo con su símbolo, una proteína con su HGNC
    path = tmp_path / "asct-b-vh-ovary.csv"
    path.write_text(
        "Version Number:,v1.4,,,,,,,,,,,,,,\n"
        "AS/1,AS/1/LABEL,AS/1/ID,AS/2,AS/2/LABEL,AS/2/ID,CT/1,CT/1/LABEL,CT/1/ID,BGene/1,BGene/1/LABEL,BGene/1/ID,"
        "BProtein/1,BProtein/1/LABEL,BProtein/1/ID\n"
        "ovary,ovary,UBERON:0000992,left ovary,left ovary,FMA:7214,theca cell,theca cell,CL:0000503,CYP17A1,,,"
        "inhibin,INHA,HGNC:6065\n"
        "ovary,ovary,UBERON:0000992,,,,primary oocyte,primary oocyte,CL:0000654,,,,zona pellucida,zona pellucida,\n",
        encoding="utf-8")
    return cells.read_asctb(path)


def test_hra_body(hra_files, uberon_map):
    body = hra.HRABody(*hra_files, uberon_map, "female")
    assert set(body.elements) == {"VH_F_left_ovary", "VH_F_left_uterine_artery", "VH_F_skin"}   # sin placenta
    ovary = body.elements["VH_F_left_ovary"]
    assert ovary.fma == "FMA7214" and ovary.name == "Left ovary"
    # a mm, z arriba y delante hacia −y; el lado izquierdo sigue en +x
    assert ovary.lo == pytest.approx((50, -20, 900), abs=0.01) and ovary.hi == pytest.approx((70, 0, 920), abs=0.01)
    assert body.elements["VH_F_skin"].fma == "FMA7163"                     # UBERON -> FMA (uno solo)
    assert body.elements["VH_F_skin"].hi[2] == pytest.approx(40, abs=0.01)  # la escala del nodo
    assert body.partof_parents("FMA7214") == {"FMA45663"}
    v, f = body.mesh("VH_F_left_ovary")
    assert len(v) == 8 and len(f) == 12                                    # vértices cosidos
    system = hra.classifier(body)
    assert system(body, "FMA7214") == "reproductive" and system(body, "FMA18831") == "arteries"
    assert system(body, "FMA7163") == "skin"


def test_hra_unknown_node_and_humanize():
    assert hra.humanize("VH_F_left_inferomedial_segment") == "left inferomedial segment"
    assert hra.humanize("Allen_claustrum_L") == "claustrum L"


def test_asctb_v25_genes(ovary_table):
    theca = next(r for r in ovary_table if r.cells[0][0] == "CL:0000503")
    assert {g[0] for g in theca.genes} == {"CYP17A1", "INHA"}
    oocyte = next(r for r in ovary_table if r.cells[0][0] == "CL:0000654")
    assert oocyte.genes == []
    assert cells.asctb_url("uterus").endswith("/asct-b/uterus/v1.3/raw/ASCT-B_VH_Uterus.csv")
    assert "v2.5" in cells.ASCTB_CITATION and len(cells.ASCTB_ORGANS) == len(cells.ASCTB_TABLES)


def test_build_hra_and_folders(hra_files, uberon_map, ovary_table, tmp_path, monkeypatch):
    monkeypatch.setenv("DNAINVENT_ANATOMY", str(tmp_path / "anatomy"))
    assert anatomy.anatomy_dir("hra-female") == tmp_path / "anatomy" / "hra-female"
    assert anatomy.anatomy_dir() == anatomy.anatomy_dir("bodyparts3d") == tmp_path / "anatomy"
    assert anatomy.body_of("nada") == "bodyparts3d" and anatomy.available_bodies() == []
    body = hra.HRABody(*hra_files, uberon_map, "female")
    build_anatomy(body, ovary_table, uberon_map, anatomy.anatomy_dir("hra-female"), ratio=1.0, body="hra-female",
                  classify_fn=hra.classifier(body), source={"hra": "HRA"})
    assert anatomy.available_bodies() == ["hra-female"]
    conn = anatomy.open_anatomy(body="hra-female")
    card = cards.concept_card(conn, "FMA7214", "es")
    assert card["body"] == "hra-female" and card["system"] == "reproductive"
    assert card["links"][0][0] == "Human Reference Atlas 3D"
    assert {c["cl"] for c in card["cells"]["cells"]} >= {"CL:0000503"}
    whole = cards.concept_card(conn, "FMA45663", "es")          # el aparato reproductor: el árbol del GLB
    assert [p["fma"] for p in whole["part_of"]] == ["HRA:VH_F"] and {p["fma"] for p in whole["parts"]} >= {"FMA7214"}
    conn.close()


def test_launcher_and_console_body(tmp_path, monkeypatch, capsys):
    from i18n import Translator
    from ui import console, launcher
    assert "--body" not in launcher.body_viewer_command("es", None, "bodyparts3d")
    assert launcher.body_viewer_command("es", "FMA7214", "hra-female")[-4:] == ["--body", "hra-female", "--select", "FMA7214"]
    monkeypatch.setattr("ui.settings.SETTINGS_FILE", tmp_path / "settings.json")
    monkeypatch.setenv("DNAINVENT_ANATOMY", str(tmp_path / "anatomy"))
    monkeypatch.setattr(console, "tr", Translator("es"))
    assert console.current_body() == "bodyparts3d"
    monkeypatch.setattr("builtins.input", lambda prompt="": "3")
    console.choose_body()
    out = capsys.readouterr().out
    assert console.current_body() == "hra-female" and "Mujer · HRA" in out and "{" not in out


@pytest.mark.parametrize("language", ["es", "ca", "en"])
def test_body_texts(language):
    from i18n import Translator
    tr = Translator(language)
    for body in anatomy.BODIES:
        assert tr(f"anatomy.bodies.{body}.name") and tr(f"anatomy.bodies.{body}.note")
    for key in ("anatomy.card.disclaimer_hra-female", "anatomy.card.disclaimer_hra-male", "anatomy.viewer.footer_hra"):
        assert tr(key) != key
    assert "Human Reference Atlas" in tr("anatomy.card.sources_hra", cells="x")


def test_hra_names_translated():
    """Las partes de la mujer que BodyParts3D no tiene llevan nombre en castellano y catalán."""
    from dnainvent.anatomy import names
    for fma, es in (("FMA7214", "Ovario izquierdo"), ("FMA17558", "Útero"), ("FMA57991", "Mama izquierda")):
        assert names.concept(fma, "es") == es and names.concept(fma, "ca")
    assert names.cell("CL:0000503", "es") == "célula de la teca"

"""Las 11 familias de células (#68): textos en los tres idiomas, reparto y consola. Sin internet."""

import importlib.util
from pathlib import Path

import pytest

from dnainvent.anatomy import cell_families as cf

OBO = """format-version: 1.2

[Term]
id: CL:0000738
name: leukocyte

[Term]
id: CL:0000092
name: osteoclast
is_a: CL:0000738 ! leukocyte

[Term]
id: CL:0000540
name: neuron

[Term]
id: CL:0000165
name: neuroendocrine cell
is_a: CL:0000540 ! neuron

[Term]
id: CL:0000173
name: pancreatic D cell
is_a: CL:0000165 ! neuroendocrine cell

[Term]
id: CL:0000100
name: motor neuron
is_a: CL:0000540 ! neuron
"""


def test_same_families_and_types_in_every_language():
    reference = cf.families("es")
    assert [f["key"] for f in reference] == list(cf.FAMILIES) and len(reference) == 11
    for language in cf.LANGUAGES:
        for f, es in zip(cf.families(language), reference):
            assert all(f[k] for k in ("name", "what", "does", "where", "fact", "types"))
            assert [t["cl"] for t in f["types"]] == [t["cl"] for t in es["types"]]
            assert all(t["name"] and t["text"] for t in f["types"])
    assert cf.family("nada", "es") is None


def test_family_of():
    assert set(cf.members().values()) | {"other"} == set(cf.FAMILIES)
    assert [cf.family_of(c) for c in ("CL:0000092", "CL:0000746", "CL:0000169", "CL:0000057")] \
        == ["bone", "muscle", "pancreas", "other"]                  # el fibroblasto, a «Otras células»
    # Las genéricas también: es la única célula que enseña la ficha del fémur
    assert cf.family_of("CL:0001035") == "bone" and cf.family_of("CL:0008024") == "pancreas"
    # Un tipo que se nombra en una ficha y sale en el cuerpo está en esa misma familia
    for f in cf.families("es"):
        for kind in f["types"]:
            assert cf.members().get(kind["cl"], f["key"]) == f["key"], kind


def test_the_tool_follows_the_ontology_tree(tmp_path):
    path = Path(__file__).parents[1] / "tools" / "build_cell_families.py"
    spec = importlib.util.spec_from_file_location("build_cell_families", path)
    tool = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(tool)
    obo = tmp_path / "cl.obo"
    obo.write_text(OBO, encoding="utf-8")
    parents = tool.read_parents(obo)
    found = {cl: tool.family(cl, parents) for cl in ("CL:0000092", "CL:0000100", "CL:0000165", "CL:0000173")}
    # el osteoclasto, al hueso aunque sea un leucocito; las neuroendocrinas, sin ficha, salvo las del páncreas
    assert found == {"CL:0000092": "bone", "CL:0000100": "nerve", "CL:0000165": None, "CL:0000173": "pancreas"}


@pytest.mark.parametrize("language, title", [("es", "Células óseas"), ("ca", "Cèl·lules òssies"), ("en", "Bone cells")])
def test_console(language, title, monkeypatch, capsys):
    from i18n import Translator
    from ui import console
    answers = iter(["1", "1", "0", ""])                    # la ficha, «Ver en el cuerpo», volver y salir
    opened = []
    monkeypatch.setattr(console, "view_cell_family", lambda key, body: opened.append((key, body)))
    monkeypatch.setattr(console, "tr", Translator(language))
    monkeypatch.setattr("builtins.input", lambda prompt="": next(answers))
    console.anatomy_families(["bone", "blood"])            # desde un hueso: solo sus familias
    out = capsys.readouterr().out
    assert title in out and "Osteoclast" in out and "Cell Ontology" in out
    assert cf.family("fat", language)["name"] not in out
    assert opened == [("bone", "bodyparts3d")] and console.tr("anatomy.families.view") in out


def test_places_are_named():
    """«Ver en el cuerpo»: todas las familias tienen sitios, en cuerpos que existen y con nombre."""
    from dnainvent import anatomy
    from dnainvent.anatomy import names
    from dnainvent.anatomy.systems import SYSTEM_KEYS
    assert cf.place_name({"fma": None, "system": "muscular"}, lambda key: key) == "anatomy.systems.muscular"
    assert set(cf.PLACES) == set(cf.FAMILIES)
    for key, bodies in cf.PLACES.items():
        assert bodies and set(bodies) <= set(anatomy.BODIES) and cf.family(key, "es")["bodies"] == list(bodies)
        for ident in {i for ids in bodies.values() for i in ids}:
            if ident.startswith("system:"):                    # una capa entera
                assert ident.partition(":")[2] in SYSTEM_KEYS
                continue
            assert names.concept(ident, "es") and names.concept(ident, "ca"), ident


def test_viewer_command():
    from ui import launcher
    command = launcher.body_viewer_command("ca", body="bodyparts3d", family="blood")
    assert command[-4:] == ["--body", "bodyparts3d", "--family", "blood"]     # aunque el elegido sea otro cuerpo
    assert "--family" not in launcher.body_viewer_command("ca", "FMA7088")

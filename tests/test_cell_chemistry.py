"""«Química de la célula», parte 1 (#69): las cuatro familias, sus moléculas en 3D y la consola."""

import pytest

from dnainvent import cell_chemistry as cc
from i18n import Translator


def test_the_four_families_in_order_with_their_molecules():
    assert cc.FAMILIES == ("carbohydrates", "lipids", "proteins", "nucleic_acids")
    assert [f["key"] for f in cc.families()] == list(cc.FAMILIES)
    assert [[m["key"] for m in f["molecules"]] for f in cc.families()] == [
        ["glucose"], ["cholesterol"], ["hemoglobin", "heme"], ["dna"]]
    assert cc.family("lipids")["molecules"][0]["formula"] == "C27H46O"
    assert cc.family("no_existe") is None and cc.molecule("no_existe") is None
    assert cc.family_of("heme") == "proteins" and cc.family_of("agua") is None


def test_every_family_and_molecule_cites_its_sources():
    """Cada dato lleva su fuente: la familia, las suyas; cada molécula, de dónde salen sus átomos."""
    for family in cc.families():
        assert family["sources"], family["key"]
        assert all(url.startswith("https://") for url in family["sources"])
        for molecule in family["molecules"]:
            assert molecule["license"]
            assert all(url.startswith("https://") for url in molecule["sources"])
            # El ADN no sale de ninguna entrada: lo construye DNAinvent con su plantilla.
            assert molecule["source"].startswith("https://") or molecule["key"] == "dna"


@pytest.mark.parametrize("language", ["es", "ca", "en"])
def test_every_text_is_in_the_three_languages(language):
    tr = Translator(language)
    keys = ["cell_chemistry.title", "cell_chemistry.lead", "cell_chemistry.pieces.title",
            "cell_chemistry.pieces.intro", "cell_chemistry.disclaimer", "cell_chemistry.view3d",
            "cell_chemistry.only_web", "cell_chemistry.sources", "menu.main.chemistry"]
    keys += [f"cell_chemistry.families.{key}.{part}"
             for key in cc.FAMILIES for part in ("name", "what", "does", "example")]
    keys += [f"cell_chemistry.molecules.{key}.{part}"
             for key in cc.MOLECULES for part in ("name", "text")]
    missing = [key for key in keys if tr(key) == key]
    assert not missing, missing


@pytest.mark.parametrize("language", ["es", "ca", "en"])
def test_nothing_sounds_like_medical_advice(language):
    """Es divulgación: ni dosis, ni dietas, ni suplementos, ni «deberías»."""
    tr = Translator(language)
    forbidden = ("mg ", "dosis", "dose", "suplement", "supplement", "deberías", "hauries",
                 "you should", "receta", "recepta", "prescription")
    texts = [tr(f"cell_chemistry.families.{key}.{part}")
             for key in cc.FAMILIES for part in ("what", "does", "example")]
    texts += [tr(f"cell_chemistry.molecules.{key}.text") for key in cc.MOLECULES]
    for text in texts:
        assert not [word for word in forbidden if word in text.lower()], text


@pytest.mark.parametrize("key, kind, atoms, bonds", [
    ("glucose", "compound", 24, 24),
    ("cholesterol", "compound", 74, 77),
    ("heme", "compound", 75, 82),
    ("hemoglobin", "protein", 1069, 1097),
    ("dna", "dna", 635, 683),
])
def test_every_molecule_can_be_drawn(key, kind, atoms, bonds):
    """Las tres clases de molécula salen con la misma forma: átomos en nm, elementos y enlaces."""
    mol = cc.molecule(key)
    assert mol["kind"] == kind
    assert mol["atoms"]["count"] == atoms == len(mol["atoms"]["elements"]) == len(mol["atoms"]["names"])
    assert len(mol["atoms"]["positions_nm"]) == 3 * atoms
    assert len(mol["bonds"]) == 2 * bonds == 2 * len(mol["bond_orders"])
    assert max(mol["bonds"]) < atoms and min(mol["bonds"]) >= 0
    assert set(mol["elements"]) == set(mol["atoms"]["elements"]) <= set(cc.ELEMENTS)
    for symbol, data in mol["elements"].items():
        assert data["z"] >= 1 and data["vdw_nm"] > 0 and data["color"].startswith("#")


def test_the_molecules_are_centred_and_small_enough_to_draw():
    for key in cc.MOLECULES:
        mol = cc.molecule(key)
        xyz = mol["atoms"]["positions_nm"]
        for axis in range(3):                       # el centro de la molécula está en el origen
            values = xyz[axis::3]
            assert abs(sum(values) / len(values)) < 0.002, (key, axis)
        assert max(abs(v) for v in xyz) < 5         # nm: cabe de sobra en el visor


def test_the_heme_carries_its_iron():
    """El hierro del hemo es lo que agarra el oxígeno: tiene que estar, y uno solo."""
    heme = cc.molecule("heme")
    assert heme["atoms"]["elements"].count("Fe") == 1
    assert heme["elements"]["Fe"]["z"] == 26
    assert heme["formula"] == "C34H32FeN4O4"


def test_the_hemoglobin_chain_is_the_alpha_one():
    mol = cc.molecule("hemoglobin")
    assert mol["residues"] == 141                   # la cadena alfa de la entrada 2HHB
    assert mol["sequence"].startswith("VLSPADKTNV")
    assert "H" not in mol["atoms"]["elements"]      # sin hidrógenos: serían más de 2.000 átomos


def test_the_dna_example_is_the_one_of_the_microscope():
    mol = cc.molecule("dna")
    assert mol["pairs"] == len(cc.DNA_EXAMPLE) == 10
    assert mol["sequence"] == cc.DNA_EXAMPLE
    assert set(mol["atoms"]["elements"]) == {"H", "C", "N", "O", "P"}


def test_the_double_helix_stands_upright():
    """De pie es como se reconoce: el eje de la hélice es el alto, no el ancho."""
    xyz = cc.molecule("dna")["atoms"]["positions_nm"]
    extent = [max(abs(v) for v in xyz[axis::3]) for axis in range(3)]
    assert extent[1] > 1.5 and extent[1] > 1.5 * max(extent[0], extent[2])


def test_console_shows_the_four_families_and_a_card(monkeypatch, capsys):
    """La opción Q: las cuatro, y al elegir los lípidos sale la ficha del colesterol."""
    from ui import console
    answers = iter(["2", ""])
    monkeypatch.setattr(console, "tr", Translator("es"))
    monkeypatch.setattr("builtins.input", lambda prompt="": next(answers))
    console.option_chemistry()
    out = capsys.readouterr().out
    assert "Glúcidos" in out and "Ácidos nucleicos" in out
    assert "Colesterol" in out and "C27H46O" in out and "pubchem" in out
    assert "dietas" in out                                  # el aviso de divulgación
    assert "en la web" in out                               # los lípidos no se abren en 3D


def test_console_opens_the_hemoglobin_in_the_microscope(monkeypatch, capsys):
    from ui import console
    answers, opened = iter(["3", "1", "0", ""]), []
    monkeypatch.setattr(console, "tr", Translator("en"))
    monkeypatch.setattr(console.launcher, "missing_dependencies", lambda: "")
    monkeypatch.setattr(console.launcher, "open_pdb_microscope", lambda path, lang: opened.append((path, lang)))
    monkeypatch.setattr("builtins.input", lambda prompt="": next(answers))
    console.option_chemistry()
    assert opened == [(cc.HEMOGLOBIN_FILE, "en")]
    assert "2HHB" in capsys.readouterr().out


def test_the_microscope_can_open_a_pdb_file():
    from ui import launcher
    command = launcher.pdb_microscope_command(cc.HEMOGLOBIN_FILE, "ca")
    assert command[1:] == ["-m", "microscope", "--pdb", str(cc.HEMOGLOBIN_FILE), "--lang", "ca"]


# ---------- tools/build_cell_molecules.py y el empaquetado ----------

ROOT = cc._HERE.parent
DATA = ROOT / "tests" / "data"


@pytest.fixture(scope="module")
def build():
    """El script que baja y prepara las moléculas, importado sin ejecutarlo (y sin internet)."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("build_cell_molecules",
                                                  ROOT / "tools" / "build_cell_molecules.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_the_script_writes_where_the_module_reads(build):
    assert build.COMPOUNDS_OUT == cc.COMPOUNDS_FILE and build.HEMOGLOBIN_OUT == cc.HEMOGLOBIN_FILE
    assert set(build.COMPOUNDS.values()) == {k for k, m in cc.MOLECULES.items() if m.kind == "compound"}
    assert {code for code, key in build.COMPOUNDS.items()} == {cc.MOLECULES[k].entry for k in build.COMPOUNDS.values()}
    assert build.HEMOGLOBIN[0] == cc.MOLECULES["hemoglobin"].entry


def test_the_script_reads_a_ccd_file_into_what_the_project_carries(build):
    """La glucosa del CCD (tests/data/ccd_GLC.cif), leída por el script, es la que va en el proyecto."""
    glucose = build.compound((DATA / "ccd_GLC.cif").read_text(encoding="utf-8"))
    assert {"ccd": "GLC", **glucose} == cc.compounds()["glucose"]
    assert glucose["formula"] == "C6H12O6" and len(glucose["atoms"]) == 24
    assert sorted({a["el"] for a in glucose["atoms"]}) == ["C", "H", "O"]


def test_the_script_keeps_only_the_atoms_of_one_chain(build):
    pdb = "\n".join([
        "HEADER    OXYGEN TRANSPORT                        07-MAR-84   2HHB",
        "DBREF  2HHB A    1   141  UNP    P01922   HBA_HUMAN        1    141",
        "DBREF  2HHB B    1   146  UNP    P02023   HBB_HUMAN        1    146",
        "ATOM      1  N   VAL A   1      19.206  29.437  42.865  1.00 41.29           N",
        "ATOM   1070  N   VAL B   1       9.223  20.614   8.142  1.00 59.65           N",
        "HETATM 4385 FE   HEM A 142       8.064   7.400  14.896  1.00 14.36          FE",
        "HETATM 4703  O   HOH A 143      16.098  20.212  13.590  1.00 30.66           O",
    ])
    chain = build.hemoglobin_chain(pdb, "A").splitlines()
    assert [line[:6] for line in chain] == ["HEADER", "DBREF ", "ATOM  ", "TER   ", "END"]
    assert "HBA_HUMAN" in chain[1] and " VAL A " in chain[2]


def test_the_saved_hemoglobin_is_one_chain_without_heme_or_water():
    lines = cc.HEMOGLOBIN_FILE.read_text(encoding="utf-8").splitlines()
    atoms = [line for line in lines if line.startswith("ATOM")]
    assert atoms and {line[21] for line in atoms} == {"A"}
    assert not [line for line in lines if line.startswith("HETATM")]


def test_the_molecule_files_go_inside_the_package():
    """La web publicada instala el núcleo desde git, sin -e: lo que no esté en package-data no
    llega al servidor y la hemoglobina daría error."""
    import tomllib
    from fnmatch import fnmatch
    package_data = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))[
        "tool"]["setuptools"]["package-data"]
    for path in (cc.COMPOUNDS_FILE, cc.HEMOGLOBIN_FILE):
        relative = path.relative_to(ROOT).as_posix()            # dnainvent/data/hemoglobin_2hhb_a.pdb
        assert any(relative.startswith(package.replace(".", "/") + "/")
                   and any(fnmatch(relative[len(package) + 1:], pattern) for pattern in patterns)
                   for package, patterns in package_data.items()), relative

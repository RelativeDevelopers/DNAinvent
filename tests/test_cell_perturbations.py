"""«Qué le pasa a una célula» (#77): los ejemplos precalculados con CellGemma y la consola.

Sin internet y sin modelo: todo sale de dnainvent/data/cellgemma.json.
"""

import json

import pytest

from dnainvent import cell_perturbations as cp
from dnainvent.database.catalog import CATALOG_GENES
from i18n import Translator


@pytest.fixture
def four_and_five(tmp_path, monkeypatch):
    """Devuelve una función que deja el JSON con los ejemplos que se le pidan.

    Sirve para lo que más importa de esta sección: hoy hay cuatro ejemplos porque el de ABL1 salió
    mal y hay que repetirlo. Cuando llegue el bueno, se añade al JSON y la pantalla tiene que salir
    con cinco sin tocar una línea de código.
    """
    def with_examples(items: list[dict]):
        data = {**cp.data(), "ejemplos": items}
        path = tmp_path / "cellgemma.json"
        path.write_text(json.dumps(data, ensure_ascii=False), encoding="utf-8")
        cp.data.cache_clear()
        monkeypatch.setattr(cp, "DATA_FILE", path)
        return data
    yield with_examples
    cp.data.cache_clear()


@pytest.fixture
def fifth():
    """El ejemplo que falta (ABL1 en K562), imitado a partir de uno de los buenos."""
    item = json.loads(json.dumps(cp.example("tp53-crispri-k562")))
    item["id"] = "abl1-crispri-k562"
    item["perturbacion"] = "ABL1"
    item["genes_catalogo"] = ["ABL1", "BCR"]
    item["titulo"] = {"es": "Apagar ABL1 con CRISPRi", "ca": "Apagar ABL1 amb CRISPRi",
                      "en": "Silencing ABL1 with CRISPRi"}
    return item


# ---------- Los datos ----------

def test_the_precalculation_carries_model_date_and_credits():
    assert cp.model() == "google/cellgemma-e4b" and cp.version() >= 1
    assert cp.computed_on().count("-") == 2                      # AAAA-MM-DD: si se repite, se ve
    assert cp.credits() and any("cellgemma" in source for source in cp.credits())


def test_the_bad_abl1_example_is_not_published():
    """Salió al revés (21 de 25 «suben» con lfc <= 0) y Alexei lo va a repetir en Colab."""
    assert cp.example("abl1-crispri-k562") is None
    assert [item["id"] for item in cp.examples()] == [
        "tp53-crispri-k562", "brca1-crispri-k562", "ldlr-crispri-k562", "imatinib-a549"]


def test_every_example_has_what_the_screen_needs():
    for item in cp.examples():
        assert item["tipo"] in cp.KINDS
        assert item["linea"] and item["perturbacion"] and item["dataset"]
        assert (item["dosis"] is None) == (item["tipo"] == "crispri")
        assert set(item["titulo"]) == set(cp.LANGUAGES)
        assert len(item["suben"]) == len(item["bajan"]) == 25
        for gene in item["suben"] + item["bajan"]:
            assert gene["gen"] and isinstance(gene["lfc"], (int, float))


def test_the_genes_that_are_linked_really_have_a_card():
    """Los de genes_catalogo llevan a su ficha: si uno no estuviera en el catálogo, el enlace
    llevaría a una página que no existe."""
    assert [cp.catalog_genes(item) for item in cp.examples()] == [
        ["TP53"], ["BRCA1", "TP53"], ["LDLR", "APOE"], ["ABL1"]]
    for item in cp.examples():
        assert set(item["genes_catalogo"]) <= set(CATALOG_GENES), item["id"]


def test_the_examples_point_in_the_direction_they_say(fifth):
    """Lo que falló en el ABL1 viejo: la mayoría de los «suben» tienen que subir de verdad."""
    for item in cp.examples():
        for side, right in (("suben", lambda v: v > 0), ("bajan", lambda v: v < 0)):
            good = [gene for gene in item[side] if right(gene["lfc"])]
            assert len(good) >= 15, (item["id"], side, len(good))


@pytest.mark.parametrize("language", cp.LANGUAGES)
def test_the_notice_and_the_titles_are_in_the_three_languages(language):
    notice = cp.notice(language)
    assert notice and "IA" in notice.upper() or "AI" in notice.upper()
    for item in cp.examples():
        assert cp.title(item, language)


def test_an_unknown_language_falls_back_to_english():
    assert cp.notice("de") == cp.notice("en")


@pytest.mark.parametrize("language", cp.LANGUAGES)
def test_every_text_of_the_section_is_translated(language):
    tr = Translator(language)
    tr._fallback = {}                               # sin el español de reserva: que falte se note
    keys = ["cell_perturbations.title", "cell_perturbations.lead", "cell_perturbations.choose",
            "cell_perturbations.empty", "cell_perturbations.cell_line", "cell_perturbations.what",
            "cell_perturbations.dose", "cell_perturbations.up", "cell_perturbations.down",
            "cell_perturbations.change_help", "cell_perturbations.genes",
            "cell_perturbations.model", "cell_perturbations.credits",
            "menu.anatomy.perturbations"]
    keys += [f"cell_perturbations.kinds.{kind}" for kind in cp.KINDS]
    keys += [f"cell_perturbations.lines.{item['linea']}" for item in cp.examples()]
    missing = [key for key in keys if tr(key) == key]
    assert not missing, missing


@pytest.mark.parametrize("language", cp.LANGUAGES)
def test_nothing_sounds_like_medical_advice(language):
    """Es divulgación: una predicción de un modelo, no un tratamiento."""
    tr = Translator(language)
    forbidden = ("cura", "curar", "tratamiento", "treatment", "deberías", "hauries",
                 "you should", "receta", "recepta", "prescription", "diagnóstic", "diagnostic")
    texts = [tr("cell_perturbations.lead"), tr("cell_perturbations.what"),
             *(tr(f"cell_perturbations.kinds.{kind}", name="X") for kind in cp.KINDS),
             *(tr(f"cell_perturbations.lines.{item['linea']}") for item in cp.examples())]
    for text in texts:
        assert not [word for word in forbidden if word in text.lower()], text


def test_the_data_file_goes_inside_the_package():
    """La web publicada instala el núcleo desde git, sin -e: lo que no esté en package-data no
    llega al servidor y la sección saldría vacía."""
    import tomllib
    from fnmatch import fnmatch
    root = cp._HERE.parent
    package_data = tomllib.loads((root / "pyproject.toml").read_text(encoding="utf-8"))[
        "tool"]["setuptools"]["package-data"]
    relative = cp.DATA_FILE.relative_to(root).as_posix()
    assert any(relative.startswith(package.replace(".", "/") + "/")
               and any(fnmatch(relative[len(package) + 1:], pattern) for pattern in patterns)
               for package, patterns in package_data.items()), relative


# ---------- La consola (opción A -> 7) ----------

def console_screen(monkeypatch, capsys, answers, language="es"):
    from ui import console
    steps = iter(answers)
    monkeypatch.setattr(console, "tr", Translator(language))
    monkeypatch.setattr(console, "catalog", lambda: None)        # sin catálogo: sin fichas de genes
    monkeypatch.setattr("builtins.input", lambda prompt="": next(steps))
    console.anatomy_perturbations()
    return capsys.readouterr().out


def flat(text: str) -> str:
    """La consola parte las frases en líneas de 64: para buscarlas, todo en una."""
    return " ".join(text.replace("!", " ").split())


def test_console_lists_the_examples_and_shows_one(monkeypatch, capsys):
    out = console_screen(monkeypatch, capsys, ["1", ""])
    assert "Apagar TP53 con CRISPRi" in out and "Imatinib en células de pulmón (A549)" in out
    assert "K562" in out and "CRISPRi" in out
    assert "Genes que suben" in out and "Genes que bajan" in out
    assert "NCL" in out and "-0,23" in out and "+0,22" in out    # el cambio, con el signo
    assert "google/cellgemma-e4b (Apache 2.0)" in out and "Tahoe-100M" in out
    assert "2026-12-23" in out                                   # la fecha del precálculo


def test_console_always_shows_the_notice(monkeypatch, capsys):
    """No puede quedar escondido: sale en la lista y otra vez en la ficha del ejemplo."""
    out = flat(console_screen(monkeypatch, capsys, ["4", ""]))
    assert out.count("No es un resultado de laboratorio ni consejo médico") >= 2
    assert "Imatinib" in out and "1 uM" in out                   # el fármaco con su dosis


@pytest.mark.parametrize("language, title", [("ca", "Què li passa a una cèl·lula"),
                                             ("en", "What happens to a cell")])
def test_console_in_the_other_languages(monkeypatch, capsys, language, title):
    out = console_screen(monkeypatch, capsys, ["2", ""], language)
    assert title in out and cp.notice(language)[:30] in flat(out)
    assert cp.title(cp.example("brca1-crispri-k562"), language) in out


def test_console_offers_the_cards_of_the_genes_of_the_catalog(monkeypatch, capsys):
    """Los genes de genes_catalogo llevan a su ficha (aquí, LDLR y APOE)."""
    from ui import console
    answers, opened = iter(["3", "2", "", ""]), []
    monkeypatch.setattr(console, "tr", Translator("es"))
    monkeypatch.setattr(console, "catalog", lambda: object())
    monkeypatch.setattr(console.queries, "genes",
                        lambda conn: [{"id": 7, "symbol": "LDLR", "name": "LDL receptor"},
                                      {"id": 9, "symbol": "APOE", "name": "apolipoprotein E"}])
    monkeypatch.setattr(console, "show_gene_card", lambda gene_id: opened.append(gene_id))
    monkeypatch.setattr("builtins.input", lambda prompt="": next(answers))
    console.anatomy_perturbations()
    out = capsys.readouterr().out
    assert "LDLR" in out and "APOE" in out
    assert opened == [9]                                         # la ficha de APOE


# ---------- Con cuatro ejemplos y con cinco (lo que pide la tarjeta #77) ----------

def test_the_screen_works_with_four_examples_and_with_five(monkeypatch, capsys, four_and_five, fifth):
    four = cp.examples()
    assert len(four) == 4
    for items in (four, [fifth] + four):
        four_and_five(items)
        assert len(cp.examples()) == len(items)
        out = console_screen(monkeypatch, capsys, ["1", ""])
        for item in items:                                       # todos salen en la lista
            assert cp.title(item, "es") in out
        assert cp.title(items[0], "es") in out                   # y la ficha es la del primero
        assert "Genes que suben" in out


def test_the_screen_holds_up_without_any_example(monkeypatch, capsys, four_and_five):
    """Si un día el JSON llega vacío, la sección lo dice y no se rompe."""
    four_and_five([])
    out = console_screen(monkeypatch, capsys, [])
    assert "Todavía no hay ningún ejemplo" in out and cp.notice("es")[:30] in flat(out)

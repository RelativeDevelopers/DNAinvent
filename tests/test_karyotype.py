"""El cariotipo: grupos, bandas reales (UCSC, GRCh38) y genes colocados en su sitio."""

import sqlite3

import pytest

from dnainvent import karyotype as k


def test_24_chromosomes_in_7_groups():
    members = [c for group in k.GROUPS.values() for c in group]
    assert len(k.GROUPS) == 7 and len(members) == 24 and set(members) == set(k.CHROMOSOMES)


@pytest.mark.parametrize("chromosome", k.CHROMOSOMES)
def test_bands_cover_the_chromosome_without_gaps(chromosome):
    bands = k.bands(chromosome)
    assert bands[0]["start"] == 0 and all(a["end"] == b["start"] for a, b in zip(bands, bands[1:]))
    assert [b["stain"] for b in bands].count("acen") == 2
    assert 0 < k.centromere(chromosome) < k.length(chromosome)


def test_known_lengths():
    assert k.length("1") == 248_956_422 and k.length("21") == 46_709_983


@pytest.mark.parametrize("chromosome, position, band", [
    ("11", 5_225_464, "p15.4"), ("17", 7_668_421, "p13.1"), ("7", 117_480_025, "q31.2"),
    ("22", 23_179_704, "q11.23"), ("9", 130_713_043, "q34.12"), ("1", None, None), ("MT", 5, None)])
def test_band_at(chromosome, position, band):
    assert k.band_at(chromosome, position) == band


def test_overview_places_genes():
    conn = sqlite3.connect(":memory:")
    conn.execute("CREATE TABLE genes (id, symbol, name, chromosome, start_pos, end_pos, taxon_id)")
    conn.executemany("INSERT INTO genes VALUES (?,?,?,?,?,?,?)", [
        (1, "BRCA1", "", "17", 43_044_295, 43_125_364, 9606), (2, "TP53", "", "17", 7_668_421, 7_687_490, 9606),
        (3, "Trp53", "", "11", 69_471_185, 69_482_699, 10090)])
    chromosomes = {c["name"]: c for g in k.overview(conn) for c in g["chromosomes"]}
    assert [(g["symbol"], g["band"]) for g in chromosomes["17"]["genes"]] == [("TP53", "17p13.1"), ("BRCA1", "17q21.31")]
    assert chromosomes["11"]["genes"] == []              # el gen de ratón no cuenta
    assert len(k.overview()) == 7


@pytest.mark.parametrize("language", ["es", "ca", "en"])
def test_every_group_shape_and_note_has_its_text(language):
    from i18n import Translator
    tr = Translator(language)
    keys = ([f"groups.{g}" for g in k.GROUPS] + [f"notes.{c}" for c in k.WITH_NOTE]
            + [f"shapes.{k.shape(c)}" for c in k.CHROMOSOMES])
    assert all(tr(f"karyotype.{key}") != f"karyotype.{key}" for key in keys)


def test_console_karyotype(monkeypatch, capsys):
    """Un cromosoma que no existe no rompe nada; el 17 lleva a la ficha de TP53; el Y no tiene genes."""
    from i18n import Translator
    from ui import console
    conn = sqlite3.connect(":memory:")
    conn.execute("CREATE TABLE genes (id, symbol, name, chromosome, start_pos, end_pos, taxon_id)")
    conn.execute("INSERT INTO genes VALUES (5, 'TP53', 'tumor protein p53', '17', 7668421, 7687490, 9606)")
    answers, opened = iter(["25", "17", "1", "y", ""]), []
    monkeypatch.setattr(console, "tr", Translator("es"))
    monkeypatch.setattr(console, "catalog", lambda: conn)
    monkeypatch.setattr(console, "show_gene_card", opened.append)
    monkeypatch.setattr("builtins.input", lambda prompt="": next(answers))
    console.db_karyotype()
    out = capsys.readouterr().out
    assert opened == [5]
    assert "Grupo G" in out and "17p13.1" in out and "83,3 millones de letras" in out
    assert "SRY" in out and "Ninguno de los genes de serie" in out

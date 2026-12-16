"""«Cómo una célula se vuelve cancerosa» (#68): textos en los tres idiomas, genes de serie y consola."""

import pytest

from dnainvent import cancer_cells as cc
from i18n import Translator


def test_genes_are_in_the_series_and_have_a_role():
    from dnainvent.database.catalog import CATALOG_GENES
    assert {s for symbols in cc.ROLES.values() for s in symbols} <= set(CATALOG_GENES)
    assert cc.role_of("tp53") == "brake" and cc.role_of("ABL1") == "accelerator" and cc.role_of("HBB") is None
    assert all(url.startswith("https://www.cancer.gov/") for url in cc.SOURCES)


@pytest.mark.parametrize("language", ["es", "ca", "en"])
def test_every_section_and_role_has_its_text(language):
    tr = Translator(language)
    keys = [f"cancer_cells.{group}.{key}.{part}" for group, names in (("sections", cc.SECTIONS), ("roles", cc.ROLES))
            for key in names for part in ("title", "text")]
    assert all(tr(key) != key for key in keys)
    for role, symbols in cc.ROLES.items():                # cada texto nombra sus genes
        assert all(s in tr(f"cancer_cells.roles.{role}.text") for s in symbols)


def test_console(monkeypatch, capsys):
    """El texto sale entero, con el aviso y las fuentes, y el 3 (tras ABL1 y BCR) abre TP53."""
    from ui import console
    genes = [{"id": n, "symbol": s, "name": ""} for n, s in enumerate(("HBB", "TP53", "ABL1", "BCR"), start=1)]
    answers, opened = iter(["3", ""]), []
    monkeypatch.setattr(console, "tr", Translator("es"))
    monkeypatch.setattr(console, "catalog", lambda: object())
    monkeypatch.setattr(console.queries, "genes", lambda conn: genes)
    monkeypatch.setattr(console, "show_gene_card", opened.append)
    monkeypatch.setattr("builtins.input", lambda prompt="": next(answers))
    console.db_cancer_cells()
    out = capsys.readouterr().out
    assert opened == [2] and "El freno" in out and "cancer.gov" in out
    assert " ".join(console.tr("database.disclaimer").split()) in " ".join(out.split())


def test_console_without_catalog(monkeypatch, capsys):
    from ui import console
    monkeypatch.setattr(console, "tr", Translator("ca"))
    monkeypatch.setattr(console, "catalog", lambda: None)
    console.db_cancer_cells()                             # se lee igual y vuelve sola
    assert "El fre" in capsys.readouterr().out

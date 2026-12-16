"""AlphaGenome Atlas (fase 1, #52): posición GRCh38 desde ClinVar, puntuaciones y ficha. Sin internet."""
import sqlite3

import numpy as np
import pytest

from dnainvent.database import alphagenome, cards, clinvar, open_database
from dnainvent.database.catalog import open_catalog
from test_cards import conn, ids  # noqa: F401  (fixture con el catálogo de HBB)


@pytest.mark.parametrize("spdi, expected", [
    ("NC_000011.10:5226938:G:C", {"grch38_chr": "11", "grch38_pos": 5226939, "grch38_ref": "G", "grch38_alt": "C"}),
    ("NC_000023.11:100:A:T", {"grch38_chr": "X", "grch38_pos": 101, "grch38_ref": "A", "grch38_alt": "T"}),
    ("NC_000012.12:5:AT:", {"grch38_chr": "12", "grch38_pos": 6, "grch38_ref": "AT", "grch38_alt": ""}),
    ("NC_012920.1:3242:A:G", None),          # mitocondrial: no es NC_0000xx de GRCh38
    ("NC_000025.1:1:A:G", None), ("", None), (None, None),
])
def test_parse_spdi(spdi, expected):
    assert clinvar.parse_spdi(spdi) == expected


def test_clinvar_guarda_la_posicion_grch38(conn):  # noqa: F811
    filas = conn.execute("SELECT COUNT(*) FROM variants WHERE grch38_pos IS NOT NULL").fetchone()[0]
    assert filas > 0
    v = conn.execute("SELECT * FROM variants WHERE grch38_pos IS NOT NULL").fetchone()
    assert (v["hgvs_c"], v["grch38_chr"], v["grch38_pos"], v["grch38_ref"], v["grch38_alt"]) == (
        "c.20A>T", "11", 5227002, "T", "A")


class Marco:
    """Lo mínimo de un DataFrame de pandas que usa best_cell."""
    def __init__(self, **cols):
        self.columns = list(cols)
        self._c = cols
        self.index = [f"pista{i}" for i in range(len(next(iter(cols.values()), [])))]

    def __len__(self):
        return len(self.index)

    def __getitem__(self, k):
        valores = self._c[k]
        return type("S", (), {"iloc": valores})()


class AnnData:
    def __init__(self, X, quantiles=None, var=None, obs=None):
        self.X = np.array(X, dtype=float)
        self.layers = {"quantiles": np.array(quantiles, dtype=float)} if quantiles is not None else {}
        self.var, self.obs = var, obs


def test_best_cell_elige_el_mayor_cuantil_en_valor_absoluto():
    d = AnnData([[0.5, 2.0, -0.1]], [[0.3, 0.6, -0.99]],
                var=Marco(name=["Hígado", "Pulmón", "Sangre"], ontology_curie=["UBERON:0002107", "UBERON:0002048", "UBERON:0000178"]),
                obs=Marco(gene_name=["HBB"]))
    assert alphagenome.best_cell(d) == {"score": -0.1, "quantile": -0.99, "track": "Sangre",
                                        "ontology_term": "UBERON:0000178", "gene": "HBB"}


def test_best_cell_sin_cuantiles_ni_metadatos():
    assert alphagenome.best_cell(AnnData([[1.0, -3.0]])) == {
        "score": -3.0, "quantile": None, "track": None, "ontology_term": None, "gene": None}
    assert alphagenome.best_cell(AnnData(np.zeros((0, 0)))) is None


class Cliente:
    def __init__(self, falla=()):
        self.consultas, self.falla = [], set(falla)

    def scorer_metadata(self):
        return {"RNA_SEQ": None, "SPLICE": None}

    def query_variant(self, variant, *, requested_scorers):
        self.consultas.append((variant, tuple(requested_scorers)))
        if variant[1] in self.falla:
            raise RuntimeError("sin datos")
        return {s: AnnData([[0.2, 0.9]], [[0.1, 0.95]]) for s in requested_scorers}


def test_fetch_guarda_y_la_ficha_lo_ensena(conn):  # noqa: F811
    _, hbs, _ = ids(conn)
    cliente = Cliente()
    r = alphagenome.fetch(conn, cliente, lambda *a: a)
    assert r["done"] == r["variants"] > 0 and r["scorers"] == ["RNA_SEQ", "SPLICE"]
    assert cliente.consultas[0][0][0].startswith("chr11")
    ficha = cards.variant_card(conn, hbs)["ai_scores"]
    assert {s["scorer"] for s in ficha} == {"RNA_SEQ", "SPLICE"} and ficha[0]["quantile"] == 0.95
    fuente = conn.execute("SELECT commercial_ok FROM sources WHERE code = 'alphagenome_atlas'").fetchone()
    assert fuente["commercial_ok"] == 0                       # licencia no comercial
    assert alphagenome.fetch(conn, cliente, lambda *a: a)["variants"] == 0   # ya hechas: no repite


def test_fetch_sigue_si_una_variante_falla(conn):  # noqa: F811
    filas = alphagenome.variants_to_score(conn)
    cliente = Cliente(falla={filas[0]["grch38_pos"]})
    r = alphagenome.fetch(conn, cliente, lambda *a: a, scorers=["RNA_SEQ"])
    assert r["failed"] >= 1 and r["done"] == r["variants"] - r["failed"]


def test_ficha_sin_predicciones_y_catalogo_v5(tmp_path, conn):  # noqa: F811
    _, hbs, _ = ids(conn)
    assert cards.variant_card(conn, hbs)["ai_scores"] == []
    # Un catálogo v5 (sin la tabla nueva) se sigue pudiendo leer: la web no se rompe
    conn.execute("DROP TABLE variant_ai_scores")
    conn.execute("PRAGMA user_version = 5")
    conn.commit()
    ro = open_catalog(tmp_path / "catalog.db")
    assert cards.variant_card(ro, hbs)["ai_scores"] == []
    ro.close()


def test_herramienta_no_guarda_sin_licencia_ni_clave(monkeypatch, capsys):
    import importlib.util
    import sys
    from pathlib import Path
    monkeypatch.setattr(sys, "path", list(sys.path))   # la herramienta toca sys.path: se deshace al acabar
    spec = importlib.util.spec_from_file_location("fetch_ag", Path(__file__).parents[1] / "tools" / "fetch_alphagenome.py")
    tool = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(tool)
    monkeypatch.delenv("ALPHA_GENOME_API_KEY", raising=False)
    assert tool.main([]) == 2 and "Falta la clave" in capsys.readouterr().out


def test_las_22_puntuaciones_tienen_familia():
    """Alexei pidió guardar y enseñar los 22 puntuadores del Atlas, no un subconjunto (#52)."""
    todos = [s for grupo in alphagenome.FAMILIES.values() for s in grupo]
    assert len(todos) == 22 and len(set(todos)) == 22
    assert alphagenome.family("rna_seq") == "expression"
    assert alphagenome.family("INVENTADO_POR_EL_ATLAS") == "other"


def test_la_tabla_no_repite_el_nombre_del_puntuador_ni_el_de_la_pista(conn):  # noqa: F811
    """Esquema 7: los textos van en ai_scorers y ai_tracks, y en cada fila solo su número."""
    alphagenome.fetch(conn, Cliente(), lambda *a: a, scorers=["RNA_SEQ", "RNA_SEQ"])
    assert conn.execute("SELECT COUNT(*) FROM ai_scorers").fetchone()[0] == 1
    assert conn.execute("SELECT family FROM ai_scorers").fetchone()[0] == "expression"
    pistas = conn.execute("SELECT COUNT(*) FROM ai_tracks").fetchone()[0]
    variantes = conn.execute("SELECT COUNT(*) FROM variant_ai_fetch").fetchone()[0]
    assert pistas <= 1 and variantes > 0      # la misma pista para todas: una sola fila


def test_la_ficha_agrupa_las_puntuaciones_por_familia(conn):  # noqa: F811
    _, hbs, _ = ids(conn)
    alphagenome.fetch(conn, Cliente(), lambda *a: a,
                      scorers=["AVI_SCORE", "RNA_SEQ", "SPLICE_SITES", "DNASE"])
    grupos = cards.ai_scores_by_family(cards.variant_card(conn, hbs)["ai_scores"])
    assert [g["family"] for g in grupos] == ["summary", "expression", "splicing", "accessibility"]
    assert all(len(g["scores"]) == 1 and g["top"]["quantile"] == 0.95 for g in grupos)


def test_la_consola_ensena_una_linea_por_familia_y_las_22_si_se_piden(conn, capsys, monkeypatch):  # noqa: F811
    """La ficha de la consola: de serie, la puntuación más destacada de cada familia; con la
    opción del menú, los 22 puntuadores. Siempre con el aviso y la cita (licencia)."""
    from i18n import Translator
    from ui import console

    monkeypatch.setattr(console, "tr", Translator("es"))
    _, hbs, _ = ids(conn)
    alphagenome.fetch(conn, Cliente(), lambda *a: a, scorers=["AVI_SCORE", "RNA_SEQ", "CAGE"])
    grupos = cards.ai_scores_by_family(cards.variant_card(conn, hbs)["ai_scores"])

    console.print_ai_scores(grupos)
    resumido = capsys.readouterr().out
    assert "Qué predice la IA (AlphaGenome)" in resumido
    assert "El resumen de la IA" in resumido and "Cuánto se fabrica" in resumido
    # De «Cuánto se fabrica» solo sale la más destacada: CAGE y RNA_SEQ empatan a cuantil y manda
    # el orden alfabético, así que se ve CAGE y no RNA_SEQ
    assert "Dónde arranca la lectura" in resumido and "Cantidad de ARN" not in resumido
    assert "cuantil 0,95" in resumido
    assert "AlphaGenome Output Terms of Use" in resumido and "Cheng et al. 2026" in resumido

    console.print_ai_scores(grupos, every_one=True)
    assert "Cantidad de ARN" in capsys.readouterr().out       # RNA_SEQ, la otra de «Cuánto se fabrica»

    console.print_ai_scores([])                                       # sin predicciones, ni título
    assert capsys.readouterr().out == ""


def test_el_nombre_del_puntuador_nunca_es_el_codigo_de_la_clave(monkeypatch):
    from i18n import Translator
    from ui import console

    monkeypatch.setattr(console, "tr", Translator("es"))
    assert console.ai_scorer_name("SPLICE_SITES") == "Las costuras del corte"
    assert console.ai_scorer_name("INVENTADO_POR_EL_ATLAS") == "INVENTADO_POR_EL_ATLAS"
    assert console.ai_score_line({"scorer": "AVI_SCORE", "score": None, "quantile": None,
                                  "track": None, "gene": None}) == "Resumen (AVI)"
    # El Atlas puede destacar un gen vecino: hay que decir cuál
    assert console.ai_score_line({"scorer": "RNA_SEQ", "score": None, "quantile": None,
                                  "track": None, "gene": "IGLC2"}) == "Cantidad de ARN · Gen: IGLC2"


def test_un_catalogo_del_esquema_6_se_actualiza_al_7(tmp_path):
    ruta = tmp_path / "viejo.db"
    viejo = open_database(ruta)
    viejo.executescript("DROP TABLE variant_ai_scores;"
                        "CREATE TABLE variant_ai_scores (variant_id INTEGER, scorer TEXT);"
                        "PRAGMA user_version = 6;")
    viejo.commit()
    viejo.close()
    nuevo = open_database(ruta)
    assert nuevo.execute("PRAGMA user_version").fetchone()[0] == 7
    assert [c[1] for c in nuevo.execute("PRAGMA table_info(variant_ai_scores)")] == [
        "variant_id", "scorer_id", "score", "quantile", "track_id", "gene"]
    for tabla in ("ai_scorers", "ai_tracks", "variant_ai_fetch"):
        assert nuevo.execute(f"SELECT COUNT(*) FROM {tabla}").fetchone()[0] == 0
    nuevo.close()

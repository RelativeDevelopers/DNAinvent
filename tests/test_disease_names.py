"""Tests de las enfermedades a las que ClinVar ha cambiado el nombre (tarjeta #52)."""

import pytest

from dnainvent.database import cards, get_or_create_source, open_database, queries, texts
from dnainvent.database.chembl import _match_disease
from dnainvent.database.curated import APPROVALS, DISEASE_EQUIVALENTS
from dnainvent.database.disease_names import RENAMED, canonical, other_names


@pytest.fixture
def conn(tmp_path):
    conn = open_database(tmp_path / "test.db")
    yield conn
    conn.close()


def add_disease(conn, name, mondo=None) -> int:
    return conn.execute("INSERT INTO diseases (name_en, mondo_id) VALUES (?, ?)", (name, mondo)).lastrowid


def add_gene(conn, causal: dict) -> int:
    """Un gen con tantas variantes causales para cada enfermedad."""
    source = get_or_create_source(conn, "clinvar")
    conn.execute("INSERT OR IGNORE INTO organisms (taxon_id, scientific_name) VALUES (9606, 'Homo sapiens')")
    gene = conn.execute("INSERT INTO genes (symbol, taxon_id, source_id) VALUES ('HBB', 9606, ?)",
                        (source,)).lastrowid
    sequence = conn.execute("INSERT INTO sequences (taxon_id, accession, mol_type, source_id) "
                            "VALUES (9606, 'NM_000518', 'mrna', ?)", (source,)).lastrowid
    for name, count in causal.items():
        disease = add_disease(conn, name)
        for i in range(count):
            variant = conn.execute("INSERT INTO variants (gene_id, sequence_id, hgvs_c, source_id) "
                                   "VALUES (?, ?, ?, ?)",
                                   (gene, sequence, f"c.{disease}{i}A>T", source)).lastrowid
            conn.execute("INSERT INTO variant_diseases (variant_id, disease_id, effect, source_id) "
                         "VALUES (?, ?, 'causal', ?)", (variant, disease, source))
    return gene


def test_table_is_consistent():
    assert len(set(RENAMED.values())) == len(RENAMED)          # uno a uno
    assert not set(RENAMED) & set(RENAMED.values())            # sin cadenas
    assert canonical("Cystic fibrosis") == "Cystic fibrosis" and canonical(None) is None
    assert other_names("lymphoma") == ["Malignant lymphoma"] and other_names(None) == []


def test_renamed_diseases_keep_their_texts():
    for lang in texts.LANGUAGES:
        for old, new in (("Hb SS disease", "Sickle cell-hemoglobin SS disease"),
                         ("beta Thalassemia", "Beta thalassemia")):
            assert texts.disease_name(new, lang) == texts.disease_name(old, lang) is not None
        new = "Deficiency of glucose-6-phosphate dehydrogenase"
        assert texts.disease_note(new, lang) == texts.disease_note("G6PD deficiency", lang) is not None
    assert texts.sources("disease_notes", new) == texts.sources("disease_notes", "G6PD deficiency") != []
    assert texts.disease_name("Hodgkin lymphoma", "es") == "Linfoma de Hodgkin"   # el suyo, no «clásico»


def test_ties_with_the_last_disease_are_included(conn):
    """El caso real: la falciforme empataba en el quinto puesto y perdía por orden alfabético."""
    gene = add_gene(conn, {"A": 5, "Heinz body anemia": 3, "Sickle cell-hemoglobin SS disease": 3, "Z": 1})
    names = [d["name_en"] for d in queries.diseases_for_drugs(conn, gene, 2)]
    assert names == ["A", "Heinz body anemia", "Sickle cell-hemoglobin SS disease"]
    assert len(queries.diseases_for_drugs(conn, gene, 10)) == 4
    assert queries.diseases_for_drugs(conn, -1, 5) == []


def test_chembl_indications_find_the_renamed_disease(conn):
    lymphoma = add_disease(conn, "Malignant lymphoma")
    assert _match_disease(conn, {"efo_term": "lymphoma"}) == lymphoma
    exact = add_disease(conn, "Lymphoma")                       # si están los dos, gana el exacto
    assert _match_disease(conn, {"efo_term": "lymphoma"}) == exact
    assert _match_disease(conn, {"efo_term": "no existe"}) is None


def test_the_exact_name_wins_over_the_broader_mesh_code(conn):
    conn.execute("INSERT INTO diseases (name_en, mesh_id) VALUES ('Squamous cell carcinoma', 'D002294')")
    lung = add_disease(conn, "Squamous cell carcinoma of lung")
    assert _match_disease(conn, {"efo_id": "EFO:0000708", "efo_term": "squamous cell lung carcinoma",
                                 "mesh_id": "D002294"}) == lung


def test_curated_approvals_and_equivalents_survive_the_new_names(conn):
    assert cards.is_approved_for("CHEMBL521686", "Hereditary breast and ovarian cancer syndrome", 3, None)
    beta = add_disease(conn, "Beta thalassemia")
    major = add_disease(conn, "Homozygous beta thalassemia")
    source = get_or_create_source(conn, "chembl")
    drug = conn.execute("INSERT INTO drugs (name, chembl_id, drug_type, source_id) "
                        "VALUES ('BETI-CEL', 'CHEMBL4594311', 'other', ?)", (source,)).lastrowid
    conn.execute("INSERT INTO drug_diseases (drug_id, disease_id, max_phase, source_id) VALUES (?, ?, 3, ?)",
                 (drug, major, source))
    row = conn.execute("SELECT * FROM diseases WHERE id = ?", (beta,)).fetchone()
    found = cards.disease_drug_rows(conn, row)
    assert [(d["name"], d["approved"]) for d in found] == [("BETI-CEL", True)]
    assert found[0]["registered_as"]["es"] == "Talasemia beta mayor"


def test_curated_uses_the_names_of_the_texts():
    """curated.py va con el nombre de antes: si alguien pone el nuevo, no se encontraría."""
    used = {n for a in APPROVALS.values() for n in a} | set(DISEASE_EQUIVALENTS)
    assert not used & set(RENAMED)

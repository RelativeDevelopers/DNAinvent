"""Base de datos local de genes, variantes y enfermedades reales (SQLite, sin dependencias).

    conn = open_database()                       # ~/.dnainvent/dnainvent.db
    NCBIProvider().import_gene(conn, "HBB")      # gen + ARNm + proteína   (ncbi.py)
    ClinVarProvider().import_variants(conn, "HBB")   # variantes y enfermedades (clinvar.py)

Idea general (ver schema.sql):
  * En local se guardan los METADATOS: ocupan poco y sobre ellos se filtra.
  * La secuencia se descarga BAJO DEMANDA (NCBIProvider.ensure_residues) y se guarda.
  * Cada fila sabe de qué fuente viene y con qué licencia (tabla sources).

Como todo el paquete dnainvent, no imprime nada: avisa con progress(clave, datos), con claves
de i18n (database.stage.*), y los fallos son errores con código.

Para usar otro archivo: variable de entorno DNAINVENT_DB. Borrarlo es seguro: se vuelve a
crear vacío y se reimporta lo que haga falta.
"""

import os
import sqlite3
from pathlib import Path

SCHEMA_PATH = Path(__file__).with_name("schema.sql")
SCHEMA_VERSION = 7
# Catálogos más antiguos que se pueden seguir LEYENDO (la consola y la web): lo nuevo de cada
# versión es opcional al leer, así una web con un catálogo v5 no se rompe al actualizar el núcleo.
CATALOG_MIN_VERSION = 5

# Fuentes conocidas: código -> (nombre, url, licencia, uso comercial permitido)
KNOWN_SOURCES = {
    "refseq": ("NCBI RefSeq", "https://www.ncbi.nlm.nih.gov/refseq/", "public-domain", 1),
    "ncbi_gene": ("NCBI Gene", "https://www.ncbi.nlm.nih.gov/gene/", "public-domain", 1),
    "clinvar": ("NCBI ClinVar", "https://www.ncbi.nlm.nih.gov/clinvar/", "public-domain", 1),
    "mondo": ("Mondo Disease Ontology", "https://mondo.monarchinitiative.org/", "CC-BY-4.0", 1),
    "chembl": ("ChEMBL", "https://www.ebi.ac.uk/chembl/", "CC-BY-SA-3.0", 1),
    "manual": ("DNAinvent (añadido a mano)", None, "public-domain", 1),
    "uniprot": ("UniProt", "https://www.uniprot.org/", "CC-BY-4.0", 1),
    "orphanet": ("Orphanet (Orphadata)", "https://www.orphadata.com/", "CC-BY-4.0", 1),
    # Solo uso no comercial y nunca para decisiones clínicas (AlphaGenome Output Terms of Use)
    "alphagenome_atlas": ("AlphaGenome Atlas (Google DeepMind)", "https://alphagenome.google/atlas",
                          "AlphaGenome-Output-Terms (non-commercial)", 0),
}

# Columnas añadidas en cada versión del esquema (para actualizar bases de datos antiguas)
_MIGRATIONS = {
    2: [
        "ALTER TABLE variants ADD COLUMN review_status TEXT",
        "ALTER TABLE variant_diseases ADD COLUMN clinical_significance TEXT",
        "ALTER TABLE variant_diseases ADD COLUMN review_status TEXT",
        "ALTER TABLE variant_diseases ADD COLUMN rcv_accession TEXT",
    ],
    3: [
        "ALTER TABLE genes ADD COLUMN uniprot_id TEXT",
        "ALTER TABLE drugs ADD COLUMN molecule_type TEXT",
        "ALTER TABLE drugs ADD COLUMN first_approval INTEGER",
        "ALTER TABLE drugs ADD COLUMN withdrawn INTEGER NOT NULL DEFAULT 0",
        "ALTER TABLE drug_targets ADD COLUMN mechanism TEXT",
        "ALTER TABLE drug_diseases ADD COLUMN indication TEXT",
        "ALTER TABLE drug_diseases ADD COLUMN efo_id TEXT",
        """CREATE TABLE IF NOT EXISTS drug_mechanisms (
               drug_id INTEGER NOT NULL REFERENCES drugs(id),
               target_chembl_id TEXT NOT NULL DEFAULT '', target_name TEXT, target_type TEXT,
               action TEXT, mechanism TEXT NOT NULL DEFAULT '',
               PRIMARY KEY (drug_id, target_chembl_id, mechanism))""",
    ],
    4: ["ALTER TABLE drug_diseases ADD COLUMN evidence TEXT"],
    5: [
        "ALTER TABLE diseases ADD COLUMN orpha_codes TEXT",
        "ALTER TABLE diseases ADD COLUMN inheritance TEXT",
        "ALTER TABLE diseases ADD COLUMN onset TEXT",
        "ALTER TABLE diseases ADD COLUMN prevalence_class TEXT",
        "ALTER TABLE diseases ADD COLUMN prevalence_type TEXT",
        "ALTER TABLE diseases ADD COLUMN prevalence_geo TEXT",
        "ALTER TABLE variants ADD COLUMN freq_source TEXT",
    ],
    6: [
        "ALTER TABLE variants ADD COLUMN grch38_chr TEXT",
        "ALTER TABLE variants ADD COLUMN grch38_pos INTEGER",
        "ALTER TABLE variants ADD COLUMN grch38_ref TEXT",
        "ALTER TABLE variants ADD COLUMN grch38_alt TEXT",
        """CREATE TABLE IF NOT EXISTS variant_ai_scores (
               variant_id INTEGER NOT NULL REFERENCES variants(id), scorer TEXT NOT NULL,
               score REAL, quantile REAL, track TEXT, ontology_term TEXT, gene TEXT,
               source_id INTEGER NOT NULL REFERENCES sources(id), fetched_at TEXT,
               PRIMARY KEY (variant_id, scorer))""",
    ],
    # Los 22 puntuadores del Atlas en vez de 5 (#52): la tabla grande deja de repetir textos.
    # La vieja siempre estaba vacía (nunca se llegó a descargar nada), así que se rehace entera.
    7: [
        "DROP TABLE IF EXISTS variant_ai_scores",
        """CREATE TABLE IF NOT EXISTS ai_scorers (
               id INTEGER PRIMARY KEY, name TEXT NOT NULL UNIQUE, family TEXT NOT NULL)""",
        """CREATE TABLE IF NOT EXISTS ai_tracks (
               id INTEGER PRIMARY KEY, name TEXT NOT NULL, ontology_term TEXT,
               UNIQUE (name, ontology_term))""",
        """CREATE TABLE IF NOT EXISTS variant_ai_fetch (
               variant_id INTEGER PRIMARY KEY REFERENCES variants(id),
               source_id INTEGER NOT NULL REFERENCES sources(id), fetched_at TEXT NOT NULL)""",
        """CREATE TABLE IF NOT EXISTS variant_ai_scores (
               variant_id INTEGER NOT NULL REFERENCES variants(id),
               scorer_id INTEGER NOT NULL REFERENCES ai_scorers(id),
               score REAL, quantile REAL, track_id INTEGER REFERENCES ai_tracks(id), gene TEXT,
               PRIMARY KEY (variant_id, scorer_id)) WITHOUT ROWID""",
    ],
}


def default_path() -> Path:
    return Path(os.environ.get("DNAINVENT_DB") or Path.home() / ".dnainvent" / "dnainvent.db")


def open_database(path: str | Path | None = None) -> sqlite3.Connection:
    """Abre (o crea) la base de datos y la deja en la versión actual del esquema."""
    path = default_path() if path is None else path
    if str(path) != ":memory:":
        Path(path).parent.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(path)
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys = ON")
    exists = conn.execute(
        "SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = 'genes'").fetchone()
    if not exists:
        conn.executescript(SCHEMA_PATH.read_text(encoding="utf-8"))
    else:
        _migrate(conn)
    return conn


def _migrate(conn: sqlite3.Connection) -> None:
    version = conn.execute("PRAGMA user_version").fetchone()[0] or 1
    for target in range(version + 1, SCHEMA_VERSION + 1):
        with conn:
            for statement in _MIGRATIONS.get(target, []):
                try:
                    conn.execute(statement)
                except sqlite3.OperationalError as error:
                    if "duplicate column" not in str(error):
                        raise
            conn.execute(f"PRAGMA user_version = {target}")


def get_or_create_source(conn: sqlite3.Connection, code: str) -> int:
    """Id de una fuente de la tabla sources, creándola si aún no existe."""
    row = conn.execute("SELECT id FROM sources WHERE code = ?", (code,)).fetchone()
    if row:
        return row["id"]
    if code not in KNOWN_SOURCES:
        raise ValueError(f"Fuente desconocida: {code}")
    name, url, license_, commercial_ok = KNOWN_SOURCES[code]
    return conn.execute(
        "INSERT INTO sources (code, name, url, license, commercial_ok) VALUES (?, ?, ?, ?, ?)",
        (code, name, url, license_, commercial_ok),
    ).lastrowid

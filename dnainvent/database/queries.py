"""Consultas de lectura sobre la base de datos: lo que enseñan la consola y (más adelante) la web.

Todas devuelven filas de sqlite3 (se leen como diccionarios: row["symbol"]) o listas de ellas.
"""

import re
import sqlite3

from .disease_names import other_names

SIGNIFICANCE_ORDER = ("pathogenic", "pathogenic/likely pathogenic", "likely pathogenic",
                      "uncertain significance", "conflicting classifications of pathogenicity",
                      "likely benign", "benign/likely benign", "benign")


def genes(conn: sqlite3.Connection) -> list[sqlite3.Row]:
    """Genes guardados, con cuántas variantes tiene cada uno."""
    return conn.execute(
        """SELECT g.*, o.scientific_name, COUNT(v.id) AS variant_count
           FROM genes g JOIN organisms o ON o.taxon_id = g.taxon_id
           LEFT JOIN variants v ON v.gene_id = g.id
           GROUP BY g.id ORDER BY g.symbol""").fetchall()


def find_gene(conn: sqlite3.Connection, symbol: str, taxon_id: int | None = None) -> sqlite3.Row | None:
    sql = ("SELECT g.*, o.scientific_name FROM genes g JOIN organisms o ON o.taxon_id = g.taxon_id "
           "WHERE g.symbol = ? COLLATE NOCASE")
    params: tuple = (symbol.strip(),)
    if taxon_id is not None:
        sql += " AND g.taxon_id = ?"
        params += (taxon_id,)
    return conn.execute(sql + " ORDER BY g.taxon_id = 9606 DESC", params).fetchone()


def sequences(conn: sqlite3.Connection, gene_id: int) -> list[sqlite3.Row]:
    return conn.execute(
        "SELECT * FROM sequences WHERE gene_id = ? ORDER BY is_reference DESC, mol_type, accession, version",
        (gene_id,)).fetchall()


def reference_mrna(conn: sqlite3.Connection, gene_id: int) -> sqlite3.Row | None:
    return conn.execute("SELECT * FROM sequences WHERE gene_id = ? AND mol_type = 'mrna' "
                        "AND is_reference = 1", (gene_id,)).fetchone()


def significance_counts(conn: sqlite3.Connection, gene_id: int) -> list[tuple[str | None, int]]:
    """(clasificación, nº de variantes), de patogénica a benigna; el resto al final."""
    rows = conn.execute("SELECT clinical_significance AS sig, COUNT(*) AS n FROM variants "
                        "WHERE gene_id = ? GROUP BY sig", (gene_id,)).fetchall()
    rank = {s: i for i, s in enumerate(SIGNIFICANCE_ORDER)}
    return sorted(((r["sig"], r["n"]) for r in rows),
                  key=lambda item: (rank.get(item[0], len(rank)), -item[1]))


def diseases(conn: sqlite3.Connection, gene_id: int, limit: int = 10) -> list[sqlite3.Row]:
    """Enfermedades del gen con el nº de variantes de cada efecto, PARA ESA ENFERMEDAD.
    Primero las que tienen más variantes causales."""
    return conn.execute(
        """SELECT d.id, d.name_en, d.mondo_id,
                  COUNT(CASE WHEN vd.effect = 'causal' THEN 1 END) AS causal,
                  COUNT(CASE WHEN vd.effect = 'risk_factor' THEN 1 END) AS risk_factor,
                  COUNT(CASE WHEN vd.effect = 'protective' THEN 1 END) AS protective,
                  COUNT(*) AS total
           FROM variant_diseases vd JOIN variants v ON v.id = vd.variant_id
           JOIN diseases d ON d.id = vd.disease_id
           WHERE v.gene_id = ?
           GROUP BY d.id
           HAVING causal + risk_factor + protective > 0
           ORDER BY causal DESC, risk_factor + protective DESC, d.name_en
           LIMIT ?""", (gene_id, limit)).fetchall()


def diseases_for_drugs(conn: sqlite3.Connection, gene_id: int, limit: int) -> list[sqlite3.Row]:
    """Las enfermedades que más causa el gen, para buscar sus fármacos. Las que empatan con la
    última también entran: si no, decidiría el orden alfabético, y un cambio de nombre en
    ClinVar dejaba fuera a la anemia falciforme (tarjeta #52)."""
    rows = [row for row in diseases(conn, gene_id, limit=-1) if row["causal"]]
    return [row for row in rows if row["causal"] >= rows[min(limit, len(rows)) - 1]["causal"]]


def disease_by_name(conn: sqlite3.Connection, name: str) -> sqlite3.Row | None:
    """La enfermedad con ese nombre en inglés o, si ClinVar se lo ha cambiado, con el otro."""
    for candidate in [name, *other_names(name)]:
        row = conn.execute("SELECT * FROM diseases WHERE name_en = ? COLLATE NOCASE", (candidate,)).fetchone()
        if row:
            return row
    return None


def find_variants(conn: sqlite3.Connection, gene_id: int, text: str = "",
                  causal_only: bool = False, limit: int = 20) -> list[sqlite3.Row]:
    """Variantes del gen que coinciden con el texto: c.20A>T, p.Glu7Val, Glu7Val, rs334 o HbS.
    Sin texto, las primeras por posición en el gen."""
    text = text.strip()
    where, params = ["v.gene_id = ?"], [gene_id]
    if text:
        if not text.lower().startswith(("c.", "p.", "rs")) and re.match(r"[A-Za-z]{3}\d", text):
            text = "p." + text
        where.append("(v.hgvs_c = ? OR v.hgvs_p = ? COLLATE NOCASE OR v.dbsnp_rs = ? COLLATE NOCASE "
                     "OR v.common_name = ? COLLATE NOCASE OR v.hgvs_c LIKE ?)")
        params += [text, text, text, text, f"{text}%"]
    if causal_only:
        where.append("EXISTS (SELECT 1 FROM variant_diseases vd WHERE vd.variant_id = v.id "
                     "AND vd.effect = 'causal')")
    return conn.execute(
        f"""SELECT v.*, s.accession, s.version FROM variants v
            JOIN sequences s ON s.id = v.sequence_id
            WHERE {' AND '.join(where)}
            ORDER BY CAST(SUBSTR(v.hgvs_c, 3) AS INTEGER), v.hgvs_c LIMIT ?""",
        params + [limit]).fetchall()


def variant_diseases(conn: sqlite3.Connection, variant_id: int) -> list[sqlite3.Row]:
    """Enfermedades de una variante con la clasificación de cada una."""
    return conn.execute(
        """SELECT d.name_en, d.mondo_id, vd.effect, vd.clinical_significance, vd.review_status,
                  vd.rcv_accession
           FROM variant_diseases vd JOIN diseases d ON d.id = vd.disease_id
           WHERE vd.variant_id = ?
           ORDER BY vd.effect IS NULL, vd.effect, d.name_en""", (variant_id,)).fetchall()


def search(conn: sqlite3.Connection, text: str, limit: int = 20) -> list[sqlite3.Row]:
    """Busca genes, enfermedades y fármacos por palabras (sin importar acentos ni mayúsculas).
    'anemia' encuentra 'Sickle cell anemia'; 'hemo' encuentra 'hemoglobin' (prefijo)."""
    words = re.findall(r"\w+", text, flags=re.UNICODE)
    if not words:
        return []
    query = " ".join(f'"{w}"*' for w in words)      # cada palabra como prefijo, todas a la vez
    return conn.execute(
        """SELECT si.kind, si.ref_id,
                  COALESCE(g.symbol || ' · ' || g.name, d.name_en, dr.name) AS label,
                  (SELECT COUNT(*) FROM variant_diseases vd WHERE vd.disease_id = d.id) AS variants
           FROM search_index si
           LEFT JOIN genes g ON si.kind = 'gene' AND g.id = si.ref_id
           LEFT JOIN diseases d ON si.kind = 'disease' AND d.id = si.ref_id
           LEFT JOIN drugs dr ON si.kind = 'drug' AND dr.id = si.ref_id
           WHERE search_index MATCH ?
           ORDER BY CASE si.kind WHEN 'gene' THEN 0 WHEN 'disease' THEN 1 ELSE 2 END, si.rank LIMIT ?""", (query, limit)).fetchall()


def genes_for_disease(conn: sqlite3.Connection, disease_id: int) -> list[sqlite3.Row]:
    """Genes con variantes de esa enfermedad y cuántas causales tiene cada uno."""
    return conn.execute(
        """SELECT g.id, g.symbol, g.name, COUNT(CASE WHEN vd.effect = 'causal' THEN 1 END) AS causal,
                  COUNT(*) AS total
           FROM variant_diseases vd JOIN variants v ON v.id = vd.variant_id
           JOIN genes g ON g.id = v.gene_id
           WHERE vd.disease_id = ? GROUP BY g.id ORDER BY causal DESC""", (disease_id,)).fetchall()


# ---------------------------------------------------------------------- fármacos

def gene_drugs(conn: sqlite3.Connection, gene_id: int) -> list[sqlite3.Row]:
    """Fármacos que actúan sobre la proteína del gen: primero los aprobados."""
    return conn.execute(
        """SELECT dr.*, dt.action, dt.mechanism FROM drug_targets dt
           JOIN drugs dr ON dr.id = dt.drug_id WHERE dt.gene_id = ?
           ORDER BY COALESCE(dr.max_phase, -1) DESC, dr.withdrawn, dr.name""", (gene_id,)).fetchall()


def drug_genes(conn: sqlite3.Connection, drug_id: int) -> list[sqlite3.Row]:
    """Genes guardados sobre cuya proteína actúa el fármaco, con el tipo de acción."""
    return conn.execute(
        """SELECT g.symbol, g.name, dt.action FROM drug_targets dt
           JOIN genes g ON g.id = dt.gene_id WHERE dt.drug_id = ? ORDER BY g.symbol""",
        (drug_id,)).fetchall()


def disease_drugs(conn: sqlite3.Connection, disease_id: int) -> list[sqlite3.Row]:
    """Fármacos indicados para una enfermedad, con la fase PARA ESA enfermedad y su mecanismo
    (la diana puede ser otra proteína: la hidroxiurea y la anemia falciforme)."""
    return conn.execute(
        """SELECT dr.*, dd.max_phase AS phase_for_disease, dd.indication, dd.evidence,
                  (SELECT group_concat(COALESCE(dm.mechanism, dm.target_name), '; ')
                   FROM drug_mechanisms dm WHERE dm.drug_id = dr.id) AS mechanisms
           FROM drug_diseases dd JOIN drugs dr ON dr.id = dd.drug_id
           WHERE dd.disease_id = ?
           ORDER BY dd.max_phase = 4 AND dd.evidence = 'label' DESC, dr.withdrawn,
                    COALESCE(dd.max_phase, -1) DESC, dr.name""", (disease_id,)).fetchall()


def disease_status(conn: sqlite3.Connection, disease_id: int) -> str:
    """En qué punto está el tratamiento de una enfermedad, según los fármacos guardados:

        approved    hay al menos un fármaco aprobado para ELLA (fase 4 según su ficha técnica) y
                    no retirado
        withdrawn   los aprobados para ella se retiraron
        trials      hay fármacos en ensayo clínico para ella (también los de fase 4 que solo
                    vienen de ensayos: aprobados para otra cosa y probados en esta)
        none        no hay ningún fármaco guardado para ella

    Aprobado significa que la TRATA, no que la cure. Solo cuenta lo importado de ChEMBL."""
    rows = conn.execute(
        "SELECT dd.max_phase, dd.evidence, dr.withdrawn FROM drug_diseases dd "
        "JOIN drugs dr ON dr.id = dd.drug_id WHERE dd.disease_id = ?", (disease_id,)).fetchall()
    approved = [r for r in rows if r["max_phase"] == 4 and r["evidence"] == "label"]
    if any(not r["withdrawn"] for r in approved):
        return "approved"
    if approved:
        return "withdrawn"
    if any(r["max_phase"] is not None and r["max_phase"] > 0 for r in rows):
        return "trials"
    return "none"


def find_disease(conn: sqlite3.Connection, text: str) -> list[sqlite3.Row]:
    """Enfermedades por nombre (palabras como prefijo), las que tienen más variantes primero."""
    rows = search(conn, text, limit=50)
    ids = [r["ref_id"] for r in rows if r["kind"] == "disease"]
    if not ids:
        return []
    marks = ",".join("?" * len(ids))
    return conn.execute(
        f"""SELECT d.*, (SELECT COUNT(*) FROM variant_diseases vd WHERE vd.disease_id = d.id) AS variants
            FROM diseases d WHERE d.id IN ({marks}) ORDER BY variants DESC, d.name_en""", ids).fetchall()

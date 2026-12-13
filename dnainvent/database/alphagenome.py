"""Predicciones precalculadas de AlphaGenome Atlas (Google DeepMind) para las variantes del catálogo.

Qué es: AlphaGenome predice cómo afecta una variante a la regulación de los genes (expresión,
splicing, accesibilidad…), también en el ADN que no forma proteínas. El Atlas tiene esas
predicciones ya calculadas para casi todas las variantes humanas de una base.

Licencia (AlphaGenome Services Additional Terms, 6/11/2026):
- Solo uso no comercial; los resultados se pueden publicar con un aviso de que están sujetos a los
  «AlphaGenome Output Terms of Use». Nunca para entrenar modelos parecidos.
- Nunca para decisiones clínicas ni como consejo médico.
- La clave de la API es personal: solo por variable de entorno (ALPHA_GENOME_API_KEY), nunca en
  el código ni en el catálogo.

Cómo se usa: tools/fetch_alphagenome.py, en el ordenador que construye el catálogo. Una consulta por
variante (SNV con posición GRCh38, que viene de ClinVar). De cada puntuador se guarda solo la
puntuación más destacada (mayor cuantil en valor absoluto) y la pista donde sale.
"""

from __future__ import annotations

import sqlite3
from datetime import datetime, timezone
from typing import Callable, Iterable

from . import get_or_create_source

SOURCE = "alphagenome_atlas"
API_KEY_ENV = "ALPHA_GENOME_API_KEY"
NOTICE = ("AlphaGenome Atlas (Google DeepMind). Output subject to the AlphaGenome Output Terms of "
          "Use. For theoretical modelling only, not for clinical use.")
CITATION = ("Cheng et al. 2026, AlphaGenome Atlas: in silico mutagenesis of the entire human genome "
            "improves prioritization and interpretation of non-coding variants. medRxiv. "
            "doi:10.64898/2026.09.16.26363192")


def variants_to_score(conn: sqlite3.Connection, genes: Iterable[str] | None = None,
                      redo: bool = False) -> list[sqlite3.Row]:
    """SNV del catálogo con posición GRCh38 (las demás no se pueden consultar en el Atlas)."""
    sql = ["""SELECT v.id, g.symbol, v.grch38_chr, v.grch38_pos, v.grch38_ref, v.grch38_alt
              FROM variants v JOIN genes g ON g.id = v.gene_id
              WHERE v.grch38_pos IS NOT NULL AND length(v.grch38_ref) = 1
                AND length(v.grch38_alt) = 1"""]
    params: list = []
    genes = [g.strip().upper() for g in genes or [] if g.strip()]
    if genes:
        sql.append(f"AND g.symbol IN ({','.join('?' * len(genes))})")
        params += genes
    if not redo:
        sql.append("AND NOT EXISTS (SELECT 1 FROM variant_ai_scores a WHERE a.variant_id = v.id)")
    sql.append("ORDER BY g.symbol, v.id")
    return conn.execute(" ".join(sql), params).fetchall()


def _column(frame, names: tuple[str, ...]):
    columns = getattr(frame, "columns", [])
    return next((n for n in names if n in columns), None)


def best_cell(data) -> dict | None:
    """De un AnnData del Atlas (.X, .layers['quantiles'], .var, .obs), la celda más destacada."""
    import numpy as np

    raw = np.asarray(data.X, dtype=float)
    if raw.size == 0:
        return None
    raw = raw.reshape(raw.shape[0], -1) if raw.ndim > 1 else raw.reshape(1, -1)
    layers = getattr(data, "layers", {}) or {}
    quant = np.asarray(layers["quantiles"], dtype=float).reshape(raw.shape) if "quantiles" in layers else None
    ranking = np.abs(np.nan_to_num(quant if quant is not None else raw, nan=-1.0))
    row, col = np.unravel_index(int(np.argmax(ranking)), ranking.shape)

    var, obs = getattr(data, "var", None), getattr(data, "obs", None)
    track = ontology = gene = None
    if var is not None and len(var) > col:
        name_col = _column(var, ("name", "track_name", "biosample_name"))
        track = str(var[name_col].iloc[col]) if name_col else str(var.index[col])
        onto_col = _column(var, ("ontology_curie", "ontology_term", "biosample_ontology"))
        ontology = str(var[onto_col].iloc[col]) if onto_col else None
    if obs is not None and len(obs) > row:
        gene_col = _column(obs, ("gene_name", "gene_symbol", "gene_id"))
        gene = str(obs[gene_col].iloc[row]) if gene_col else None
    value = lambda m: None if m is None or np.isnan(m[row, col]) else round(float(m[row, col]), 6)  # noqa: E731
    return {"score": value(raw), "quantile": value(quant), "track": track,
            "ontology_term": ontology, "gene": gene}


def store(conn: sqlite3.Connection, variant_id: int, results: dict, source_id: int,
          now: str | None = None) -> int:
    """Guarda (o sustituye) la celda destacada de cada puntuador. Devuelve cuántos guardó."""
    now = now or datetime.now(timezone.utc).isoformat(timespec="seconds")
    saved = 0
    for scorer, data in results.items():
        cell = best_cell(data)
        if cell is None:
            continue
        conn.execute(
            """INSERT OR REPLACE INTO variant_ai_scores
               (variant_id, scorer, score, quantile, track, ontology_term, gene, source_id, fetched_at)
               VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)""",
            (variant_id, str(scorer), cell["score"], cell["quantile"], cell["track"],
             cell["ontology_term"], cell["gene"], source_id, now))
        saved += 1
    return saved


def fetch(conn: sqlite3.Connection, client, make_variant: Callable, scorers: list[str] | None = None,
          genes: Iterable[str] | None = None, redo: bool = False,
          progress: Callable[[int, int, str], None] = lambda i, n, s: None) -> dict:
    """Consulta el Atlas para cada variante pendiente y lo guarda. Sigue si una variante falla."""
    if not scorers:
        scorers = list(client.scorer_metadata())
    source_id = get_or_create_source(conn, SOURCE)
    rows = variants_to_score(conn, genes, redo)
    done = failed = 0
    for i, r in enumerate(rows, 1):
        progress(i, len(rows), r["symbol"])
        variant = make_variant(f"chr{r['grch38_chr']}", r["grch38_pos"], r["grch38_ref"], r["grch38_alt"])
        try:
            results = client.query_variant(variant, requested_scorers=scorers)
        except Exception:                     # una variante sin datos no para todo el catálogo
            failed += 1
            continue
        with conn:
            store(conn, r["id"], results, source_id)
        done += 1
    return {"variants": len(rows), "done": done, "failed": failed, "scorers": scorers}

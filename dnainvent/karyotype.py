"""El cariotipo humano: los 24 cromosomas distintos, sus 7 grupos (A-G) y sus bandas.

Los grupos son los de la clasificación de Denver: por tamaño y por la posición del centrómero.
Las bandas no son un dibujo inventado: son las de UCSC (cytoBandIdeo, GRCh38), con su posición
en el genoma y lo oscuras que salen con la tinción de Giemsa (data/cytobands.json).

    overview(conn)          los grupos con sus cromosomas y los genes del catálogo en cada uno
    band_at("17", 7668421)  -> "p13.1"

Como el resto del núcleo, no imprime nada: devuelve datos.
"""

import json
from functools import lru_cache
from pathlib import Path

GROUPS = {"A": ("1", "2", "3"), "B": ("4", "5"), "C": ("6", "7", "8", "9", "10", "11", "12", "X"),
          "D": ("13", "14", "15"), "E": ("16", "17", "18"), "F": ("19", "20"), "G": ("21", "22", "Y")}
CHROMOSOMES = tuple(str(n) for n in range(1, 23)) + ("X", "Y")
METACENTRIC = frozenset({"1", "3", "16", "19", "20"})
ACROCENTRIC = frozenset({"13", "14", "15", "21", "22", "Y"})
WITH_NOTE = frozenset({"9", "21", "22", "X", "Y"})      # tienen texto propio (karyotype.notes)


@lru_cache(maxsize=1)
def _bands() -> dict[str, list]:
    path = Path(__file__).parent / "data" / "cytobands.json"
    return json.loads(path.read_text(encoding="utf-8"))


def bands(chromosome: str) -> list[dict]:
    return [{"start": s, "end": e, "name": n, "stain": g} for s, e, n, g in _bands()[chromosome]]


def length(chromosome: str) -> int:
    return _bands()[chromosome][-1][1]


def centromere(chromosome: str) -> int:
    """Donde se tocan las dos mitades del centrómero (la «cintura»)."""
    return next(e for _, e, n, g in _bands()[chromosome] if g == "acen" and n.startswith("p"))


def group_of(chromosome: str) -> str:
    return next(g for g, members in GROUPS.items() if chromosome in members)


def shape(chromosome: str) -> str:
    if chromosome in METACENTRIC:
        return "metacentric"
    return "acrocentric" if chromosome in ACROCENTRIC else "submetacentric"


def band_at(chromosome: str, position: int | None) -> str | None:
    if position is None or chromosome not in CHROMOSOMES:
        return None
    return next((n for s, e, n, _ in _bands()[chromosome] if s < position <= e), None)


def genes_by_chromosome(conn) -> dict[str, list[dict]]:
    """Los genes humanos guardados, en el orden en que están en cada cromosoma."""
    out: dict[str, list[dict]] = {}
    rows = conn.execute("SELECT id, symbol, name, chromosome, start_pos, end_pos FROM genes "
                        "WHERE taxon_id = 9606 ORDER BY start_pos, symbol")
    for row in rows:
        gene_id, symbol, name, chromosome, start, end = tuple(row)
        if chromosome not in CHROMOSOMES:
            continue
        band = band_at(chromosome, start)
        out.setdefault(chromosome, []).append(
            {"id": gene_id, "symbol": symbol, "name": name, "start": start, "end": end,
             "band": chromosome + band if band else None})
    return out


def overview(conn=None) -> list[dict]:
    """Sin catálogo (conn=None), el cariotipo sale igual, pero sin genes."""
    genes = genes_by_chromosome(conn) if conn is not None else {}
    return [{"group": group, "chromosomes": [
        {"name": c, "length": length(c), "centromere": centromere(c), "shape": shape(c),
         "has_note": c in WITH_NOTE, "bands": bands(c), "genes": genes.get(c, [])}
        for c in members]} for group, members in GROUPS.items()]

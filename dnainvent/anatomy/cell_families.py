"""Las 10 familias de células con ficha: qué son, qué hacen y dónde están (tarjeta #68).

    family_of("CL:0000092")     -> "bone" (el osteoclasto), o None si no tiene ficha
    family("bone", "es")        la ficha: name, what, does, where, fact y types
    families("es")              las diez, en orden

Qué célula va en cada familia sale del árbol «es un» de la Cell Ontology (CC BY 4.0); lo calcula
tools/build_cell_families.py y queda en cell_families.json. Los textos son propios
(texts/families_{es,ca,en}.json). Es divulgación: nada de diagnósticos ni de tratamientos.
"""

import json
from functools import lru_cache
from pathlib import Path

FAMILIES = ("stem", "bone", "blood", "muscle", "fat", "skin", "nerve", "endothelial", "sex", "pancreas")
LANGUAGES = ("es", "ca", "en")
_HERE = Path(__file__).parent


@lru_cache(maxsize=1)
def members() -> dict[str, str]:
    """{CL: familia} de las células que salen en «Cuerpo humano»."""
    return json.loads((_HERE / "cell_families.json").read_text(encoding="utf-8"))


@lru_cache(maxsize=None)
def _texts(language: str) -> dict:
    language = language if language in LANGUAGES else "es"
    return json.loads((_HERE / "texts" / f"families_{language}.json").read_text(encoding="utf-8"))


def family_of(cl: str) -> str | None:
    return members().get(cl)


def family(key: str, language: str) -> dict | None:
    if key not in FAMILIES:
        return None
    return {"key": key, **_texts(language)[key]}


def families(language: str) -> list[dict]:
    return [family(key, language) for key in FAMILIES]

"""Las 11 familias de células con ficha: qué son, qué hacen y dónde están (tarjeta #68).

    family_of("CL:0000092")     -> "bone" (el osteoclasto)
    family_of("CL:0000182")     -> "other" (el hepatocito: no encaja en las otras diez)
    family("bone", "es")        la ficha: name, what, does, where, fact y types
    families("es")              las once, en orden
    places(conn, "blood", "bodyparts3d", "es")   «Ver en el cuerpo»: sus sitios principales y sus piezas

Qué célula va en cada familia sale del árbol «es un» de la Cell Ontology (CC BY 4.0); lo calcula
tools/build_cell_families.py y queda en cell_families.json. Los textos son propios
(texts/families_{es,ca,en}.json). Es divulgación: nada de diagnósticos ni de tratamientos.
"""

import json
from functools import lru_cache
from pathlib import Path

from . import names

FAMILIES = ("stem", "bone", "blood", "muscle", "fat", "skin", "nerve", "endothelial", "sex", "pancreas", "other")
LANGUAGES = ("es", "ca", "en")
_HERE = Path(__file__).parent

# «Ver en el cuerpo»: los sitios principales de cada familia, elegidos a mano, en el cuerpo donde
# mejor se ven. No son todos: con las tablas enteras, los vasos o el músculo encenderían más de
# medio cuerpo. La médula ósea no tiene pieza propia: se iluminan los huesos donde más hay en un
# adulto (MARROW). La grasa y los ovarios solo están en los cuerpos del HRA.
_MARROW_BONES = ("FMA16585", "FMA7485", "FMA9914")                # coxal, esternón y vértebras
PLACES = {
    "stem": {"bodyparts3d": (*_MARROW_BONES, "FMA7200")},         # y el intestino delgado
    "bone": {"bodyparts3d": ("FMA5018", "FMA7485")},              # «hueso» no incluye el esternón
    "blood": {"bodyparts3d": (*_MARROW_BONES, "FMA7196")},        # y el bazo
    # la capa entera (FMA5022, «músculo», deja fuera los que van por cabezas: bíceps, cuádriceps…) y el corazón
    "muscle": {"bodyparts3d": ("system:muscular", "FMA7088")},
    "fat": {"hra-female": ("UBERON:0014455", "HRA:VH_F_visceral_adipose", "FMA14650")},
    "skin": {"bodyparts3d": ("FMA7163", "FMA71012")},             # piel y pelo
    # encéfalo, médula espinal, nervios y retina
    "nerve": {"bodyparts3d": ("FMA50801", "FMA7647", "FMA65132", "FMA58604")},
    # aorta, venas cavas, tronco pulmonar y coronarias
    "endothelial": {"bodyparts3d": ("FMA3734", "FMA4720", "FMA10951", "FMA8612", "FMA49893")},
    "sex": {"hra-female": ("HRA:VH_F_ovary",), "bodyparts3d": ("FMA7210",)},
    "pancreas": {"bodyparts3d": ("FMA7198",)},
    # hígado, riñones, pulmones, intestinos, encéfalo y cartílagos
    "other": {"bodyparts3d": ("FMA7197", "FMA7203", "FMA7309", "FMA7310", "FMA7200", "FMA7201",
                              "FMA50801", "FMA55107")},
}
MARROW = ("stem", "blood")              # las que llevan el aviso de la médula ósea
NO_SKELETON = ("nerve", "other")        # sin el esqueleto de fondo: el cráneo taparía el encéfalo


@lru_cache(maxsize=1)
def members() -> dict[str, str]:
    """{CL: familia} de las células de «Cuerpo humano» que encajan en una de las diez primeras."""
    return json.loads((_HERE / "cell_families.json").read_text(encoding="utf-8"))


@lru_cache(maxsize=None)
def _texts(language: str) -> dict:
    language = language if language in LANGUAGES else "es"
    return json.loads((_HERE / "texts" / f"families_{language}.json").read_text(encoding="utf-8"))


def family_of(cl: str) -> str:
    return members().get(cl, "other")


def family(key: str, language: str) -> dict | None:
    if key not in FAMILIES:
        return None
    return {"key": key, **_texts(language)[key], "bodies": list(PLACES[key])}


def families(language: str) -> list[dict]:
    return [family(key, language) for key in FAMILIES]


def places(conn, key: str, body: str, language: str) -> dict | None:
    """Los sitios principales de una familia en un cuerpo (conn es el suyo) y todas sus piezas 3D,
    sin repetir. None si esa familia no tiene sitios en ese cuerpo. Una capa entera («system:…») va
    con fma None: su nombre es el de la capa (place_name)."""
    chosen = PLACES.get(key, {}).get(body)
    if not chosen:
        return None
    found, pieces = [], {}
    for ident in chosen:
        if ident.startswith("system:"):
            system = ident.partition(":")[2]
            ids = [r[0] for r in conn.execute("SELECT id FROM pieces WHERE system = ? ORDER BY id", (system,))]
            if ids:
                found.append({"fma": None, "name": system, "label": None, "system": system, "pieces": len(ids)})
                pieces.update(dict.fromkeys(ids))
            continue
        row = conn.execute("SELECT name, system FROM concepts WHERE fma = ?", (ident,)).fetchone()
        ids = [r[0] for r in conn.execute("SELECT piece FROM concept_pieces WHERE fma = ? ORDER BY piece", (ident,))]
        if row is None or not ids:
            continue
        found.append({"fma": ident, "name": names.english(row[0]), "label": names.concept(ident, language),
                      "system": row[1], "pieces": len(ids)})
        pieces.update(dict.fromkeys(ids))
    return {"family": key, "body": body, "places": found, "piece_ids": list(pieces), "marrow": key in MARROW,
            "context": [] if key in NO_SKELETON else ["skeletal"]}


def place_name(place: dict, tr) -> str:
    """El nombre de un sitio de places() en el idioma de tr (i18n)."""
    if place["fma"] is None:
        return tr(f"anatomy.systems.{place['system']}")
    return place["label"] or place["name"]

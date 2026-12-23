"""«Qué le pasa a una célula» (tarjeta #77): ejemplos precalculados con CellGemma.

Lo que hay aquí no se calcula: son respuestas de un modelo de inteligencia artificial
(`google/cellgemma-e4b`, Google DeepMind, Apache 2.0) guardadas en `data/cellgemma.json`. A una
línea celular de laboratorio se le apaga un gen con CRISPRi o se le da un fármaco, y el modelo
predice qué genes suben y qué genes bajan. **No es un resultado de laboratorio ni consejo
médico**: por eso el aviso del JSON (`notice()`) va siempre a la vista, no escondido.

    examples()                  los ejemplos, en el orden del JSON
    example("tp53-crispri-k562") uno solo (None si la clave no existe)
    notice("ca")                 el aviso, en el idioma que toque
    credits()                    el modelo y los conjuntos de datos de los que sale
    catalog_genes(example)       sus genes que tienen ficha en el catálogo (para enlazarlos)

El número de ejemplos lo manda el JSON: ni la consola ni la web lo saben. Cuando se recalcule uno
que salió mal, o se añada otro, basta con tocar `data/cellgemma.json`.

Los títulos y el aviso vienen traducidos en el propio JSON (es/ca/en), porque los escribió quien
hizo el precálculo; el resto de frases («genes que suben», «línea celular»...) están en i18n
(`cell_perturbations.*`), como en cell_chemistry.py.
"""

import json
from functools import lru_cache
from pathlib import Path

_HERE = Path(__file__).parent
DATA_FILE = _HERE / "data" / "cellgemma.json"

# Las dos clases de perturbación que trae el precálculo: apagar un gen con CRISPRi, o un fármaco
# a una dosis. El JSON las llama así ("tipo"). Si algún día llega otra, se enseña con el texto
# general (OTHER_KIND), nunca con la clave interna en pantalla.
KINDS = ("crispri", "farmaco")
OTHER_KIND = "other"
LANGUAGES = ("es", "ca", "en")
FALLBACK_LANGUAGE = "en"


@lru_cache(maxsize=1)
def data() -> dict:
    """El JSON entero, tal cual: version, modelo, fecha, aviso, creditos y ejemplos."""
    return json.loads(DATA_FILE.read_text(encoding="utf-8"))


def examples() -> list[dict]:
    """Los ejemplos, en el orden del fichero (hoy cuatro; con el ABL1 repetido, cinco)."""
    return list(data()["ejemplos"])


def example(key: str) -> dict | None:
    """Un ejemplo por su clave ('imatinib-a549'); None si no está."""
    return next((item for item in data()["ejemplos"] if item["id"] == key), None)


def _in_language(texts: dict, language: str) -> str:
    """El texto en el idioma pedido; si ese idioma no está en el JSON, el inglés."""
    return texts.get(language) or texts[FALLBACK_LANGUAGE]


def notice(language: str) -> str:
    """El aviso que tiene que estar siempre a la vista: es una simulación de un modelo de IA."""
    return _in_language(data()["aviso"], language)


def title(item: dict, language: str) -> str:
    """El título del ejemplo ('Apagar TP53 con CRISPRi')."""
    return _in_language(item["titulo"], language)


def credits() -> list[str]:
    """El modelo y los conjuntos de datos de los que sale la predicción."""
    return list(data()["creditos"])


def model() -> str:
    return data()["modelo"]


def computed_on() -> str:
    """La fecha del precálculo (AAAA-MM-DD): si un día se repite, que se vea."""
    return data()["fecha"]


def version() -> int:
    return data()["version"]


def kind(item: dict) -> str:
    """'crispri', 'farmaco' o 'other' si un precálculo nuevo trae una clase que no conocemos.

    Así la pantalla siempre tiene un texto que enseñar y nunca sale la clave del JSON.
    """
    return item["tipo"] if item["tipo"] in KINDS else OTHER_KIND


def dose(item: dict) -> str | None:
    """La dosis tal como se escribe ('1 µM'), o None si la perturbación no lleva dosis.

    El cuaderno de Colab la guarda en ASCII («1 uM») porque sale del nombre del conjunto de
    datos; en pantalla se enseña con la micra de verdad.
    """
    value = item.get("dosis")
    return value.replace("uM", "µM") if value else None


def catalog_genes(item: dict) -> list[str]:
    """Los genes del ejemplo que tienen ficha en el catálogo de DNAinvent, para poder enlazarlos.

    Lo decide el JSON (`genes_catalogo`), pero se comprueba contra la lista del catálogo: así un
    precálculo nuevo no puede dejar un enlace a una ficha que no existe.
    """
    from .database.catalog import CATALOG_GENES
    return [gene for gene in item.get("genes_catalogo", []) if gene in CATALOG_GENES]

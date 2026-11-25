"""«Cuerpo humano»: el cuerpo de referencia en 3D, pieza a pieza, con las células de cada parte y
los genes que las marcan.

    from dnainvent import anatomy
    conn = anatomy.open_anatomy()            # ~/.dnainvent/anatomy/anatomy.db, solo lectura
    anatomy.meshes_dir()                     # ~/.dnainvent/anatomy/meshes/<sistema>.dnab

Cuerpos:  tres, con el mismo visor y las mismas fichas (BODIES):
          «bodyparts3d»  hombre completo (BodyParts3D 4.0, CC BY 4.0), en ~/.dnainvent/anatomy
          «hra-male», «hra-female»  hombre y mujer del Human Reference Atlas (hra.py, CC BY 4.0),
          en ~/.dnainvent/anatomy/hra-male y …/hra-female
Piezas:   bodyparts3d.py (BodyParts3D 4.0, CC BY 4.0) y hra.py (HRA, GLB)
Sistemas: systems.py (capas del visor)
Células:  cells.py (tablas ASCT+B del Human Reference Atlas, CC BY 4.0) y tissues.py (tejido
          general escrito a mano)
Mallas:   meshes.py (formato DNAB, el mismo para la consola y la web)
Se construye con tools/build_anatomy.py (build.py). Es divulgación sobre un cuerpo de
referencia (hombre o mujer adultos): no sirve para diagnosticar.
"""

import os
import sqlite3
from pathlib import Path

FORMAT_VERSION = 2          # 2: concept_pieces (19-11-2026); meta «body» desde el 25-11-2026


BODIES = ("bodyparts3d", "hra-male", "hra-female")
DEFAULT_BODY = "bodyparts3d"


def body_of(body: str | None) -> str:
    return body if body in BODIES else DEFAULT_BODY


def base_dir() -> Path:
    """DNAINVENT_ANATOMY o ~/.dnainvent/anatomy (la del cuerpo de siempre)."""
    return Path(os.environ.get("DNAINVENT_ANATOMY") or Path.home() / ".dnainvent" / "anatomy")


def anatomy_dir(body: str | None = None) -> Path:
    """La carpeta de un cuerpo: la de siempre para BodyParts3D, una subcarpeta para los del HRA."""
    body = body_of(body)
    return base_dir() if body == DEFAULT_BODY else base_dir() / body


def meshes_dir(body: str | None = None) -> Path:
    return anatomy_dir(body) / "meshes"


def database_file(body: str | None = None) -> Path:
    return anatomy_dir(body) / "anatomy.db"


def selection_file() -> Path:
    """Lo último que se ha elegido en el visor 3D de escritorio (la consola lo lee): pieza,
    concepto y cuerpo."""
    return base_dir() / "selection.json"


def available_bodies() -> list[str]:
    """Los cuerpos ya preparados (con su anatomy.db)."""
    return [b for b in BODIES if database_file(b).is_file()]


class AnatomyMissing(Exception):
    """Todavía no se ha construido (tools/build_anatomy)."""


def open_anatomy(folder=None, body: str | None = None) -> sqlite3.Connection:
    path = Path(folder or anatomy_dir(body)) / "anatomy.db"
    if not path.is_file():
        raise AnatomyMissing(str(path))
    conn = sqlite3.connect(f"file:{path.as_posix()}?mode=ro", uri=True, check_same_thread=False)
    conn.row_factory = sqlite3.Row
    version = conn.execute("SELECT value FROM meta WHERE key = 'format'").fetchone()
    if not version or int(version[0]) != FORMAT_VERSION:
        conn.close()
        raise AnatomyMissing(str(path))
    return conn

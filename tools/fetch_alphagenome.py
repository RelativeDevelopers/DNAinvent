"""Añade al catálogo las predicciones precalculadas de AlphaGenome Atlas (fase 1, tarjeta #52).

    python tools/fetch_alphagenome.py --puntuadores            # qué puntuadores tiene el Atlas
    python tools/fetch_alphagenome.py --confirmo-licencia      # todas las variantes pendientes
    python tools/fetch_alphagenome.py --confirmo-licencia --genes HBB,CFTR --puntuadores-usar A,B

Antes:
- `pip install alphagenome` en el entorno del catálogo.
- Clave gratuita en https://alphagenome.google/api, en la variable ALPHA_GENOME_API_KEY (con
  Shadows: shadows run ALPHA_GENOME_API_KEY=relativedevelopers/alphagenome -- python ...).
  Nunca la escribas en este archivo ni en el catálogo.
- --confirmo-licencia: aceptas los términos de AlphaGenome (uso no comercial, nunca clínico, con
  la cita de Cheng et al. 2026). DeepMind no da confirmaciones por escrito: la decisión es del
  responsable del proyecto. Sin esa marca, el script no guarda nada.

El catálogo tiene que tener la posición GRCh38 de las variantes: vuelve a pasar el paso de
variantes de tools/build_catalog.py (--redo) si es de antes de la versión 6 del esquema.
"""

import argparse
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from dnainvent.database import open_database  # noqa: E402
from dnainvent.database import alphagenome  # noqa: E402
from dnainvent.database.catalog import catalog_path  # noqa: E402


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=None, help="catálogo (por defecto el de ~/.dnainvent)")
    ap.add_argument("--genes", default="", help="solo estos genes, separados por comas")
    ap.add_argument("--puntuadores", action="store_true", help="lista los puntuadores y sale")
    ap.add_argument("--puntuadores-usar", default="", help="solo estos puntuadores (por defecto, todos)")
    ap.add_argument("--redo", action="store_true", help="volver a consultar las ya puntuadas")
    ap.add_argument("--confirmo-licencia", action="store_true",
                    help="aceptas los términos de AlphaGenome (uso no comercial, nunca clínico)")
    a = ap.parse_args(argv)

    key = os.environ.get(alphagenome.API_KEY_ENV)
    if not key:
        print(f"Falta la clave: pon {alphagenome.API_KEY_ENV} (con shadows run). Nunca en el código.")
        return 2
    try:
        from alphagenome.atlas import atlas
        from alphagenome.data import genome
    except ImportError:
        print("Falta el paquete: pip install alphagenome")
        return 2
    client = atlas.create(key)

    if a.puntuadores:
        for name, meta in client.scorer_metadata().items():
            print(f"{name}\t{'con signo' if getattr(meta, 'is_signed', False) else 'sin signo'}")
        return 0
    if not a.confirmo_licencia:
        print("No guardo nada sin --confirmo-licencia (acepta los términos de AlphaGenome, tarjeta #52).")
        return 1

    conn = open_database(a.out or catalog_path())
    progreso = lambda i, n, gen: print(f"\r  {i}/{n} {gen}   ", end="", flush=True)  # noqa: E731
    r = alphagenome.fetch(conn, client, genome.Variant,
                          scorers=[s for s in a.puntuadores_usar.split(",") if s.strip()] or None,
                          genes=a.genes.split(",") if a.genes else None, redo=a.redo, progress=progreso)
    conn.close()
    print(f"\nListo: {r['done']} de {r['variants']} variantes ({r['failed']} sin datos) "
          f"con {len(r['scorers'])} puntuadores.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

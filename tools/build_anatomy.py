"""Construye «Cuerpo humano»: los cuerpos 3D pieza a pieza, con sus células y sus genes.

    python tools/build_anatomy.py                      # los tres cuerpos -> ~/.dnainvent/anatomy/
    python tools/build_anatomy.py --body bodyparts3d   # solo el hombre completo (BodyParts3D)
    python tools/build_anatomy.py --body hra-female    # solo la mujer del HRA (o hra-male)
    python tools/build_anatomy.py --bodyparts3d C:/ruta/bodyparts3d --hra C:/ruta/hra
    python tools/build_anatomy.py --ratio 0.5          # más detalle (archivos más grandes)

Dónde queda: el hombre de BodyParts3D en ~/.dnainvent/anatomy (como siempre) y los del HRA en
~/.dnainvent/anatomy/hra-male y …/hra-female (ver dnainvent/anatomy/__init__.py).

Necesita:
  * BodyParts3D 4.0 (https://dbarchive.biosciencedbc.jp/data/bodyparts3d/LATEST/): los 6 archivos
    isa_/partof_*.txt y isa_BP3D_4.0_obj_99.zip, sin descomprimir. Por defecto, en
    ../datos/bodyparts3d (al lado de la carpeta del programa).
  * Los cuerpos del Human Reference Atlas (https://humanatlas.io/3d-reference-library, «Body,
    Female» y «Body, Male», v1.10): 3d-vh-f-united.glb y 3d-vh-m-united.glb. Por defecto, en
    ../datos/hra.
  * Conexión, la primera vez: las tablas ASCT+B v2.5, los crosswalks del HRA y Uberon se
    descargan de GitHub y se guardan en ~/.dnainvent/cache/anatomy/.
  * pip install numpy fast-simplification   (para reducir los triángulos)
"""

import argparse
import sys
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from dnainvent.anatomy import BODIES, anatomy_dir  # noqa: E402
from dnainvent.anatomy import bodyparts3d, hra  # noqa: E402
from dnainvent.anatomy.build import DEFAULT_RATIO, HRA_RATIO, build_anatomy  # noqa: E402
from dnainvent.anatomy.cells import (ASCTB_CITATION, ASCTB_ORGANS, ASCTB_RELEASE, UBERON_URL,  # noqa: E402
                                     asctb_url, read_asctb, read_uberon_fma)

CACHE = Path.home() / ".dnainvent" / "cache" / "anatomy"
AGENT = "DNAinvent (Relative Developers; https://github.com/RelativeDevelopers/DNAinvent)"


def download(url: str, target: Path) -> Path:
    """Descarga una vez y guarda; las siguientes veces usa la copia."""
    if target.is_file() and target.stat().st_size > 0:
        return target
    target.parent.mkdir(parents=True, exist_ok=True)
    print(f"  descargando {url.rsplit('/', 1)[-1]}...", flush=True)
    request = urllib.request.Request(url, headers={"User-Agent": AGENT})
    with urllib.request.urlopen(request, timeout=120) as response:
        data = response.read()
    partial = target.with_suffix(target.suffix + ".part")
    partial.write_bytes(data)
    partial.replace(target)
    time.sleep(0.3)                    # sin prisas: son pocos archivos
    return target


def main() -> int:
    parser = argparse.ArgumentParser(description="Construye «Cuerpo humano» (anatomía 3D, células y genes).")
    parser.add_argument("--body", choices=BODIES + ("all",), default="all",
                        help="qué cuerpo construir (por defecto, los tres)")
    parser.add_argument("--bodyparts3d", default=str(ROOT.parent / "datos" / "bodyparts3d"),
                        help="carpeta con los archivos de BodyParts3D 4.0")
    parser.add_argument("--hra", default=str(ROOT.parent / "datos" / "hra"),
                        help="carpeta con 3d-vh-f-united.glb y 3d-vh-m-united.glb (Human Reference Atlas)")
    parser.add_argument("--out", default=None,
                        help="carpeta de salida (por defecto ~/.dnainvent/anatomy y sus subcarpetas)")
    parser.add_argument("--ratio", type=float, default=None,
                        help=f"parte de los triángulos que se conserva (por defecto {DEFAULT_RATIO} en "
                             f"BodyParts3D y {HRA_RATIO} en el HRA, que trae mallas mucho más finas)")
    args = parser.parse_args()
    bodies = BODIES if args.body == "all" else (args.body,)

    try:
        import fast_simplification  # noqa: F401
    except ImportError:
        print("Falta fast-simplification: pip install fast-simplification")
        return 1

    # que falte un archivo se dice antes de descargar nada
    for body in bodies:
        if body == "bodyparts3d":
            missing = [n for n in bodyparts3d.TABLES + (bodyparts3d.MESH_ZIP,)
                       if not (Path(args.bodyparts3d) / n).is_file()]
            if missing:
                print(f"Faltan archivos de BodyParts3D en {args.bodyparts3d}: {', '.join(missing)}")
                return 1
        else:
            glb = Path(args.hra) / hra.GLB_FILES[body.split("-")[1]]
            if not glb.is_file():
                print(f"Falta {glb}. Descárgalo de {hra.GLB_URL} («Body, {body.split('-')[1].capitalize()}», "
                      f"{hra.VERSION}).")
                return 1

    print(f"Tablas de células y genes (Human Reference Atlas {ASCTB_RELEASE}) y Uberon:")
    cache = CACHE / f"asctb-{ASCTB_RELEASE}"
    rows = []
    for organ in ASCTB_ORGANS:
        path = download(asctb_url(organ), cache / f"{organ}.csv")
        rows += read_asctb(path, organ)
    uberon = read_uberon_fma(download(UBERON_URL, CACHE / "uberon-edit.obo"))
    print(f"  {len(rows)} filas de {len(ASCTB_ORGANS)} tablas · {len(uberon)} equivalencias FMA–Uberon")

    def progress(key, data):
        if key == "anatomy.build.meshes":
            end = "\n" if data["done"] == data["total"] else ""
            print(f"\r  mallas: {data['done']}/{data['total']}", end=end, flush=True)

    for body in bodies:
        out = Path(args.out) / ("" if body == "bodyparts3d" else body) if args.out else anatomy_dir(body)
        print(f"\nCuerpo «{body}» -> {out}")
        if body == "bodyparts3d":
            bp = bodyparts3d.BodyParts3D(args.bodyparts3d)
            print(f"  BodyParts3D: {len(bp.elements)} piezas.")
            report = build_anatomy(bp, rows, uberon, out, ratio=args.ratio or DEFAULT_RATIO, progress=progress)
            credit = bodyparts3d.ATTRIBUTION
        else:
            sex = body.split("-")[1]
            crosswalk = download(hra.CROSSWALK_URL.format(sex=sex), CACHE / f"crosswalk-{sex}-{hra.VERSION}.csv")
            bp = hra.HRABody(Path(args.hra) / hra.GLB_FILES[sex], crosswalk, uberon, sex)
            print(f"  Human Reference Atlas: {len(bp.elements)} piezas.")
            credit = hra.ATTRIBUTION.format(sex=sex.capitalize())
            report = build_anatomy(bp, rows, uberon, out, ratio=args.ratio or HRA_RATIO, progress=progress,
                                   body=body, classify_fn=hra.classifier(bp),
                                   source={"hra": credit, "hra_license": hra.LICENSE_URL, "hra_url": hra.LIBRARY_URL})
        triangles = f"{report.triangles:,}".replace(",", ".")
        print(f"  Terminado en {report.seconds:.0f} s: {report.pieces} piezas, {triangles} triángulos, "
              f"{report.bytes / 1e6:.1f} MB.")
        for key, info in report.systems.items():
            print(f"    {key:<13} {info['pieces']:>5} piezas  {info['bytes'] / 1e6:6.2f} MB")
        print(f"  Células: {report.with_cells} piezas con las suyas (o las del órgano del que forman parte), "
              f"{report.with_tissue} con las del tejido general, {report.without} sin datos.")
        print(f"  Datos: {credit} · {ASCTB_CITATION} · Uberon (CC BY 3.0) · Cell Ontology (CC BY 4.0).")
    return 0


if __name__ == "__main__":
    sys.exit(main())

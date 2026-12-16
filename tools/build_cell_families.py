"""Reparte las células de «Cuerpo humano» en familias con ficha (tarjeta #68). Las que no salen en
el resultado van a la undécima, «Otras células» (cell_families.family_of).

    python tools/build_cell_families.py cl-basic.obo

Usa el árbol «es un» de la Cell Ontology (CC BY 4.0, https://purl.obolibrary.org/obo/cl/cl-basic.obo)
y las células de los cuerpos que haya en ~/.dnainvent/anatomy. Escribe
dnainvent/anatomy/cell_families.json ({CL: familia}), que va en el repositorio: así la app y la web
no necesitan la ontología. Hay que repetirlo si cambian las tablas ASCT+B.
"""

import json
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from dnainvent import anatomy  # noqa: E402

# Por orden: si una célula cae en dos familias, manda la primera (el osteoclasto desciende de los
# glóbulos blancos, pero su sitio es el hueso).
ROOTS = [
    ("bone", ["CL:0001035", "CL:0000062", "CL:0000137", "CL:0000092"]),     # la genérica y sus tres tipos
    ("pancreas", ["CL:1001599", "CL:0002064", "CL:0008024", "CL:0000169", "CL:0000171", "CL:0000173"]),
    ("stem", ["CL:0000034", "CL:0000594", "CL:0002196"]),                   # con la satélite del músculo y la oval
    ("blood", ["CL:0000232", "CL:0000764", "CL:0000738", "CL:0000233"]),
    ("muscle", ["CL:0000187", "CL:0000188"]),
    ("fat", ["CL:0000136"]),
    ("skin", ["CL:0000312", "CL:0000148", "CL:0002153"]),                   # el corneocito: queratinocito ya muerto
    ("nerve", ["CL:0000540"]),
    ("endothelial", ["CL:0000115"]),
    ("sex", ["CL:0000586"]),
]
# Están en esas ramas del árbol, pero el texto de la familia no las describe: van a «Otras células».
EXCLUDED = {
    "CL:0000165",   # neuroendocrinas: fabrican hormonas, no son neuronas como las de la ficha
    "CL:0000164",   # enteroendocrinas
    "CL:0000132",   # endotelio de la córnea: no tapiza vasos
    "CL:1000308", "CL:1000708",   # adventicia del uréter
    "CL:0000442",   # dendrítica folicular: no es un glóbulo blanco
    "CL:0000648",   # granular del riñón: fabrica renina
}


def read_parents(path) -> dict[str, set]:
    parents, current = defaultdict(set), None
    for line in open(path, encoding="utf-8"):
        line = line.rstrip("\n")
        if line.startswith("["):
            current = None
        elif line.startswith("id: "):
            current = line[4:]
        elif current and line.startswith("is_a: "):
            parents[current].add(line[6:].split(" ")[0])
    return parents


def ancestors(cl: str, parents) -> set:
    """La célula y todo lo que «es»."""
    seen, todo = set(), [cl]
    while todo:
        item = todo.pop()
        if item not in seen:
            seen.add(item)
            todo += parents.get(item, ())
    return seen


def family(cl: str, parents) -> str | None:
    up = ancestors(cl, parents)
    for key, roots in ROOTS:
        if up & set(roots):
            return None if key != "pancreas" and up & EXCLUDED else key
    return None


def main(argv=None) -> int:
    args = sys.argv[1:] if argv is None else argv
    if len(args) != 1:
        print(__doc__)
        return 2
    parents = read_parents(args[0])
    cells = set()
    for body in anatomy.available_bodies():
        cells |= {r[0] for r in anatomy.open_anatomy(body=body).execute("SELECT cl FROM cell_types")}
    found = {cl: key for cl in sorted(cells) if (key := family(cl, parents))}
    out = Path(anatomy.__file__).parent / "cell_families.json"
    out.write_text(json.dumps(found, indent=0) + "\n", encoding="utf-8")
    print(f"{len(found)} de {len(cells)} células con familia -> {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

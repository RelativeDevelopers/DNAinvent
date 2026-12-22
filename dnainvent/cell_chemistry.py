"""«Química de la célula», parte 1: las piezas (tarjeta #69).

Las cuatro familias de moléculas con las que está hecha una célula —glúcidos, lípidos, proteínas
y ácidos nucleicos—, cada una con un ejemplo que se puede ver en 3D:

    families()                  las cuatro, en orden, con sus moléculas y sus fuentes
    family("lipids")            una sola (None si la clave no existe)
    molecule("glucose")         átomos, enlaces y elementos, listos para dibujar

Los textos van en i18n (cell_chemistry.*), como en cancer_cells.py: aquí solo están el orden, qué
molécula ilustra cada familia y de dónde sale cada dato.

De dónde salen las moléculas:
  - glucosa, colesterol y grupo hemo: el Chemical Component Dictionary del wwPDB (CC0), con sus
    coordenadas «ideales» y todos sus hidrógenos (scene/templates/compounds.json);
  - hemoglobina: la cadena alfa de la entrada 2HHB del PDB (data/hemoglobin_2hhb_a.pdb), sin
    hidrógenos (son 141 aminoácidos: con ellos serían más de 2.000 átomos);
  - ADN: la misma plantilla de la doble hélice que usa el microscopio 3D (scene/molecule.py).
Las dos primeras las baja y las prepara tools/build_cell_molecules.py.

Es divulgación: no hay dietas, ni dosis, ni suplementos, ni consejo médico.
"""

import json
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

_HERE = Path(__file__).parent
COMPOUNDS_FILE = _HERE / "scene" / "templates" / "compounds.json"
HEMOGLOBIN_FILE = _HERE / "data" / "hemoglobin_2hhb_a.pdb"

ANGSTROM_TO_NM = 0.1
# Un tramo corto de ADN de ejemplo, el mismo que trae el microscopio 3D: diez pares de bases,
# con las dos clases de pareja (A-T y G-C).
DNA_EXAMPLE = "ATGCGTACGT"
# Los elementos que aparecen en estas moléculas (el hierro solo está en el hemo).
ELEMENTS = ("H", "C", "N", "O", "P", "S", "Fe")

FAMILIES = ("carbohydrates", "lipids", "proteins", "nucleic_acids")


@dataclass(frozen=True)
class Example:
    """Una molécula de ejemplo. 'entry' es su código en el banco de datos del que sale."""
    key: str
    kind: str                    # "compound" (CCD), "protein" (PDB) o "dna" (plantilla propia)
    entry: str
    source: str                  # de dónde salen sus coordenadas
    sources: tuple = ()           # fuentes del texto (además de las de su familia)


MOLECULES = {
    "glucose": Example("glucose", "compound", "GLC", "https://www.rcsb.org/ligand/GLC",
                       ("https://pubchem.ncbi.nlm.nih.gov/compound/5793",)),
    "cholesterol": Example("cholesterol", "compound", "CLR", "https://www.rcsb.org/ligand/CLR",
                           ("https://pubchem.ncbi.nlm.nih.gov/compound/5997",)),
    "hemoglobin": Example("hemoglobin", "protein", "2HHB", "https://www.rcsb.org/structure/2HHB",
                          ("https://www.uniprot.org/uniprotkb/P69905/entry",)),
    "heme": Example("heme", "compound", "HEM", "https://www.rcsb.org/ligand/HEM",
                    ("https://pubchem.ncbi.nlm.nih.gov/compound/26945",)),
    # El ADN no sale de ninguna entrada del PDB: lo construye DNAinvent con su plantilla de la
    # forma B (scene/templates/b_dna.json), la misma del microscopio 3D.
    "dna": Example("dna", "dna", "", "",
                   ("https://www.genome.gov/genetics-glossary/Deoxyribonucleic-Acid",)),
}


@dataclass(frozen=True)
class Family:
    key: str
    molecules: tuple             # claves de MOLECULES; la primera es la de la ficha
    sources: tuple = ()


_FAMILIES = {
    "carbohydrates": Family("carbohydrates", ("glucose",),
                            ("https://pubchem.ncbi.nlm.nih.gov/compound/5793",
                             "https://www.rcsb.org/ligand/GLC")),
    "lipids": Family("lipids", ("cholesterol",),
                     ("https://pubchem.ncbi.nlm.nih.gov/compound/5997",
                      "https://www.rcsb.org/ligand/CLR")),
    "proteins": Family("proteins", ("hemoglobin", "heme"),
                       ("https://www.genome.gov/genetics-glossary/Protein",
                        "https://www.uniprot.org/uniprotkb/P69905/entry",
                        "https://www.rcsb.org/structure/2HHB")),
    "nucleic_acids": Family("nucleic_acids", ("dna",),
                            ("https://www.genome.gov/genetics-glossary/Deoxyribonucleic-Acid",
                             "https://www.genome.gov/genetics-glossary/Nucleotide",
                             "https://www.genome.gov/genetics-glossary/Base-Pair")),
}

# Licencia de las coordenadas que vienen del wwPDB (las dos fuentes son de dominio público).
LICENSES = {
    "compound": "wwPDB Chemical Component Dictionary (CC0)",
    "protein": "RCSB PDB 2HHB (CC0)",
    "dna": "DNAinvent (plantilla de la forma B, PyMOL)",
}


# ---------- Las fichas (solo estructura: los textos están en i18n) ----------

def family(key: str) -> dict | None:
    """{"key", "molecules": [...], "sources": [...]} o None si la clave no existe."""
    found = _FAMILIES.get(key)
    if found is None:
        return None
    return {"key": found.key,
            "molecules": [molecule_info(name) for name in found.molecules],
            "sources": list(found.sources)}


def families() -> list[dict]:
    """Las cuatro familias, en orden."""
    return [family(key) for key in FAMILIES]


def family_of(molecule_key: str) -> str | None:
    """'cholesterol' -> 'lipids'."""
    return next((k for k, f in _FAMILIES.items() if molecule_key in f.molecules), None)


def molecule_info(key: str) -> dict | None:
    """Lo que se puede decir de una molécula sin construirla: código, fórmula y fuentes."""
    example = MOLECULES.get(key)
    if example is None:
        return None
    info = {"key": key, "kind": example.kind, "entry": example.entry,
            "source": example.source, "sources": list(example.sources),
            "license": LICENSES[example.kind], "formula": None}
    if example.kind == "compound":
        info["formula"] = compounds()[key]["formula"]
    return info


# ---------- Las moléculas en 3D ----------

@lru_cache(maxsize=1)
def compounds() -> dict:
    """Las moléculas pequeñas del CCD, por su clave de DNAinvent (glucose, cholesterol, heme)."""
    return json.loads(COMPOUNDS_FILE.read_text(encoding="utf-8"))["compounds"]


def molecule(key: str) -> dict | None:
    """Todo lo que hace falta para dibujar la molécula de ejemplo, con la misma forma para las
    tres clases: posiciones en nm (centradas en el origen), elementos, nombres y enlaces.

    None si la clave no existe. Necesita AtomicWorld (los colores y los radios de los elementos).
    """
    example = MOLECULES.get(key)
    if example is None:
        return None
    builders = {"compound": _compound, "protein": _protein, "dna": _dna}
    out = {**molecule_info(key), **builders[example.kind](example)}
    out["elements"] = {symbol: _element(symbol) for symbol in dict.fromkeys(out["atoms"]["elements"])}
    return out


def _element(symbol: str) -> dict:
    """Número atómico, color convencional (Jmol) y radio de van der Waals, de AtomicWorld."""
    from .scene.elements import atom_type
    kind = atom_type(symbol)
    return {"z": kind.number, "color": kind.element.color, "vdw_nm": round(kind.vdw_nm, 4)}


def _atoms(positions, elements, names) -> dict:
    """Centra las posiciones (ya en nm) en el origen y las deja en una lista plana."""
    count = len(elements)
    middle = [sum(p[axis] for p in positions) / count for axis in range(3)]
    flat = [round(value - middle[axis], 3) for p in positions for axis, value in enumerate(p)]
    return {"count": count, "positions_nm": flat, "elements": list(elements), "names": list(names)}


def _compound(example: Example) -> dict:
    data = compounds()[example.key]
    atoms = data["atoms"]
    return {
        "entry_name": data["name"],
        "atoms": _atoms([[v * ANGSTROM_TO_NM for v in a["xyz"]] for a in atoms],
                        [a["el"] for a in atoms], [a["name"] for a in atoms]),
        "bonds": [i for bond in data["bonds"] for i in bond[:2]],
        "bond_orders": [bond[2] for bond in data["bonds"]],
        "sequence": None, "residues": None, "pairs": None,
    }


def _protein(example: Example) -> dict:
    """La cadena alfa de la hemoglobina, sin hidrógenos (son 141 aminoácidos)."""
    from .protein.pdb import read_pdb
    from .scene.protein import build_protein
    structure = read_pdb(HEMOGLOBIN_FILE)
    mol = build_protein(structure, hydrogens=False)
    return {
        "entry_name": structure.title,
        "atoms": _atoms(mol.positions.tolist(), mol.elements, mol.names),
        "bonds": [int(v) for v in mol.bonds.ravel()],
        "bond_orders": [1] * len(mol.bonds),
        "sequence": mol.sequence, "residues": mol.length, "pairs": None,
    }


def _dna(example: Example) -> dict:
    """La doble hélice, de pie: el eje de la hélice es Z en el núcleo (scene/molecule.py) y aquí
    se pone vertical, que es como se reconoce. Es un giro de 90° alrededor de X —(x, y, z) ->
    (x, z, -y)—, no un espejo: la hélice sigue siendo dextrógira, como la de verdad."""
    from .scene.molecule import build_molecule
    mol = build_molecule(DNA_EXAMPLE)
    upright = [[x, z, -y] for x, y, z in mol.positions.tolist()]
    return {
        "entry_name": None,
        "atoms": _atoms(upright, mol.elements, mol.names),
        "bonds": [int(v) for v in mol.bonds.ravel()],
        "bond_orders": [1] * len(mol.bonds),
        "sequence": mol.sequence, "residues": None, "pairs": len(mol.sequence),
    }

"""
Genera las moléculas de «Química de la célula» (#69) que el microscopio 3D enseña átomo a átomo:

    dnainvent/scene/templates/compounds.json   moléculas pequeñas (glucosa, colesterol, hemo...)
    dnainvent/data/hemoglobin_2hhb_a.pdb       una cadena alfa de la hemoglobina humana

Solo hace falta ejecutarlo para añadir una molécula (los dos archivos ya vienen en el proyecto):

    python tools/build_cell_molecules.py                       descarga de RCSB
    python tools/build_cell_molecules.py --from carpeta/       usa GLC.cif, CLR.cif... ya bajados

Fuentes (dominio público, CC0, del wwPDB):
  - Moléculas pequeñas: el Chemical Component Dictionary (CCD), con sus coordenadas «ideales»
    (geometría calculada, con todos los hidrógenos) y sus enlaces con el orden (simple, doble).
    https://files.rcsb.org/ligands/download/<CÓDIGO>.cif
  - Hemoglobina: PDB 2HHB (Fermi, Perutz et al. 1984), desoxihemoglobina humana a 1,74 Å.
    Se guarda solo la cadena A (alfa, 141 aminoácidos): la entera son cuatro cadenas y unos
    9.000 átomos con los hidrógenos, demasiados para dibujarlos con nubes de electrones.
"""
import argparse
import json
import shlex
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
COMPOUNDS_OUT = ROOT / "dnainvent" / "scene" / "templates" / "compounds.json"
HEMOGLOBIN_OUT = ROOT / "dnainvent" / "data" / "hemoglobin_2hhb_a.pdb"
CCD_URL = "https://files.rcsb.org/ligands/download/{code}.cif"
PDB_URL = "https://files.rcsb.org/download/{pdb_id}.pdb"

# Código del CCD -> clave en DNAinvent (la misma que en dnainvent/cell_chemistry.py)
COMPOUNDS = {"GLC": "glucose", "CLR": "cholesterol", "HEM": "heme"}
HEMOGLOBIN = ("2HHB", "A")
ORDERS = {"SING": 1, "DOUB": 2, "TRIP": 3, "AROM": 1}


def fetch(url: str) -> str:
    request = urllib.request.Request(url, headers={"User-Agent": "DNAinvent build_cell_molecules"})
    with urllib.request.urlopen(request, timeout=60) as response:
        return response.read().decode("utf-8")


def cif_loop(text: str, category: str) -> list[dict]:
    """Las filas de un bloque loop_ del mmCIF (_chem_comp_atom, _chem_comp_bond)."""
    lines = text.splitlines()
    rows, keys, i = [], [], 0
    while i < len(lines):
        if lines[i].strip() == "loop_" and i + 1 < len(lines) and lines[i + 1].startswith(category + "."):
            i += 1
            while i < len(lines) and lines[i].startswith(category + "."):
                keys.append(lines[i].strip().split(".", 1)[1])
                i += 1
            while i < len(lines) and lines[i].strip() and not lines[i].startswith(("_", "loop_", "#")):
                rows.append(dict(zip(keys, shlex.split(lines[i]))))
                i += 1
            return rows
        i += 1
    return rows


def cif_value(text: str, key: str) -> str:
    for line in text.splitlines():
        if line.startswith(key + " "):
            return shlex.split(line[len(key):])[0]
    return ""


def compound(text: str) -> dict:
    atoms = cif_loop(text, "_chem_comp_atom")
    index = {a["atom_id"]: k for k, a in enumerate(atoms)}
    out = []
    for a in atoms:
        xyz = [a[f"pdbx_model_Cartn_{c}_ideal"] for c in "xyz"]
        if "?" in xyz:                                     # sin geometría ideal: la del modelo
            xyz = [a[f"model_Cartn_{c}"] for c in "xyz"]
        # El CCD deja la carga en «?» cuando no la da (el hierro del hemo): se toma 0.
        charge = a["charge"]
        out.append({"name": a["atom_id"], "el": a["type_symbol"].capitalize(),
                    "xyz": [round(float(v), 3) for v in xyz],
                    "charge": int(charge) if charge.lstrip("+-").isdigit() else 0})
    bonds = [[index[b["atom_id_1"]], index[b["atom_id_2"]], ORDERS[b["value_order"]]]
             for b in cif_loop(text, "_chem_comp_bond")]
    return {"name": cif_value(text, "_chem_comp.name"),
            "formula": cif_value(text, "_chem_comp.formula").replace(" ", ""),
            "atoms": out, "bonds": bonds}


def hemoglobin_chain(text: str, chain: str) -> str:
    """Las líneas ATOM de una cadena (sin el hemo ni el agua), con su cabecera."""
    keep = []
    for line in text.splitlines():
        record = line[:6]
        if record in ("HEADER", "TITLE ") or (record == "DBREF " and line[12:13] == chain):
            keep.append(line.rstrip())
        elif record == "ATOM  " and line[21:22] == chain:
            keep.append(line.rstrip())
    keep.append(f"TER                     {chain}")
    keep.append("END")
    return "\n".join(keep) + "\n"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--from", dest="source", type=Path,
                        help="carpeta con <CÓDIGO>.cif y 2HHB.pdb ya descargados")
    args = parser.parse_args(argv)

    def read(name: str, url: str) -> str:
        return (args.source / name).read_text(encoding="utf-8") if args.source else fetch(url)

    data = {
        "source": "wwPDB Chemical Component Dictionary (CC0), coordenadas ideales",
        "url": "https://www.wwpdb.org/data/ccd",
        "compounds": {key: {"ccd": code, **compound(read(f"{code}.cif", CCD_URL.format(code=code)))}
                      for code, key in COMPOUNDS.items()},
    }
    COMPOUNDS_OUT.write_text(json.dumps(data, ensure_ascii=False, separators=(",", ":")) + "\n",
                             encoding="utf-8")
    pdb_id, chain = HEMOGLOBIN
    HEMOGLOBIN_OUT.write_text(hemoglobin_chain(read(f"{pdb_id}.pdb", PDB_URL.format(pdb_id=pdb_id)), chain),
                              encoding="utf-8")
    for key, c in data["compounds"].items():
        print(f"{key}: {c['name']} {c['formula']} · {len(c['atoms'])} átomos, {len(c['bonds'])} enlaces")
    print(f"{HEMOGLOBIN_OUT.name}: {HEMOGLOBIN_OUT.stat().st_size} bytes")


if __name__ == "__main__":
    main()

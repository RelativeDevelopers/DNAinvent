"""Lectura de los cuerpos del Human Reference Atlas (HRA): el «united» masculino y el femenino,
un archivo GLB con todos sus órganos, hechos a partir del Visible Human Project.

    body = HRABody("…/datos/hra/3d-vh-f-united.glb", "…/crosswalk.csv", uberon_fma)
    body.elements["VH_F_left_ovary"]   # Element(file_id='VH_F_left_ovary', fma='FMA7214', ...)
    vertices, faces = body.mesh("VH_F_left_ovary")

Se comporta como BodyParts3D (bodyparts3d.py), para que build.py construya los tres cuerpos con
el mismo código: piezas, conceptos, el árbol «forma parte de» y las mallas en milímetros.

- Piezas: cada nodo del GLB que tiene malla.
- Concepto de cada pieza: el «crosswalk» del HRA (nodo → UBERON o FMA). Si el HRA da UBERON y
  Uberon lo hace equivaler a un único concepto de la FMA, se usa el de la FMA (así los nombres
  traducidos, las fichas y las células son los mismos que en el cuerpo de BodyParts3D). Los
  nodos sin equivalencia llevan un identificador propio «HRA:<nodo>».
- «Forma parte de»: el árbol de nodos del GLB (la válvula mitral está dentro del corazón).
- Ejes: el GLB va en metros, y hacia arriba y la parte de delante hacia +z. Se pasa al sistema de
  BodyParts3D (mm, z hacia arriba, delante hacia −y); en los dos el lado izquierdo es +x.

Licencia: CC BY 4.0. Hay que citar ATTRIBUTION (y el Visible Human Project).
"""

import csv
import json
import re
import struct
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .bodyparts3d import Element

ATTRIBUTION = ("Human Reference Atlas, 3D Reference Organ Set for United {sex} v1.10 (HuBMAP), "
               "CC BY 4.0 — Visible Human Project, National Library of Medicine")
LICENSE_URL = "https://creativecommons.org/licenses/by/4.0/"
LIBRARY_URL = "https://humanatlas.io/3d-reference-library"
VERSION = "v1.10"                     # 3D Reference Organ Set, HRA v2.5 (15-06-2026)
GLB_FILES = {"female": "3d-vh-f-united.glb", "male": "3d-vh-m-united.glb"}
# El GLB lo descarga quien construye (es grande y está en el servidor del HRA, no en GitHub):
GLB_URL = "https://humanatlas.io/3d-reference-library"
# El crosswalk (nodo del GLB -> UBERON/FMA) sí está en el repositorio público del HRA:
CROSSWALK_URL = ("https://raw.githubusercontent.com/hubmapconsortium/hra-kg/main/digital-objects/ref-organ/"
                 "united-{sex}/" + VERSION + "/raw/crosswalk.csv")

# Lo que no es del cuerpo de la persona: la placenta a término (con el amnios y el cordón) es un
# modelo aparte que el HRA coloca dentro del cuerpo femenino de 59 años; no se enseña.
SKIP = re.compile(r"_(placenta|chorionic_plate|amnion|umbilical_cord|umbilical_artery_\d|umbilical_vein)$")

_COMPONENT = {5120: np.int8, 5121: np.uint8, 5122: np.int16, 5123: np.uint16, 5125: np.uint32, 5126: np.float32}
_WIDTH = {"SCALAR": 1, "VEC2": 2, "VEC3": 3, "VEC4": 4}
# glTF (m, y arriba, delante +z) → BodyParts3D (mm, z arriba, delante −y)
_AXES = np.array([[1000, 0, 0, 0], [0, 0, -1000, 0], [0, 1000, 0, 0], [0, 0, 0, 1]], np.float64)


def read_glb(path):
    """(json, bytes del bloque binario) de un archivo .glb."""
    with open(path, "rb") as f:
        magic, version, _ = struct.unpack("<4sII", f.read(12))
        if magic != b"glTF" or version != 2:
            raise ValueError(f"{path} no es un glTF binario (GLB 2)")
        size, kind = struct.unpack("<II", f.read(8))
        doc = json.loads(f.read(size))
        size, kind = struct.unpack("<II", f.read(8))
        return doc, f.read(size)


def _matrix(node) -> np.ndarray:
    if "matrix" in node:
        return np.array(node["matrix"], np.float64).reshape(4, 4).T
    t = np.eye(4)
    if "translation" in node:
        t[:3, 3] = node["translation"]
    r = np.eye(4)
    if "rotation" in node:
        x, y, z, w = node["rotation"]
        r[:3, :3] = [[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
                     [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
                     [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]]
    s = np.eye(4)
    if "scale" in node:
        s[0, 0], s[1, 1], s[2, 2] = node["scale"]
    return t @ r @ s


def normalize_id(value: str) -> str:
    value = (value or "").strip()
    return "FMA" + value[4:] if value.startswith("FMA:") else value


def read_crosswalk(path) -> dict[str, tuple[str, str]]:
    """nodo del GLB -> (UBERON:…/FMA…, nombre en inglés)."""
    with open(path, encoding="utf-8-sig", newline="") as f:
        return {r["node_name"].strip(): (normalize_id(r.get("OntologyID", "")), (r.get("label") or "").strip())
                for r in csv.DictReader(f) if r.get("node_name")}


def humanize(node: str) -> str:
    """VH_F_left_inferomedial_segment -> 'left inferomedial segment'."""
    return re.sub(r"^(VH_[FM]|Allen|Yao)_", "", node).replace("_", " ").strip()


@dataclass
class _Node:
    index: int
    name: str
    parent: int | None
    world: np.ndarray
    mesh: int | None


class HRABody:
    def __init__(self, glb, crosswalk, fma_to_uberon: dict[str, set[str]] | None = None, sex: str = "female"):
        self.path = Path(glb)
        self.sex = sex
        self.doc, self.blob = read_glb(self.path)
        cross = read_crosswalk(crosswalk)
        uberon_to_fma = defaultdict(set)
        for fma, uberons in (fma_to_uberon or {}).items():
            for u in uberons:
                uberon_to_fma[u].add(fma)

        nodes = self.doc["nodes"]
        parent = {c: i for i, n in enumerate(nodes) for c in n.get("children", ())}
        self.nodes: dict[int, _Node] = {}
        roots = self.doc["scenes"][self.doc.get("scene", 0)]["nodes"]
        stack = [(r, None, _AXES) for r in roots]
        while stack:
            i, p, above = stack.pop()
            world = above @ _matrix(nodes[i])
            self.nodes[i] = _Node(i, nodes[i].get("name", f"node{i}"), p, world, nodes[i].get("mesh"))
            stack.extend((c, i, world) for c in nodes[i].get("children", ()))

        # el concepto de cada nodo
        self._names: dict[str, str] = {}
        self.concept_of: dict[int, str] = {}
        self.source_id: dict[str, str] = {}             # concepto -> id del HRA (UBERON/FMA)
        for i, node in self.nodes.items():
            ident, label = cross.get(node.name, ("", ""))
            if ident.startswith("UBERON:") and len(uberon_to_fma.get(ident, ())) == 1:
                concept = next(iter(uberon_to_fma[ident]))
            elif ident.startswith(("UBERON:", "FMA")):
                concept = ident
            else:
                concept = f"HRA:{node.name}"
            self.concept_of[i] = concept
            self._names.setdefault(concept, label or humanize(node.name))
            self.source_id.setdefault(concept, ident or concept)

        # «forma parte de»: el concepto del nodo de arriba (si es otro)
        self._partof = defaultdict(set)
        for i, node in self.nodes.items():
            up = node.parent
            while up is not None and self.concept_of[up] == self.concept_of[i]:
                up = self.nodes[up].parent
            if up is not None and up in self.nodes:
                self._partof[self.concept_of[i]].add(self.concept_of[up])

        # las piezas: nodos con malla (salvo la placenta)
        self.elements: dict[str, Element] = {}
        self._mesh_node: dict[str, int] = {}
        for i, node in sorted(self.nodes.items()):
            if node.mesh is None or SKIP.search(node.name) or self._skipped_above(i):
                continue
            v, _ = self.mesh_of(i)
            if len(v) == 0:
                continue
            concept = self.concept_of[i]
            self.elements[node.name] = Element(node.name, concept, self._names[concept],
                                               tuple(float(x) for x in v.min(0)), tuple(float(x) for x in v.max(0)))
            self._mesh_node[node.name] = i

        # concepto -> todas las piezas de debajo
        self.members: dict[str, set[str]] = defaultdict(set)
        for file_id, i in self._mesh_node.items():
            k = i
            while k is not None:
                self.members[self.concept_of[k]].add(file_id)
                k = self.nodes[k].parent

    def _skipped_above(self, i) -> bool:
        k = self.nodes[i].parent
        while k is not None:
            if SKIP.search(self.nodes[k].name):
                return True
            k = self.nodes[k].parent
        return False

    # ---- lo mismo que BodyParts3D
    def name(self, concept: str) -> str:
        return self._names.get(concept, "")

    def concepts(self) -> dict[str, str]:
        return dict(self._names)

    def isa_parents(self, concept: str) -> set[str]:
        return set()

    def partof_parents(self, concept: str) -> set[str]:
        return set(self._partof.get(concept, ()))

    def ancestors(self, concept: str, tree: str = "isa") -> set[str]:
        if tree != "partof":
            return set()
        out, stack = set(), [concept]
        while stack:
            for p in self._partof.get(stack.pop(), ()):
                if p not in out:
                    out.add(p)
                    stack.append(p)
        return out

    def relations(self, tree: str):
        if tree == "partof":
            for child, parents in self._partof.items():
                for p in parents:
                    yield child, p

    def node_path(self, file_id: str) -> list[str]:
        """Los nombres de los nodos de encima (para saber el sistema: VH_F_digestive_system…)."""
        out, k = [], self.nodes[self._mesh_node[file_id]].parent
        while k is not None:
            out.append(self.nodes[k].name)
            k = self.nodes[k].parent
        return out

    # ---- mallas
    def _accessor(self, index):
        a = self.doc["accessors"][index]
        view = self.doc["bufferViews"][a["bufferView"]]
        dtype = _COMPONENT[a["componentType"]]
        width = _WIDTH[a["type"]]
        start = view.get("byteOffset", 0) + a.get("byteOffset", 0)
        stride = view.get("byteStride", 0)
        item = np.dtype(dtype).itemsize * width
        if stride and stride != item:
            raw = np.frombuffer(self.blob, np.uint8, stride * (a["count"] - 1) + item, start)
            rows = np.lib.stride_tricks.as_strided(raw, (a["count"], item), (stride, 1))
            return rows.copy().view(dtype).reshape(a["count"], width)
        return np.frombuffer(self.blob, dtype, a["count"] * width, start).reshape(a["count"], width)

    def mesh_of(self, i: int):
        node = self.nodes[i]
        verts, faces, base = [], [], 0
        for prim in self.doc["meshes"][node.mesh]["primitives"]:
            if prim.get("mode", 4) != 4:
                continue
            v = self._accessor(prim["attributes"]["POSITION"]).astype(np.float64)
            f = (self._accessor(prim["indices"]).reshape(-1, 3).astype(np.int64) if "indices" in prim
                 else np.arange(len(v)).reshape(-1, 3))
            v = (np.c_[v, np.ones(len(v))] @ node.world.T)[:, :3]
            verts.append(v)
            faces.append(f + base)
            base += len(v)
        if not verts:
            return np.zeros((0, 3), np.float32), np.zeros((0, 3), np.int32)
        v = np.concatenate(verts).astype(np.float32)
        f = np.concatenate(faces).astype(np.int32)
        if np.linalg.det(node.world[:3, :3]) < 0:                # espejo: se da la vuelta a los triángulos
            f = f[:, ::-1]
        return v, f

    def mesh(self, file_id: str):
        """Vértices (mm) y triángulos de una pieza. El GLB repite los vértices de cada triángulo
        (normales y UV propias); se juntan los que caen en el mismo sitio (a 0,01 mm) para que la
        malla quede cosida y se pueda simplificar."""
        v, f = self.mesh_of(self._mesh_node[file_id])
        if len(v) == 0:
            return v, f
        key = np.round(v / 0.01).astype(np.int64)
        unique, first, inverse = np.unique(key, axis=0, return_index=True, return_inverse=True)
        f = inverse.reshape(-1)[f]
        keep = (f[:, 0] != f[:, 1]) & (f[:, 1] != f[:, 2]) & (f[:, 0] != f[:, 2])
        return v[first], f[keep].astype(np.int32)


# ---------- Capas ----------
# Lo primero son los vasos (la arteria uterina es una arteria) y el aparato reproductor femenino,
# que BodyParts3D (un hombre) no tiene; después, las mismas reglas que BodyParts3D (systems.py);
# y si no, el grupo del GLB donde está la pieza (VH_F_digestive_system → digestive).
_FIRST = (
    ("arteries", re.compile(r"arter|aorta|carotid|celiac trunk|brachiocephalic artery|subclavian")),
    ("veins", re.compile(r"\bvein|venous|vena cava")),
    ("reproductive", re.compile(r"mammary|nipple|areol|lactiferous|breast|\buter|ovar|vagin|cervix|cervical os|"
                                r"fallopian|mesosalpinx|mesovarium|broad ligament|cardinal ligament|"
                                r"uterovesical|prostat|seminal|ejaculatory|deferent|verumontanum|genital")),
    ("senses", re.compile(r"\bfovea|macula lutea|optic disc|ora serrata|aqueous humor|trabecular meshwork|"
                          r"\bpupil\b|ciliary process|ciliary muscle|suspensory ligament of .*lens|corneoscleral|"
                          r"scleral venous sinus|palpebral conjunctiva|\beye\b")),
    ("nervous", re.compile(r"lateral ventricle|brain|gyrus|cortex(?! of kidney)|lobule|operculum|commissure|corpus callosum|fornix|"
                           r"optic (tract|radiation|chiasm)|substantia nigra|nucleus(?! pulposus)|nuclei|pallidus|"
                           r"claustrum|amygdal|caudate|thalam|pineal|planum|cuneus|colliculus|peduncle|pons|"
                           r"pontine|ventricle of brain|fourth ventricle|vermis|cerebel|dura mater|spinal cord|"
                           r"olfactory|piriform|insular|septal|forebrain|hippocamp|tegmentum|subcallosal|isthmus")),
    ("skin", re.compile(r"^skin|integumentary")),
    ("other", re.compile(r"adipose|omentum|epiploic")),
)
_GROUPS = (
    ("senses", re.compile(r"_eye_[LR]$|_eyes$")),
    ("heart", re.compile(r"_heart$")),
    ("lymphatic", re.compile(r"lymph|spleen|thymus")),
    ("skin", re.compile(r"integumentary")),
    ("nervous", re.compile(r"nervous_system|Allen_brain|spinal_cord")),
    ("muscular", re.compile(r"muscular_system|muscles_of")),
    ("reproductive", re.compile(r"reproductive")),
    ("digestive", re.compile(r"digestive|mouth|liver|pancreas|intestine|colon")),
    ("urinary", re.compile(r"urinary|kidney")),
    ("respiratory", re.compile(r"respiratory|lung|bronch|trache|larynx")),
    ("skeletal", re.compile(r"skeletal|pelvis|vertebr|knee|sternum")),
    ("arteries", re.compile(r"circulatory|vasculature")),
)


def classifier(body: "HRABody"):
    """Una función (body, concepto) -> capa, como systems.classify, para los cuerpos del HRA."""
    from .systems import classify

    paths = defaultdict(list)                     # concepto -> nombres de los nodos de encima
    for file_id, i in body._mesh_node.items():
        paths[body.concept_of[i]].extend(body.node_path(file_id))
    for i, node in body.nodes.items():                 # y los grupos: el ilion está en la pelvis
        k = i
        while k is not None:
            paths[body.concept_of[i]].append(body.nodes[k].name)
            k = body.nodes[k].parent

    def system(bp, concept: str) -> str:
        name = (bp.name(concept) or "").lower()
        for key, rx in _FIRST:
            if rx.search(name):
                if key == "senses" and "muscle" in name and "ciliary" not in name:
                    break
                return key
        found = classify(bp, concept)
        if found != "other":
            return found
        for node in paths.get(concept, ()):
            for key, rx in _GROUPS:
                if rx.search(node):
                    return key
        return "other"

    return system

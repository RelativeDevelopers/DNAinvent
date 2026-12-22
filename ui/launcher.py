"""Abre el microscopio 3D en un proceso aparte: la consola sigue funcionando mientras tanto."""
import importlib.util
import subprocess
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
MICROSCOPE_PACKAGES = ("numpy", "moderngl", "pyglet", "PIL", "atomicworld")


def missing_dependencies() -> str:
    """Paquetes del microscopio que no están instalados ('' si no falta ninguno)."""
    return ", ".join(p for p in MICROSCOPE_PACKAGES if importlib.util.find_spec(p) is None)


MAX_ARGUMENT = 30_000      # Windows no admite líneas de comando de más de ~32.000 caracteres


def microscope_command(dna: str, start: int, count: int, language: str,
                       realistic: bool = False) -> list[str]:
    """start desde 0, como en el núcleo; la línea de comandos cuenta desde 1, como en biología.

    Si la secuencia es enorme solo se pasa el tramo (y entonces se numera desde 1)."""
    if len(dna) > MAX_ARGUMENT:
        dna, start = dna[start:start + count], 0
    command = [sys.executable, "-m", "microscope", dna, "--start", str(start + 1),
               "--count", str(count), "--lang", language]
    return command + (["--realistic"] if realistic else [])


def open_microscope(dna: str, start: int, count: int, language: str) -> subprocess.Popen:
    return subprocess.Popen(microscope_command(dna, start, count, language), cwd=PROJECT_ROOT)


def protein_microscope_command(session: str, language: str, realistic: bool = False) -> list[str]:
    command = [sys.executable, "-m", "microscope", "--session", str(session), "--lang", language]
    return command + (["--realistic"] if realistic else [])


def open_protein_microscope(session: str, language: str) -> subprocess.Popen:
    return subprocess.Popen(protein_microscope_command(session, language), cwd=PROJECT_ROOT)


def pdb_microscope_command(path, language: str, realistic: bool = False) -> list[str]:
    """Un archivo PDB cualquiera (la hemoglobina de «Química de la célula», por ejemplo)."""
    command = [sys.executable, "-m", "microscope", "--pdb", str(path), "--lang", language]
    return command + (["--realistic"] if realistic else [])


def open_pdb_microscope(path, language: str) -> subprocess.Popen:
    return subprocess.Popen(pdb_microscope_command(path, language), cwd=PROJECT_ROOT)


# ---------- «Cuerpo humano» (python -m bodyviewer)
BODY_PACKAGES = ("numpy", "moderngl", "pyglet", "PIL")


def missing_body_dependencies() -> str:
    return ", ".join(p for p in BODY_PACKAGES if importlib.util.find_spec(p) is None)


def body_viewer_command(language: str, select: str | None = None, body: str | None = None,
                        family: str | None = None) -> list[str]:
    command = [sys.executable, "-m", "bodyviewer", "--lang", language]
    command += ["--body", body] if body and (family or body != "bodyparts3d") else []
    command += ["--family", family] if family else []
    return command + (["--select", select] if select else [])


def open_body_viewer(language: str, select: str | None = None, body: str | None = None,
                     family: str | None = None) -> subprocess.Popen:
    return subprocess.Popen(body_viewer_command(language, select, body, family), cwd=PROJECT_ROOT)

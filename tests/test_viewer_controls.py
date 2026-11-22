"""Microscopio 3D, Proteína 3D y Cuerpo humano (escritorio) con el estándar común de controles de
los visores 3D (atomicworld/web_assets/controls.json; docs/CONTROLES.md en AtomicWorld)."""
import json
import re
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
controls = pytest.importorskip("atomicworld.controls")

ROOT = Path(__file__).resolve().parents[1]
HELD = set(controls.load()["held"])


def handled_actions(path: Path, viewer: str) -> set[str]:
    """Las acciones del estándar que trata do_action() en ese archivo."""
    body = path.read_text(encoding="utf-8").split("def do_action")[1].split("\n    def ")[0]
    return {a for a in controls.actions(viewer) if f'"{a}"' in body} - HELD


@pytest.mark.parametrize("path, viewer", [("microscope/app.py", "microscope"), ("microscope/app.py", "protein3d"),
                                          ("bodyviewer/app.py", "body")])
def test_apps_follow_the_standard(path, viewer):
    source = (ROOT / path).read_text(encoding="utf-8")
    assert "controls.KeyMap(" in source
    for old in ("set_exclusive_mouse", "key.TAB", "key.LCTRL", "next_language", "speed_mult *", "symbol == key."):
        if old == "symbol == key.":
            assert source.count(old) <= 1, old               # solo queda Esc (para que pyglet no cierre)
        else:
            assert old not in source, old
    assert handled_actions(ROOT / path, viewer) == controls.actions(viewer) - HELD


def test_every_text_the_viewers_use_exists():
    keys = set()
    for path in ("microscope/app.py", "bodyviewer/app.py"):
        keys |= set(re.findall(r'tr\("((?:microscope|anatomy)\.[a-z_.]+)"', (ROOT / path).read_text(encoding="utf-8")))
    assert len(keys) > 20
    for lang in ("es", "ca", "en"):
        texts = json.loads((ROOT / "i18n" / "locales" / f"{lang}.json").read_text(encoding="utf-8"))
        for key in keys:
            node = texts
            for part in key.split("."):
                node = node.get(part) if isinstance(node, dict) else None
            assert node, f"{lang}: falta {key}"
        for line in texts["microscope"]["hud"]["help"] + texts["anatomy"]["viewer"]["help"]:
            assert "Tab" not in line and "Ctrl" not in line and "L: idioma" not in line


def test_body_camera_follows_the_finger():
    from bodyviewer.camera import OrbitCamera
    cam = OrbitCamera(100.0)
    pitch = cam.pitch
    cam.orbit(0, 20)                                         # arrastrar hacia abajo: la cámara sube
    assert cam.pitch > pitch


@pytest.fixture(scope="module")
def gl_context():
    moderngl = pytest.importorskip("moderngl")
    for backend in (None, "egl"):
        try:
            return moderngl.create_standalone_context(backend=backend) if backend \
                else moderngl.create_standalone_context()
        except Exception:
            continue
    pytest.skip("no OpenGL context available")


@pytest.fixture()
def engine(gl_context):
    from dnainvent.scene.molecule import build_molecule
    from i18n import Translator
    from microscope.engine import Engine
    return Engine(gl_context, build_molecule("ATGCGTACGTTAGC", 0, 14), Translator("es"))


def test_wheel_pan_and_reset(engine):
    d0 = engine.surface_distance()
    engine.zoom_by(1.15)
    assert engine.surface_distance() < d0
    s = engine.ship
    p0, right = s.pos.copy(), s.right.copy()
    engine.pan_by(40, 0, 900)                                # el ratón va a la derecha: la nave, a la izquierda
    assert (s.pos - p0) @ right < 0
    engine.reset_view()
    assert np.allclose(engine.ship.pos, engine.home) and not engine.autopilot.active


def test_plastic_balls_have_the_light_background(gl_context):
    from atomicworld.v3d_desktop import LIGHT_GLSL
    frag = (ROOT / "microscope" / "render" / "shaders" / "sprites.frag").read_text(encoding="utf-8")
    assert "// V3D_LIGHT" in frag and "u_light" in frag
    gl_context.program(vertex_shader=(ROOT / "microscope" / "render" / "shaders" / "sprites.vert").read_text(),
                       fragment_shader=frag.replace("// V3D_LIGHT", LIGHT_GLSL))   # compila

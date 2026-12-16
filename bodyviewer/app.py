"""La ventana del visor de «Cuerpo humano» (pyglet + moderngl).

Los controles siguen el estándar común de los visores 3D de Relative Developers
(atomicworld/web_assets/controls.json y docs/CONTROLES.md en AtomicWorld): las mismas teclas que
la web, que el Microscopio 3D y que Átomo en 3D.
"""

import json
import time

import moderngl
import pyglet
from pyglet.window import key, mouse

from atomicworld import controls
from dnainvent import anatomy
from dnainvent.anatomy import cards, cell_families
from ui import settings

from .camera import OrbitCamera
from .hud import ALL, HUD
from .info import family_info, selection_info
from .renderer import Renderer

CLICK_PIXELS = 4             # si el ratón se mueve menos que esto, es un clic (no un giro)
FAMILY_RADIUS = 260          # mm: al iluminar algo pequeño (ovarios, páncreas), que se vea dónde está


class App(pyglet.window.Window):
    def __init__(self, scene, conn, tr, series=frozenset(), select: str | None = None,
                 body: str = "bodyparts3d", family: str | None = None):
        self.tr, self.scene, self.conn, self.series, self.body = tr, scene, conn, series, body
        title = tr("anatomy.viewer.title") + ("" if body == "bodyparts3d" else f" · {tr(f'anatomy.bodies.{body}.name')}")
        config = pyglet.gl.Config(double_buffer=True, major_version=3, minor_version=3,
                                  forward_compatible=True, sample_buffers=1, samples=4, depth_size=24)
        try:
            super().__init__(1600, 900, title, resizable=True, config=config)
        except pyglet.window.NoSuchConfigException:
            super().__init__(1600, 900, title, resizable=True,
                             config=pyglet.gl.Config(double_buffer=True, depth_size=24))
        self.ctx = moderngl.create_context()
        self.renderer = Renderer(self.ctx, scene)
        if body != "bodyparts3d":            # en el HRA, también la grasa y el epiplón («Otras partes»)
            self.renderer.visible_systems.discard("other")
        self.camera = OrbitCamera(scene.radius)
        self.hud = HUD(self.ctx, tr, footer="anatomy.viewer.footer" if body == "bodyparts3d" else "anatomy.viewer.footer_hra")
        self.concept = None                  # FMA de lo elegido
        self.family = None                   # la familia de células iluminada (#68)
        self.card = None                     # su ficha (para Retroceso: de qué forma parte)
        self.info = None
        self.show_info = True                # L: la ficha, visible u oculta
        self.message, self.message_until = "", 0.0
        self.press = None
        self.dirty = True
        # (sin print: la consola que lo ha abierto está esperando una opción en la misma ventana)
        self.keys = key.KeyStateHandler()
        self.push_handlers(self.keys)
        self.keymap = controls.KeyMap("body")
        self.renderer.light = bool(settings.load().get("light"))   # el mismo ajuste que el Microscopio 3D
        self._last_click = (0.0, 0, 0)       # para el doble clic
        if select:                           # desde la consola: se ve sola; con X, en su sitio
            self.renderer.isolate = True
            self.choose(select, frame=True)
        elif family:
            self.choose_family(family)
        pyglet.clock.schedule_interval(self.tick, 1 / 30)

    # ---------------------------------------------------------------- elegir
    def choose_family(self, key: str):
        """Los sitios principales de una familia de células, iluminados sobre el esqueleto."""
        found = cell_families.places(self.conn, key, self.body, self.tr.language)
        numbers = [self.scene.by_id[i] for i in (found or {}).get("piece_ids", []) if i in self.scene.by_id]
        if not numbers:
            return
        self.family, self.concept, self.card = key, None, None
        self.renderer.light_up(numbers, found["context"])
        self.camera.frame(*self.scene.bounds(numbers), at_least=FAMILY_RADIUS)
        self.info = family_info(cell_families.family(key, self.tr.language), found, self.tr)
        self.dirty = True

    def choose(self, fma: str | None, frame: bool = False, piece: str | None = None):
        self.concept, self.family = fma, None
        if fma is None:
            self.renderer.light_off()
            self.info = self.card = None
        else:
            ids = cards.concept_pieces(self.conn, fma) or ([piece] if piece else [])
            numbers = [self.scene.by_id[i] for i in ids if i in self.scene.by_id]
            self.renderer.select(numbers)
            for n in numbers:                # que se vea aunque su capa estuviera apagada
                self.renderer.visible_systems.add(self.scene.pieces[n]["system"])
            self.renderer.update_state()
            if frame and numbers:
                self.camera.frame(*self.scene.bounds(numbers))
            self.refresh_info()
            save_selection(fma, piece, self.body)
        self.dirty = True

    def refresh_info(self):
        card = cards.concept_card(self.conn, self.concept, self.tr.language, self.series) if self.concept else None
        self.card = card
        self.info = selection_info(card, self.tr)

    def flash(self, text: str, seconds: float = 2.0):
        self.message, self.message_until = text, time.time() + seconds
        self.dirty = True

    # ---------------------------------------------------------------- dibujo
    def tick(self, dt):
        if self.message and time.time() > self.message_until:
            self.message = ""
            self.dirty = True
        self.move(dt)

    def move(self, dt):
        """Las teclas mantenidas del estándar: W/S acercarse y alejarse, A/D a los lados,
        Espacio/C subir y bajar, Q/E girar alrededor, flechas mirar; Mayús, el triple de rápido."""
        k, km = self.keys, self.keymap
        speed = dt * (3 if km.held(k, "turbo") else 1)
        px = 420 * speed
        zoom, side, up = km.axis(k, "forward", "back"), km.axis(k, "right", "left"), km.axis(k, "up", "down")
        turn = km.axis(k, "roll_right", "roll_left") + km.axis(k, "look_right", "look_left")
        tilt = km.axis(k, "look_up", "look_down")
        if zoom:
            self.camera.zoom(zoom * 6 * speed)
        if side or up:
            self.camera.pan(-side * px, up * px, self.get_framebuffer_size()[1])
        if turn or tilt:
            self.camera.orbit(-turn * px, tilt * px)

    def on_draw(self):
        w, h = self.get_framebuffer_size()
        self.renderer.render(self.camera, w, h)
        if self.dirty:
            layers = [{"system": s, "on": s in self.renderer.visible_systems} for s in self.scene.systems]
            info = self.info if self.show_info else False
            self.hud.upload(self.hud.compose(w, h, layers, info, self.message))
            self.dirty = False
        self.hud.draw()

    def on_resize(self, width, height):
        self.dirty = True
        return super().on_resize(width, height)

    # ---------------------------------------------------------------- ratón
    def _scale(self):
        """Píxeles de la ventana -> píxeles del framebuffer (pantallas de alta densidad)."""
        w, h = self.get_framebuffer_size()
        return w / max(self.width, 1), h / max(self.height, 1)

    def on_mouse_press(self, x, y, button, modifiers):
        self.press = (x, y, button)

    def on_mouse_drag(self, x, y, dx, dy, buttons, modifiers):
        if buttons & mouse.LEFT and not (modifiers & key.MOD_SHIFT):
            self.camera.orbit(dx, -dy)               # pyglet: dy > 0 = hacia arriba
        else:
            sx, sy = self._scale()
            self.camera.pan(dx * sx, dy * sy, self.get_framebuffer_size()[1])

    def on_mouse_release(self, x, y, button, modifiers):
        if self.press is None or button != mouse.LEFT:
            return
        px, py, _ = self.press
        self.press = None
        if abs(x - px) + abs(y - py) > CLICK_PIXELS:
            return
        sx, sy = self._scale()
        w, h = self.get_framebuffer_size()
        fx, fy = int(x * sx), int(y * sy)
        system = self.hud.layer_at(fx, h - fy)
        if system == ALL:
            self.flash(self.tr("anatomy.viewer.all_layers" if self.renderer.toggle_all() else "anatomy.viewer.no_layers"))
            self.dirty = True
            return
        if system:
            self.renderer.toggle_system(system)
            self.dirty = True
            return
        now = time.time()
        t0, lx, ly = self._last_click
        double = now - t0 < 0.35 and abs(x - lx) + abs(y - ly) < 20
        self._last_click = (0.0, 0, 0) if double else (now, x, y)
        number = self.renderer.pick(self.camera, w, h, fx, fy)
        if number is None:
            self.choose(None)
        else:
            piece = self.scene.pieces[number]
            if self.concept != piece["fma"]:
                self.choose(piece["fma"], piece=piece["id"])
            if double:                           # doble clic: centrarla
                self.do_action("go")

    def on_mouse_scroll(self, x, y, scroll_x, scroll_y):
        self.camera.zoom(scroll_y)

    # ---------------------------------------------------------------- teclas (estándar común)
    def on_key_press(self, symbol, modifiers):
        action = self.keymap.action(symbol, modifiers)
        if action:
            self.do_action(action)
        if symbol == key.ESCAPE:
            return pyglet.event.EVENT_HANDLED   # Esc lo gestiona do_action, no pyglet

    def do_action(self, action: str):
        tr, r = self.tr, self.renderer
        if not self.keymap.available(action):
            self.flash(tr("anatomy.viewer.not_here"))
        elif action in ("go", "go_full"):
            if r.selected:
                self.camera.frame(*self.scene.bounds(r.selected))
            else:
                self.flash(tr("anatomy.viewer.nothing_selected"))
        elif action == "go_back":                # subir a la parte que contiene la elegida
            parent = (self.card or {}).get("part_of") or []
            if not self.card:
                self.flash(tr("anatomy.viewer.nothing_selected"))
            elif not parent:
                self.flash(tr("anatomy.viewer.no_parent"))
            else:
                self.choose(parent[0]["fma"], frame=True)
                self.flash(tr("anatomy.viewer.parent", name=parent[0].get("label") or parent[0].get("name")))
        elif action == "isolate":
            if r.selected:
                r.isolate = not r.isolate
                r.update_state()
                if r.isolate:
                    self.camera.frame(*self.scene.bounds(r.selected))
                self.flash(tr("anatomy.viewer.isolate_on" if r.isolate else "anatomy.viewer.isolate_off"))
            else:
                self.flash(tr("anatomy.viewer.nothing_selected"))
        elif action in ("mode", "mode_back"):
            r.plain = not r.plain
            r.update_state()
            self.flash(tr("anatomy.viewer.colors_plain" if r.plain else "anatomy.viewer.colors_systems"))
        elif action == "light":
            r.light = not r.light
            settings.save({"light": r.light})
            self.flash(tr("anatomy.viewer.light_on" if r.light else "anatomy.viewer.light_off"))
        elif action == "all_layers":
            self.flash(tr("anatomy.viewer.all_layers" if r.toggle_all() else "anatomy.viewer.no_layers"))
        elif action == "reset":
            self.camera.reset()
            self.flash(tr("anatomy.viewer.reset"))
        elif action == "more":
            self.show_info = not self.show_info
            self.flash(tr("anatomy.viewer.more_on" if self.show_info else "anatomy.viewer.more_off"))
        elif action == "help":
            self.hud.show_help = not self.hud.show_help
        elif action == "fullscreen":
            self.set_fullscreen(not self.fullscreen)
        elif action == "escape":
            if self.concept or self.family:
                self.choose(None)
            else:
                self.close()
        self.dirty = True


def save_selection(fma: str, piece: str | None, body: str = "bodyparts3d"):
    """Para que la consola enseñe la ficha de lo último elegido (Cuerpo humano → 4), del cuerpo
    en el que se eligió."""
    try:
        anatomy.selection_file().write_text(json.dumps({"fma": fma, "piece": piece, "body": body,
                                                        "time": time.time()}), encoding="utf-8")
    except OSError:
        pass

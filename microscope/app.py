"""
La ventana del microscopio: controles, bucle y teclas.

La abre microscope/__main__.py (python -m microscope ATGC...) o la opción 7 de la consola.

Los controles siguen el estándar común de los visores 3D de Relative Developers
(atomicworld/web_assets/controls.json y docs/CONTROLES.md en AtomicWorld): las mismas teclas que
la web, que Átomo en 3D y que Cuerpo humano. Con una proteína es «Proteína 3D»: mismas teclas.
"""
import time

import moderngl
import numpy as np
import pyglet
from pyglet.window import key, mouse

from atomicworld import controls
from microscope.engine import Engine
from microscope.hud import HUD
from ui import settings


class App(pyglet.window.Window):
    def __init__(self, molecule, tr, didactic=True, comparison=None, label="", highlight=None,
                 mode=None):
        self.tr = tr
        # depth_size: el modo plástico usa el búfer de profundidad (las bolas se tapan)
        config = pyglet.gl.Config(double_buffer=True, major_version=3, minor_version=3,
                                  forward_compatible=True, sample_buffers=1, samples=4,
                                  depth_size=24)
        try:
            super().__init__(1600, 900, tr("microscope.title"), resizable=True, config=config)
        except pyglet.window.NoSuchConfigException:
            super().__init__(1600, 900, tr("microscope.title"), resizable=True)
        self.ctx = moderngl.create_context()
        print("GPU:", self.ctx.info["GL_RENDERER"])
        if "Intel" in self.ctx.info["GL_RENDERER"]:
            print(tr("microscope.console.integrated_gpu"))

        if getattr(molecule, "kind", "dna") == "protein":
            for mol in [molecule] + ([comparison.second] if comparison else []):
                print(tr("microscope.console.built_protein", residues=len(mol.sequence),
                         atoms=mol.n_atoms))
        else:
            print(tr("microscope.console.built", pairs=len(molecule.sequence),
                     atoms=molecule.n_atoms))
        self.engine = Engine(self.ctx, molecule, tr, didactic, comparison, label, highlight, mode)
        self.hud = HUD(self.ctx, tr)
        self.hud_timer = 0.0
        self.keys = key.KeyStateHandler()
        self.push_handlers(self.keys)
        viewer = "protein3d" if getattr(molecule, "kind", "dna") == "protein" else "microscope"
        self.keymap = controls.KeyMap(viewer)
        self.light_pass = None            # fondo claro: se crea la primera vez que se usa
        self.set_light(bool(settings.load().get("light")), save=False)
        self._press = None                # (x, y, botón, modificadores, recorrido) al pulsar el ratón
        self._last_click = (0.0, 0, 0)    # para el doble clic
        self.hud.flash(tr("microscope.hud.start"), 0.0, 4.0)
        pyglet.clock.schedule_interval(self.tick, 1 / 144)

    # ------------------------------------------------------------ bucle
    def tick(self, dt):
        dt = min(dt, 0.05)
        k, km, tr, eng = self.keys, self.keymap, self.tr, self.engine
        move = np.array([km.axis(k, "right", "left"), km.axis(k, "up", "down"), km.axis(k, "forward", "back")], dtype=float)
        turbo = km.held(k, "turbo")
        roll = km.axis(k, "roll_left", "roll_right")
        look_x, look_y = km.axis(k, "look_right", "look_left"), km.axis(k, "look_up", "look_down")
        ap = eng.autopilot
        if (move.any() or roll or look_x or look_y) and ap.active:
            ap.cancel()
            self.hud.flash(tr("microscope.autopilot.off"), eng.time, 1.5)
        if roll:
            eng.ship.roll(roll * 1.2 * dt)
        if look_x or look_y:                       # flechas: mover la cámara (→ = mirar a la derecha)
            turn = 420 * dt * (3 if turbo else 1)
            eng.ship.look(look_x * turn, look_y * turn)
        eng.ship.speed_mult = 1.0
        prev_level = eng.level
        eng.update(dt, move, turbo)
        if eng.level is not prev_level:
            entering = eng.level.depth > prev_level.depth
            text = "microscope.hud.entering" if entering else "microscope.hud.leaving"
            self.hud.flash(tr(text, name=eng.level.name), eng.time)
        if ap.message:
            self.hud.flash(ap.message, eng.time, 3.0)
            ap.message = ""
        self.hud_timer -= dt
        if self.hud_timer <= 0:
            self.refresh_hud()

    def refresh_hud(self):
        self.hud_timer = 0.12
        w, h = self.get_framebuffer_size()
        state = self.engine.hud_state(w, h)
        state["speed_mult"] = 5.0 if self.keymap.held(self.keys, "turbo") else 1.0
        self.hud.upload(self.hud.compose(state, w, h, self.engine.time))

    def on_draw(self):
        w, h = self.get_framebuffer_size()
        self.ctx.screen.use()
        if self.light:
            with self.light_pass.scene(w, h):      # la escena se invierte al pasar a la pantalla
                self.engine.render(w, h)
        else:
            self.engine.render(w, h)
        self.hud.draw()

    def set_light(self, on: bool, save: bool = True):
        """B: fondo claro u oscuro (se recuerda en ~/.dnainvent/settings.json, igual que Cuerpo humano)."""
        if on and self.light_pass is None:
            from atomicworld.v3d_desktop import LightBackground
            self.light_pass = LightBackground(self.ctx)
        self.light = on
        self.engine.renderer.light = on
        self.hud.light = on
        if save:
            settings.save({"light": on})

    # ------------------------------------------------------------ entrada (estándar común)
    # Arrastrar: lo que arrastras sigue al ratón. Botón derecho o Mayús: mover. Rueda: acercarse.
    GRAB = 1.0

    def _cancel_autopilot(self):
        ap = self.engine.autopilot
        if ap.active:
            ap.cancel()
            self.hud.flash(self.tr("microscope.autopilot.off"), self.engine.time, 1.5)
            return True
        return False

    def on_mouse_press(self, x, y, button, modifiers):
        self._press = (x, y, button, modifiers, 0.0)

    def on_mouse_drag(self, x, y, dx, dy, buttons, modifiers):
        if self._press:
            px, py, b, m, moved = self._press
            self._press = (px, py, b, m, moved + abs(dx) + abs(dy))
        if buttons & (mouse.RIGHT | mouse.MIDDLE) or modifiers & key.MOD_SHIFT:
            self.engine.pan_by(dx, -dy, self.height)          # pyglet: dy > 0 = hacia arriba
            return
        if self.engine.autopilot.active and abs(dx) + abs(dy) > 2:   # ignorar temblores mínimos
            self._cancel_autopilot()
        if not self.engine.autopilot.active:
            self.engine.ship.look(-dx * self.GRAB, -dy * self.GRAB)

    def on_mouse_release(self, x, y, button, modifiers):
        press, self._press = self._press, None
        if button != mouse.LEFT or not press or press[4] > 6:
            return
        now = time.monotonic()
        t, lx, ly = self._last_click
        if now - t < 0.35 and abs(x - lx) + abs(y - ly) < 20:   # doble clic: entrar
            self._last_click = (0.0, 0, 0)
            self.do_action("go")
        else:
            self._last_click = (now, x, y)

    def on_mouse_scroll(self, x, y, scroll_x, scroll_y):
        if scroll_y:
            self.engine.zoom_by(1.15 ** scroll_y)

    def on_key_press(self, symbol, modifiers):
        action = self.keymap.action(symbol, modifiers)
        if action:
            self.do_action(action)
        if symbol == key.ESCAPE:
            return pyglet.event.EVENT_HANDLED   # Esc lo gestiona do_action, no pyglet

    def do_action(self, action: str):
        tr, eng, flash = self.tr, self.engine, self.hud.flash
        if not self.keymap.available(action):
            flash(tr("microscope.hud.not_here"), eng.time, 1.5)
        elif action in ("go", "go_full"):
            eng.autopilot.dive(eng, full=action == "go_full")
            if eng.autopilot.active:
                flash(eng.autopilot.flash_text(), eng.time, 1.5)
        elif action == "go_back":
            eng.autopilot.ascend(eng)
        elif action == "reset":
            eng.reset_view()
            flash(tr("microscope.hud.reset_done"), eng.time)
        elif action in ("mode", "mode_back"):
            mode = eng.toggle_mode(-1 if action == "mode_back" else 1)
            flash(tr(f"microscope.hud.now_{mode}"), eng.time)
        elif action == "light":
            self.set_light(not self.light)
            flash(tr("microscope.hud.light_on" if self.light else "microscope.hud.light_off"), eng.time)
        elif action == "more":
            self.hud.show_more = not self.hud.show_more
            flash(tr("microscope.hud.more_on" if self.hud.show_more else "microscope.hud.more_off"), eng.time)
        elif action == "help":
            self.hud.show_help = not self.hud.show_help
        elif action == "fullscreen":
            self.set_fullscreen(not self.fullscreen)
        elif action == "escape":
            if not self._cancel_autopilot():
                self.close()
        elif action in ("subshell", "orbital"):
            text = eng.cycle_subshell() if action == "subshell" else eng.cycle_orbital()
            if text is None:
                text = tr("microscope.hud.only_atomic" if action == "subshell" or eng.mode != "atomic"
                          else "microscope.hud.only_p")
            flash(text, eng.time)
        elif action in ("layout", "side"):
            if eng.comparison is None:
                flash(tr("microscope.hud.only_comparing"), eng.time)
            elif action == "layout" and eng.toggle_layout():
                flash(tr("microscope.hud.layout_overlay" if eng.layout == "overlay"
                         else "microscope.hud.layout_split"), eng.time)
            elif action == "side" and eng.switch_side():
                flash(tr("microscope.hud.side", side=eng.view.label), eng.time)
            else:
                flash(tr("microscope.hud.only_at_protein"), eng.time)
        self.refresh_hud()

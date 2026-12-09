"""Water resistojet propulsion module for a 3U CubeSat (PC/104 stack).

Flow: spring-piston tank -> M5 barb -> silicone tube -> 12 V mini solenoid
valve -> silicone tube -> 316L printed vaporizer (helical channel around a
40 W cartridge heater) -> 1.0 mm V6-type nozzle, firing along -Z.

Structure: the tank cup is clamped between two PC/104-outline plates
(base plate below, lid above) by the stack's M3 rods. The vaporizer hangs
under the base plate on PEEK standoffs; the valve is tied to the base plate.

Coordinates: X/Y are the PC/104 board frame of `pc104_template` (spacelab
eps2 origin, bottom-left of the board). Z = 0 is the underside of the base
plate, +Z towards the rest of the stack.
"""

import importlib.util
import math
from dataclasses import dataclass
from pathlib import Path
from types import ModuleType

import build123d as bd
from build123d_ease import show
from loguru import logger

MINZ = (bd.Align.CENTER, bd.Align.CENTER, bd.Align.MIN)
G0 = 9.80665
MIN_INTERFERENCE_VOLUME = 1e-3  # mm^3, below this is numerical noise
MIN_WALL = 1.2  # mm, SLM 316L min is ~0.8

# Densities (g/mm^3) for the mass estimate.
AL, SS, POM, BRASS = 2.70e-3, 7.95e-3, 1.41e-3, 8.5e-3


def _load_pc104(name: str) -> ModuleType:
    """Load ../pc104_template/cad/<name>.py by path (avoids `cad` clash)."""
    path = Path(__file__).parents[2] / "pc104_template" / "cad" / f"{name}.py"
    spec = importlib.util.spec_from_file_location(f"pc104_{name}", path)
    assert spec is not None
    assert spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


_OUTLINE = _load_pc104("eps2_outline")


def board_outline() -> bd.Face:
    """PC/104 board outline face (same as pc104_template.board_outline)."""
    face = bd.Face(bd.Wire.make_polygon(_OUTLINE.PROFILE_MM))
    return bd.offset(
        face, _OUTLINE.PROFILE_INSET_MM, kind=bd.Kind.INTERSECTION
    ).face()


@dataclass
class Spec:
    """Specification for the resistojet module."""

    # ---- PC/104 stack (from pc104_template/cad/pc104_pcb.py) ----
    mount_holes: tuple[tuple[float, float], ...] = (
        (3.125, 4.879),
        (88.800, 7.379),
        (88.791, 81.058),
        (3.125, 84.904),
    )
    rod_nut_radius: float = 3.2  # M3 nut, across corners / 2

    # ---- Holes ----
    m3_clearance: float = 3.4
    m3_tap_drill: float = 2.5
    m5_tap_drill: float = 4.2
    m6_tap_drill: float = 5.0

    # ---- Propellant and feed pressure ----
    water_volume: float = 1.0e6  # mm^3 (1.0 L)
    p_feed_min: float = 0.025  # MPa, spring pressure with the tank empty
    t_chamber: float = 523.0  # K, vaporizer outlet steam temperature
    heater_power: float = 40.0  # W, cartridge rating (worst case flow)
    nozzle_throat_d: float = 1.0  # COTS V6 nozzle bore

    # ---- Tank (cup, piston, spring) ----
    tank_od: float = 88.0
    tank_id: float = 84.0  # honed/fine-bored, O-ring running surface
    tank_floor: float = 6.0
    port_out_xy: tuple[float, float] = (30.0, 20.0)  # outlet, from centre
    port_fill_xy: tuple[float, float] = (-30.0, 20.0)  # fill/drain port
    piston_face: float = 8.0  # solid face, carries the O-ring groove
    piston_height: float = 30.0  # face + guide skirt (anti-cocking)
    piston_wall: float = 3.0  # skirt wall
    piston_diametral_clearance: float = 0.1
    oring_id: float = 78.0  # COTS 78 x 3 EPDM
    oring_cs: float = 3.0
    gland_depth: float = 2.4  # 20 % squeeze
    groove_width: float = 4.0
    groove_z: float = 2.0  # from piston face bottom
    spring_wire: float = 4.5
    spring_mean_d: float = 72.0
    spring_active: int = 11
    spring_shear_modulus: float = 69000.0  # MPa, SS302
    spring_uts: float = 1520.0  # MPa, A313 302 wire at 4.5 mm
    spring_full_margin: float = 5.0  # length above solid, tank full

    # ---- Plates ----
    base_t: float = 5.0
    base_pocket_depth: float = 1.5  # locates the cup
    base_pocket_clearance: float = 0.6  # on diameter
    fitting_clearance_d: float = 11.0  # M5 fitting hex (8 AF) passes
    lid_t: float = 5.0
    lid_spigot_h: float = 4.0
    lid_spigot_clearance: float = 0.2  # on diameter
    vent_d: float = 2.0
    tie_slot: tuple[float, float] = (2.5, 5.0)

    # ---- Vaporizer (316L SLM) ----
    vap_r: float = 14.0
    vap_h: float = 44.0
    helix_r: float = 10.0
    helix_pitch: float = 4.0
    helix_turns: int = 5
    helix_z0: float = 14.0
    channel_d: float = 2.0
    nozzle_hole_depth: float = 8.0
    heater_bore_d: float = 6.2  # 6 mm cartridge + thermal paste
    heater_bore_depth: float = 22.0
    thermistor_xy: tuple[float, float] = (-6.0, 0.0)
    thermistor_bore_d: float = 3.2  # 3 mm cartridge thermistor
    thermistor_bore_depth: float = 16.0
    grub_z: float = 37.0
    inlet_od: float = 7.0  # thin-wall thermal standoff to the M5 port
    inlet_len: float = 14.0  # beyond the block surface
    port_depth: float = 6.0
    tab_hole_y: float = 19.0
    tab_width: float = 10.0
    tab_t: float = 4.0
    standoff_len: float = 10.0  # PEEK, base plate -> vaporizer tabs

    # ---- COTS envelopes ----
    heater_d: float = 6.0
    heater_l: float = 20.0
    thermistor_d: float = 3.0
    thermistor_l: float = 15.0
    nozzle_thread_l: float = 7.0
    nozzle_hex_af: float = 7.0
    nozzle_hex_h: float = 3.0
    nozzle_tip_h: float = 2.5
    fitting_hex_af: float = 8.0
    fitting_hex_h: float = 4.0
    fitting_thread_l: float = 4.5
    barb_d: float = 4.0
    barb_l: float = 10.0
    standoff_af: float = 5.5
    # Generic 12 V mini NC water solenoid, inline barbs. Nominal listing
    # envelope: measure the bought part and update these three.
    valve_body: tuple[float, float, float] = (28.0, 18.0, 18.0)
    valve_xy: tuple[float, float] = (10.0, -33.5)  # from centre
    valve_gap: float = 3.0  # under the base plate (tie wraps)

    def __post_init__(self) -> None:
        """Post initialization checks."""
        bb = board_outline().bounding_box()
        self.centre = (bb.center().X, bb.center().Y)
        half = min(bb.size.X, bb.size.Y) / 2
        assert self.tank_od / 2 < half, "Tank wider than the board outline"
        for x, y in self.mount_holes:
            d = math.dist((x, y), self.centre)
            assert d > self.tank_od / 2 + self.rod_nut_radius, (x, y)

        # O-ring: stretched onto the groove root, 10-25 % squeeze.
        root = self.tank_id - 2 * self.gland_depth
        assert 1.0 < root / self.oring_id < 1.05  # noqa: PLR2004
        squeeze = 1 - self.gland_depth / self.oring_cs
        assert 0.10 <= squeeze <= 0.25, squeeze  # noqa: PLR2004
        assert root / 2 - self.piston_inner_r > 0.0, "Groove cuts the skirt"
        assert self.groove_z + self.groove_width < self.piston_face

        # Spring fits inside the skirt and stays under 45 % UTS.
        assert self.spring_mean_d + self.spring_wire < 2 * self.piston_inner_r
        assert self.spring_shear_stress < 0.45 * self.spring_uts, (
            self.spring_shear_stress
        )

        # Feed pressure must beat the vaporizer pressure at full power.
        assert self.p_feed_min > 1.5 * self.p_chamber, self.p_chamber

        # Vaporizer walls.
        hr, c = self.helix_r, self.channel_d / 2
        tx, ty = self.thermistor_xy
        tr = math.hypot(tx, ty)
        assert (
            tr - self.thermistor_bore_d / 2 - self.heater_bore_d / 2
            >= MIN_WALL
        )
        assert hr - c - (tr + self.thermistor_bore_d / 2) >= MIN_WALL
        assert self.vap_r - (hr + c) >= 2.0  # noqa: PLR2004
        assert self.helix_pitch - self.channel_d >= 1.5  # noqa: PLR2004
        assert self.vap_h - self.heater_bore_depth > self.helix_z0 + c
        assert self.grub_z - 1.5 > self.helix_top + c
        assert self.grub_z + 1.5 < self.vap_h - self.tab_t

    # ---- Derived ----
    @property
    def bore_area(self) -> float:
        """Piston area (mm^2)."""
        return math.pi * self.tank_id**2 / 4

    @property
    def stroke(self) -> float:
        """Piston travel for the full water load (mm)."""
        return self.water_volume / self.bore_area

    @property
    def piston_inner_r(self) -> float:
        """Skirt inner radius."""
        return (
            self.tank_id - self.piston_diametral_clearance
        ) / 2 - self.piston_wall

    @property
    def spring_rate(self) -> float:
        """Spring rate (N/mm)."""
        return (
            self.spring_shear_modulus
            * self.spring_wire**4
            / (8 * self.spring_mean_d**3 * self.spring_active)
        )

    @property
    def spring_solid(self) -> float:
        """Solid length, closed and ground ends."""
        return (self.spring_active + 2) * self.spring_wire

    @property
    def spring_len_full(self) -> float:
        """Spring length with the tank full."""
        return self.spring_solid + self.spring_full_margin

    @property
    def spring_free(self) -> float:
        """Free length giving p_feed_min with the tank empty."""
        f_empty = self.p_feed_min * self.bore_area
        return self.spring_len_full + self.stroke + f_empty / self.spring_rate

    @property
    def spring_force_full(self) -> float:
        """Spring force with the tank full (N)."""
        return self.spring_rate * (self.spring_free - self.spring_len_full)

    @property
    def spring_shear_stress(self) -> float:
        """Wahl-corrected shear stress at full tank (MPa)."""
        c = self.spring_mean_d / self.spring_wire
        wahl = (4 * c - 1) / (4 * c - 4) + 0.615 / c
        return (
            wahl
            * 8
            * self.spring_force_full
            * self.spring_mean_d
            / (math.pi * self.spring_wire**3)
        )

    @property
    def steam_energy(self) -> float:
        """Energy to take water at 20 C to steam at t_chamber (J/g)."""
        return 4.18 * 80 + 2257 + 2.0 * (self.t_chamber - 373)

    @property
    def mdot_max(self) -> float:
        """Flow at full heater power (kg/s)."""
        return self.heater_power / self.steam_energy * 1e-3

    @property
    def c_star(self) -> float:
        """Characteristic velocity of steam (m/s), gamma 1.33."""
        g, r = 1.33, 461.5
        gam = math.sqrt(g) * (2 / (g + 1)) ** ((g + 1) / (2 * (g - 1)))
        return math.sqrt(r * self.t_chamber) / gam

    @property
    def p_chamber(self) -> float:
        """Vaporizer pressure at full flow (MPa)."""
        at = math.pi * (self.nozzle_throat_d * 1e-3) ** 2 / 4
        return self.mdot_max * self.c_star / at * 1e-6

    @property
    def cup_height(self) -> float:
        """Overall tank cup height."""
        return (
            self.tank_floor
            + self.stroke
            + self.piston_face
            + self.spring_len_full
            + self.lid_spigot_h
        )

    @property
    def cup_z(self) -> float:
        """Z of the cup's bottom face (sits in the base plate pocket)."""
        return self.base_t - self.base_pocket_depth

    @property
    def helix_top(self) -> float:
        """Vaporizer-local Z of the helix's upper end."""
        return self.helix_z0 + self.helix_turns * self.helix_pitch

    @property
    def vap_z(self) -> float:
        """Z of the vaporizer's bottom face."""
        return -self.standoff_len - self.vap_h


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _drill(
    start: tuple[float, float, float],
    direction: tuple[float, float, float],
    diameter: float,
    depth: float,
    overshoot: float = 1.0,
) -> bd.Part | bd.Compound:
    """Cylindrical hole tool from `start` going `depth` along `direction`."""
    d = bd.Vector(direction).normalized()
    plane = bd.Plane(origin=bd.Vector(start) - d * overshoot, z_dir=d)
    return bd.Cylinder(diameter / 2, depth + overshoot, align=MINZ).moved(
        plane.location
    )


def _hex(af: float, h: float) -> bd.Part | bd.Compound:
    return bd.extrude(bd.RegularPolygon(af / math.sqrt(3), 6), h)


def _helix_sweep(
    r: float, pitch: float, height: float, d: float
) -> bd.Part | bd.Compound:
    path = bd.Helix(pitch, height, r)
    prof = bd.Plane(origin=path @ 0, z_dir=path % 0) * bd.Circle(d / 2)
    return bd.Part(bd.sweep(prof, path=path, is_frenet=True))


def _plate(spec: Spec, t: float) -> bd.Part | bd.Compound:
    """PC/104-outline plate with the stack rod holes."""
    p = bd.extrude(board_outline(), t)
    for x, y in spec.mount_holes:
        p -= _drill((x, y, t), (0, 0, -1), spec.m3_clearance, t + 1)
    return p


# ---------------------------------------------------------------------------
# Custom parts (placed in assembly position)
# ---------------------------------------------------------------------------


def base_plate(spec: Spec) -> bd.Part | bd.Compound:
    """Make the base plate: carries the cup, vaporizer and valve."""
    cx, cy = spec.centre
    t = spec.base_t
    p = _plate(spec, t)
    pocket = spec.tank_od + spec.base_pocket_clearance
    p -= bd.Pos(cx, cy, spec.cup_z) * bd.Cylinder(pocket / 2, 10, align=MINZ)
    for dx, dy in (spec.port_out_xy, spec.port_fill_xy):
        p -= _drill(
            (cx + dx, cy + dy, t), (0, 0, -1), spec.fitting_clearance_d, t
        )
    for s in (-1, 1):
        p -= _drill(
            (cx, cy + s * spec.tab_hole_y, t), (0, 0, -1), spec.m3_clearance, t
        )
    # Tie-wrap slots either side of the valve.
    vx, vy = cx + spec.valve_xy[0], cy + spec.valve_xy[1]
    sw, sl = spec.tie_slot
    for sx in (-1, 1):
        for sy in (-1, 1):
            p -= bd.Pos(
                vx + sx * 8, vy + sy * (spec.valve_body[1] / 2 + 2), t / 2
            ) * bd.Box(sl, sw, t + 2)
    return p


def tank_cup(spec: Spec) -> bd.Part | bd.Compound:
    """Tank cup: turned tube with integral floor and two M5 ports."""
    cx, cy = spec.centre
    h = spec.cup_height
    p = bd.Cylinder(spec.tank_od / 2, h, align=MINZ)
    p -= bd.Pos(0, 0, spec.tank_floor) * bd.Cylinder(
        spec.tank_id / 2, h, align=MINZ
    )
    for x, y in (spec.port_out_xy, spec.port_fill_xy):
        p -= _drill((x, y, 0), (0, 0, 1), spec.m5_tap_drill, spec.tank_floor)
    return bd.Pos(cx, cy, spec.cup_z) * p


def tank_lid(spec: Spec) -> bd.Part | bd.Compound:
    """Lid: stack plate with a spigot that pilots in the bore, vented."""
    cx, cy = spec.centre
    z = spec.cup_z + spec.cup_height
    p = bd.Part(None)
    p += bd.Pos(0, 0, z) * _plate(spec, spec.lid_t)
    spig = (spec.tank_id - spec.lid_spigot_clearance) / 2
    p += bd.Pos(cx, cy, z - spec.lid_spigot_h) * bd.Cylinder(
        spig, spec.lid_spigot_h, align=MINZ
    )
    vx = spec.port_out_xy[0]
    p -= _drill(
        (cx + vx, cy, z + spec.lid_t),
        (0, 0, -1),
        spec.vent_d,
        spec.lid_t + spec.lid_spigot_h,
    )
    return p


def piston(spec: Spec, water_volume: float) -> bd.Part | bd.Compound:
    """POM piston: O-ring face plus guide skirt, spring sits inside."""
    cx, cy = spec.centre
    r = (spec.tank_id - spec.piston_diametral_clearance) / 2
    p = bd.Cylinder(r, spec.piston_height, align=MINZ)
    p -= bd.Pos(0, 0, spec.piston_face) * bd.Cylinder(
        spec.piston_inner_r, spec.piston_height, align=MINZ
    )
    root = spec.tank_id / 2 - spec.gland_depth
    p -= bd.Pos(0, 0, spec.groove_z) * (
        bd.Cylinder(r + 1, spec.groove_width, align=MINZ)
        - bd.Cylinder(root, spec.groove_width, align=MINZ)
    )
    z = spec.cup_z + spec.tank_floor + water_volume / spec.bore_area
    return bd.Pos(cx, cy, z) * p


def vaporizer(spec: Spec) -> bd.Part | bd.Compound:
    """316L SLM vaporizer: helical channel around the cartridge heater."""
    cx, cy = spec.centre
    r, h, hr, cd = spec.vap_r, spec.vap_h, spec.helix_r, spec.channel_d
    z0, z1 = spec.helix_z0, spec.helix_top

    p = bd.Cylinder(r, h, align=MINZ)
    # Mounting tabs (stadium) on +/-Y at the top face.
    p += bd.Pos(0, 0, h - spec.tab_t) * bd.extrude(
        bd.SlotCenterToCenter(2 * spec.tab_hole_y, spec.tab_width, 90),
        spec.tab_t,
    )
    # Thin-wall inlet standoff along +X (keeps the M5 port cool).
    p += bd.Pos(r - 2, 0, z1) * bd.Cylinder(
        spec.inlet_od / 2, spec.inlet_len + 2, rotation=(0, 90, 0), align=MINZ
    )

    # Flow path: nozzle <- axial <- radial collector <- helix <- inlet.
    p -= _drill(
        (0, 0, 0), (0, 0, 1), spec.m6_tap_drill, spec.nozzle_hole_depth
    )
    p -= _drill(
        (0, 0, spec.nozzle_hole_depth),
        (0, 0, 1),
        cd,
        z0 - spec.nozzle_hole_depth,
    )
    p -= _drill((0, 0, z0), (1, 0, 0), cd, hr, overshoot=0)
    p -= bd.Pos(0, 0, z0) * _helix_sweep(hr, spec.helix_pitch, z1 - z0, cd)
    end = r + spec.inlet_len
    p -= _drill((hr, 0, z1), (1, 0, 0), cd, end - hr, overshoot=0)
    p -= _drill((end, 0, z1), (-1, 0, 0), spec.m5_tap_drill, spec.port_depth)

    # Heater and thermistor bores, M3 grub screws, tab holes.
    p -= _drill(
        (0, 0, h), (0, 0, -1), spec.heater_bore_d, spec.heater_bore_depth
    )
    tx, ty = spec.thermistor_xy
    p -= _drill(
        (tx, ty, h),
        (0, 0, -1),
        spec.thermistor_bore_d,
        spec.thermistor_bore_depth,
    )
    p -= _drill((0, -r, spec.grub_z), (0, 1, 0), spec.m3_tap_drill, r)
    p -= _drill((-r, 0, spec.grub_z), (1, 0, 0), spec.m3_tap_drill, r + tx)
    for s in (-1, 1):
        p -= _drill(
            (0, s * spec.tab_hole_y, h), (0, 0, -1), spec.m3_clearance, 5
        )
    return bd.Pos(cx, cy, spec.vap_z) * p


# ---------------------------------------------------------------------------
# COTS parts (simplified envelopes for fit; threads at tap-drill diameter)
# ---------------------------------------------------------------------------


def spring(spec: Spec) -> bd.Part | bd.Compound:
    """Compression spring at its full-tank length."""
    cx, cy = spec.centre
    d, length = spec.spring_wire, spec.spring_len_full
    n = spec.spring_active + 2
    coil = _helix_sweep(
        spec.spring_mean_d / 2, (length - d) / n, length - d, d
    )
    z = spec.cup_z + spec.tank_floor + spec.stroke + spec.piston_face
    return bd.Pos(cx, cy, z + d / 2) * coil


def oring(spec: Spec) -> bd.Part | bd.Compound:
    """Piston O-ring, drawn at gland depth (squeezed)."""
    cx, cy = spec.centre
    root = spec.tank_id / 2 - spec.gland_depth
    z = (
        spec.cup_z
        + spec.tank_floor
        + spec.stroke
        + spec.groove_z
        + spec.groove_width / 2
    )
    g = spec.gland_depth / 2
    return bd.Pos(cx, cy, z) * bd.Torus(root + g, g)


def heater(spec: Spec) -> bd.Part | bd.Compound:
    """12 V 40 W cartridge heater, sitting on its bore floor."""
    cx, cy = spec.centre
    z = spec.vap_z + spec.vap_h - spec.heater_bore_depth
    return bd.Pos(cx, cy, z) * bd.Cylinder(
        spec.heater_d / 2, spec.heater_l, align=MINZ
    )


def thermistor(spec: Spec) -> bd.Part | bd.Compound:
    """3 x 15 mm cartridge thermistor, sitting on its bore floor."""
    cx, cy = spec.centre
    tx, ty = spec.thermistor_xy
    z = spec.vap_z + spec.vap_h - spec.thermistor_bore_depth
    return bd.Pos(cx + tx, cy + ty, z) * bd.Cylinder(
        spec.thermistor_d / 2, spec.thermistor_l, align=MINZ
    )


def nozzle(spec: Spec) -> bd.Part | bd.Compound:
    """M6 V6-type nozzle, hex seated on the vaporizer's bottom face."""
    cx, cy = spec.centre
    p = bd.Cylinder(spec.m6_tap_drill / 2, spec.nozzle_thread_l, align=MINZ)
    p += bd.Pos(0, 0, -spec.nozzle_hex_h) * _hex(
        spec.nozzle_hex_af, spec.nozzle_hex_h
    )
    p += bd.Pos(0, 0, -spec.nozzle_hex_h) * bd.Cone(
        1.0,
        spec.nozzle_hex_af / 2,
        spec.nozzle_tip_h,
        align=(bd.Align.CENTER, bd.Align.CENTER, bd.Align.MAX),
    )
    p -= _drill(
        (0, 0, -spec.nozzle_hex_h - spec.nozzle_tip_h),
        (0, 0, 1),
        spec.nozzle_throat_d,
        20,
    )
    return bd.Pos(cx, cy, spec.vap_z) * p


def barb_fitting(
    spec: Spec, origin: bd.Vector, out: bd.Vector
) -> bd.Part | bd.Compound:
    """M5 male -> 4 mm hose barb; `origin` on the port face, `out` away."""
    p = bd.Part(None)
    p += _hex(spec.fitting_hex_af, spec.fitting_hex_h)
    p += bd.Pos(0, 0, -spec.fitting_thread_l) * bd.Cylinder(
        spec.m5_tap_drill / 2, spec.fitting_thread_l, align=MINZ
    )
    p += bd.Pos(0, 0, spec.fitting_hex_h) * bd.Cylinder(
        spec.barb_d / 2, spec.barb_l, align=MINZ
    )
    p -= _drill((0, 0, -spec.fitting_thread_l), (0, 0, 1), 2.0, 30)
    return p.moved(bd.Plane(origin=origin, z_dir=out).location)


def fill_plug(spec: Spec) -> bd.Part | bd.Compound:
    """M5 blanking plug with O-ring, in the fill port."""
    cx, cy = spec.centre
    dx, dy = spec.port_fill_xy
    p = bd.Part(None)
    p += _hex(spec.fitting_hex_af, 3)
    p += bd.Pos(0, 0, -spec.fitting_thread_l) * bd.Cylinder(
        spec.m5_tap_drill / 2, spec.fitting_thread_l, align=MINZ
    )
    return p.moved(
        bd.Plane(
            origin=(cx + dx, cy + dy, spec.cup_z), z_dir=(0, 0, -1)
        ).location
    )


def peek_standoffs(spec: Spec) -> list[bd.Part | bd.Compound]:
    """M3 F-F hex standoffs, base plate -> vaporizer tabs."""
    cx, cy = spec.centre
    s = _hex(spec.standoff_af, spec.standoff_len) - bd.Cylinder(
        spec.m3_tap_drill / 2, 3 * spec.standoff_len
    )
    return [
        bd.Pos(cx, cy + k * spec.tab_hole_y, -spec.standoff_len) * s
        for k in (-1, 1)
    ]


def valve(spec: Spec) -> bd.Part | bd.Compound:
    """Make the generic 12 V mini NC solenoid valve envelope, along X."""
    cx, cy = spec.centre
    lx, ly, lz = spec.valve_body
    p = bd.Box(lx, ly, lz)
    for s in (-1, 1):
        p += bd.Pos(s * lx / 2, 0, 0) * bd.Cylinder(
            spec.barb_d / 2,
            spec.barb_l,
            rotation=(0, s * 90, 0),
            align=MINZ,
        )
    vx, vy = spec.valve_xy
    return bd.Pos(cx + vx, cy + vy, -spec.valve_gap - lz / 2) * p


# ---------------------------------------------------------------------------
# Assembly
# ---------------------------------------------------------------------------

JLCCNC_AL = "JLCCNC CNC, Al 6061-T6, clear anodize"


def _tag(
    p: bd.Part | bd.Compound, label: str, make: str, color: str, density: float
) -> bd.Part | bd.Compound:
    p.label = f"{label} | {make}"
    p.color = bd.Color(color)
    logger.info(f"{label:<22} {p.volume * density:7.1f} g  ({make})")
    return p


def assembly(spec: Spec) -> bd.Compound:
    """Build the module (full tank) as labelled custom and COTS groups."""
    cx, cy = spec.centre
    ox, oy = spec.port_out_xy
    inlet = bd.Vector(
        cx + spec.vap_r + spec.inlet_len, cy, spec.vap_z + spec.helix_top
    )

    custom = [
        _tag(
            base_plate(spec),
            "base_plate",
            f"{JLCCNC_AL}, 5 mm plate",
            "silver",
            AL,
        ),
        _tag(
            tank_cup(spec),
            "tank_cup",
            "JLCCNC CNC turned, Al 6061-T6, bore Ra<=0.8, clear anodize",
            "lightgray",
            AL,
        ),
        _tag(
            tank_lid(spec),
            "tank_lid",
            f"{JLCCNC_AL}, 5 mm plate+spigot",
            "silver",
            AL,
        ),
        _tag(
            piston(spec, spec.water_volume),
            "piston",
            "JLCCNC CNC turned, POM-C (Delrin)",
            "white",
            POM,
        ),
        _tag(
            vaporizer(spec),
            "vaporizer",
            "JLC3DP SLM 316L, as-printed, tap M6/M5/M3 after",
            "dimgray",
            SS,
        ),
    ]
    cots = [
        _tag(
            spring(spec),
            "spring",
            f"Custom-wound compression spring, SS302, "
            f"d{spec.spring_wire} x OD"
            f"{spec.spring_mean_d + spec.spring_wire:.1f} x L0 "
            f"{spec.spring_free:.0f} mm, {spec.spring_active + 2} coils "
            "closed+ground",
            "steelblue",
            SS,
        ),
        _tag(
            oring(spec),
            "piston_oring",
            f"COTS O-ring {spec.oring_id:.0f} x {spec.oring_cs:.0f} EPDM 70",
            "black",
            1.2e-3,
        ),
        _tag(
            valve(spec),
            "solenoid_valve",
            "COTS 12 V DC mini 2-way NC water solenoid valve, "
            "direct-acting, 4 mm barbs",
            "darkred",
            2.0e-3,
        ),
        _tag(
            heater(spec),
            "cartridge_heater",
            "COTS 12 V 40 W cartridge heater 6 x 20 mm",
            "orange",
            SS,
        ),
        _tag(
            thermistor(spec),
            "thermistor",
            "COTS 100k NTC cartridge thermistor 3 x 15 mm (104NT-4)",
            "yellow",
            SS,
        ),
        _tag(
            nozzle(spec),
            "nozzle",
            f"COTS V6-type M6 nozzle {spec.nozzle_throat_d} mm, stainless",
            "gold",
            SS,
        ),
        _tag(
            barb_fitting(
                spec,
                bd.Vector(cx + ox, cy + oy, spec.cup_z),
                bd.Vector(0, 0, -1),
            ),
            "tank_outlet_fitting",
            "COTS M5 male -> 4 mm hose barb, straight, brass",
            "goldenrod",
            BRASS,
        ),
        _tag(
            barb_fitting(spec, inlet, bd.Vector(1, 0, 0)),
            "vaporizer_inlet_fitting",
            "COTS M5 male -> 4 mm hose barb, straight, brass",
            "goldenrod",
            BRASS,
        ),
        _tag(
            fill_plug(spec),
            "fill_plug",
            "COTS M5 blanking plug with O-ring, brass",
            "goldenrod",
            BRASS,
        ),
        *[
            _tag(
                s,
                f"peek_standoff_{i}",
                f"COTS M3 x {spec.standoff_len:.0f} hex standoff F-F, PEEK",
                "tan",
                1.3e-3,
            )
            for i, s in enumerate(peek_standoffs(spec))
        ],
    ]
    water = spec.water_volume * 1e-3
    logger.info(f"{'water':<22} {water:7.1f} g")
    return bd.Compound(
        label="resistojet_module",
        children=[
            bd.Compound(label="custom_parts", children=custom),
            bd.Compound(label="cots_parts", children=cots),
        ],
    )


def check_interference(asm: bd.Compound) -> int:
    """Log and count overlaps between any two parts."""
    parts = [p for g in asm.children for p in g.children]
    hits = 0
    for i, a in enumerate(parts):
        ba = a.bounding_box()
        for b in parts[i + 1 :]:
            bb = b.bounding_box()
            if any(
                tuple(ba.min)[k] > tuple(bb.max)[k]
                or tuple(bb.min)[k] > tuple(ba.max)[k]
                for k in range(3)
            ):
                continue
            v = a.intersect(b)
            vol = sum(s.volume for s in v.solids()) if v is not None else 0.0
            if vol > MIN_INTERFERENCE_VOLUME:
                hits += 1
                logger.warning(f"Overlap {a.label} x {b.label}: {vol:.3f}")
    return hits


def log_sizing(spec: Spec, asm: bd.Compound) -> None:
    """Print the numbers the design rests on."""
    bb = asm.bounding_box()
    mdot = spec.mdot_max
    cf = 1.25  # sonic orifice into vacuum, gamma 1.33 (approx.)
    isp = spec.c_star * cf / G0
    logger.info(
        f"Stroke {spec.stroke:.1f} mm, cup height {spec.cup_height:.1f} mm, "
        f"module height {bb.size.Z:.1f} mm "
        f"(Z {bb.min.Z:.1f} .. {bb.max.Z:.1f})"
    )
    logger.info(
        f"Spring k {spec.spring_rate:.2f} N/mm, L0 {spec.spring_free:.0f} mm,"
        f" solid {spec.spring_solid:.1f} mm, full-tank force "
        f"{spec.spring_force_full:.0f} N, tau {spec.spring_shear_stress:.0f}"
        f" MPa ({spec.spring_shear_stress / spec.spring_uts:.0%} UTS)"
    )
    p_full = spec.spring_force_full / spec.bore_area
    logger.info(
        f"Feed pressure {p_full * 10:.2f} bar (full) -> "
        f"{spec.p_feed_min * 10:.2f} bar (empty); vaporizer "
        f"{spec.p_chamber * 10:.2f} bar at {spec.heater_power:.0f} W"
    )
    logger.info(
        f"At {spec.heater_power:.0f} W: {mdot * 1e6:.1f} mg/s, "
        f"Isp ~{isp:.0f} s, thrust ~{mdot * isp * G0 * 1e3:.1f} mN "
        "(ideal, no heat loss)"
    )


if __name__ == "__main__":
    spec = Spec()
    asm = assembly(spec)
    log_sizing(spec, asm)
    hits = check_interference(asm)
    assert hits == 0, f"{hits} interferences"
    logger.success("No interferences between parts")

    custom = {p.label.split(" |")[0]: p for p in asm.children[0].children}
    show(asm)

    (export_folder := Path(__file__).parent.with_name("build")).mkdir(
        exist_ok=True
    )
    bd.export_step(asm, str(export_folder / "resistojet_module.step"))
    # Custom parts one file each, for ordering. Detach them first: STEP
    # export fails for a shape that still has a parent in the tree.
    for name, part in custom.items():
        part.parent = None
        assert isinstance(part, bd.Part | bd.Solid | bd.Compound), (
            f"{name} is not an expected type ({type(part)})"
        )
        if not part.is_manifold:
            logger.warning(f'Part "{name}" is not manifold')

        bd.export_stl(part, str(export_folder / f"{name}.stl"))
        bd.export_step(part, str(export_folder / f"{name}.step"))

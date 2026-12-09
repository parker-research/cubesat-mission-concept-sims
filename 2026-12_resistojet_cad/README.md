# Water Resistojet Module, 3U (2026-12)

build123d (algebra mode) concept for a ~1 L water resistojet in a generic 3U CubeSat with a
PC/104 rod stack. From the [build123d-cad-template](https://github.com/KilowattSynthesis/build123d-cad-template).
Board outline and stack holes come from `../pc104_template` (the eps2 reference board), loaded at run time.

```sh
uv sync
CI=1 uv run python cad/resistojet.py   # -> build/*.step|stl; drop CI=1 to view in OCP
```

The script checks the sizing (spring stress, O-ring squeeze, feed pressure > vaporizer pressure, SLM
wall thicknesses), checks every part pair for interference, and logs part masses. The assembly STEP
(`build/resistojet_module.step`) is a labelled tree: `custom_parts` / `cots_parts`. Each part's
label is `name | how it's made`.

## How it works

Spring-pushed piston tank → M5 barb → silicone tube → 12 V mini NC solenoid valve → silicone tube →
316L printed vaporizer (5-turn Ø2 mm helical channel around a 40 W cartridge heater) → 1.0 mm
V6-type nozzle, firing along −Z through the centre of the board footprint.

The tank cup is clamped between the base plate and the lid by the stack's M3 rods, so the cup
doubles as the stack spacer. The spring side of the piston is vented, so it never traps a gas load.

| | |
|---|---|
| Water | 1.0 L (piston stroke 180 mm in an Ø84 bore) |
| Feed pressure | 0.53 bar full → 0.25 bar empty (blowdown) |
| Vaporizer pressure | 0.13 bar at 40 W (so the feed stays ≥ 1.9× above it) |
| Performance (ideal) | 40 W → 13.8 mg/s, Isp ~93 s, ~12.6 mN |
| Module height | 330 mm (nozzle tip at Z −59.5 to lid top at +270.4) |
| Dry mass | ~1.42 kg (spring 372 g, tank cup 472 g) |

## Parts

| Part | Make | Notes for ordering |
|---|---|---|
| `tank_cup` | JLCCNC turned, 6061-T6, clear anodize | Bore Ø84 H8, Ra ≤ 0.8 µm (O-ring surface). 2× M5 tapped through the floor (STEP shows Ø4.2 tap drill). |
| `piston` | JLCCNC turned, POM-C | Ø83.9; groove root Ø79.2 × 4.0 wide. |
| `tank_lid` | JLCCNC milled, 6061-T6, clear anodize | Spigot Ø83.8 pilots into the bore; Ø2 vent hole. |
| `base_plate` | JLCCNC milled, 6061-T6, clear anodize | Ø88.6 × 1.5 locating pocket; 2× Ø11 fitting holes, 2× M3 clearance holes for the PEEK standoffs, 4 tie-wrap slots. |
| `vaporizer` | JLC3DP SLM 316L | Tap after printing: M6×1 nozzle (Ø5.0, 8 deep), M5 inlet (Ø4.2, 6 deep), 2× M3 grub holes (Ø2.5). Ask JLC3DP to clear the powder from the 315 mm Ø2 helical channel. |
| spring | Custom-wound (any spring shop) | SS302, wire 4.5, OD 76.5, L0 405, 13 total coils (11 active), ends closed and ground. 0.86 N/mm. |
| O-ring | COTS | 78 × 3 EPDM 70A. Grease it with vacuum-rated grease (Krytox). |
| solenoid valve | COTS | Generic 12 V DC mini 2-way NC water valve, direct-acting (it must open at 0 bar ΔP), inline ~4 mm barbs, rated ≥ 1 bar. **The CAD body (28×18×18) is nominal: measure the one you buy and update `valve_body`.** |
| heater | COTS | 12 V 40 W cartridge, 6 × 20 mm (3D-printer part). |
| thermistor | COTS | 100k NTC cartridge, 3 × 15 mm (104NT-4, rated to 300 °C). |
| nozzle | COTS | V6-type M6, 1.0 mm, stainless steel. |
| fittings | COTS | 2× M5 male → 4 mm hose barb (brass); 1× M5 blanking plug with O-ring (fill port). |
| standoffs | COTS | 2× M3 × 10 hex F-F, PEEK (thermal break). |
| not modelled | COTS | ~150 mm silicone tube 3 × 5, 2× M3 × 4 stainless grub screws, M3 screws/nuts, stack rods, tie wraps, thermal paste. |

## Assembly and fill

1. Put the piston (O-ring greased) all the way down onto the floor. Drop in the spring, put the lid
   on, and draw it down evenly on the stack rods. That compresses the spring 161 mm, to ~139 N.
2. Fill through the M5 fill port with a syringe, which pushes the piston up (up to 0.53 bar). The
   piston starts at the floor, so there's no air to purge. Plug the port.

## Known limits

- **Height:** at 1 L the module uses 330 of the 340.5 mm. Only ~10 mm is left for the rest of the
  satellite. Set `water_volume` lower to trade water for height (18 mm per 0.1 L).
- **Spring mass:** the spring is a quarter of the dry mass. A sealed gas pocket on the back of the
  piston would remove it, at the cost of a fill port and a leak path.
- The vaporizer runs bare. At 250 °C it radiates several watts, so it will need a gold-foil/MLI
  wrap. The performance numbers above ignore heat loss.

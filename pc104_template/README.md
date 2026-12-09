# PC-104 PCB (2026-12)

build123d model of a bare 1.6 mm PC-104 CubeSat PCB: outline, the 104 stack-header
holes (4 × 26 at 2.54 mm, Ø0.90) and the 4 corner stack holes (Ø3.20). From the
[build123d-cad-template](https://github.com/KilowattSynthesis/build123d-cad-template).

All geometry comes from the reference board
[spacelab-ufsc/eps2](https://github.com/spacelab-ufsc/eps2):

- Outline: `hardware/outputs/assembly_odb/odb/steps/pcb/profile` (ODB++), copied to
  `cad/eps2_outline.py`. That polygon is the inside edge of Altium's 10 mil outline line,
  so the model grows it by 0.127 mm to the line centre (matches `board_gerber.GKO`).
- Holes: `hardware/fabrication/gerbers_nc_drills.zip` → `board_nc_drill.TXT`
  (tool T05 = header, T08 = Ø3.2 holes; only the 4 corner ones are kept).

Board is 91.85 × 88.88 mm (91.88 at the top-right corner arc, where the reference's
two overlapping outlines bulge 0.02 mm). Origin is the reference board's origin.

```sh
uv sync
CI=1 uv run python cad/pc104_pcb.py   # -> build/pc104_pcb.{step,stl}; drop CI=1 to view in OCP
uv run python cad/drawing.py          # -> pc104_pcb_drawing.pdf
```

`pc104_pcb_drawing.pdf` is a 1:1 drawing on US Letter. Print at 100% / "Actual size"
and check the 100 mm bar.

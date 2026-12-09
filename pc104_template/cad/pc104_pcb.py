from dataclasses import dataclass, field
from pathlib import Path

import build123d as bd
from build123d_ease import show
from loguru import logger

from cad.eps2_outline import PROFILE_INSET_MM, PROFILE_MM


@dataclass
class Spec:
    """Bare PC-104 PCB, dimensions from the spacelab-ufsc/eps2 board.

    Origin is the reference board's origin: bottom-left of the outline.
    Hole positions are from its NC drill file (board_nc_drill.TXT).
    """

    thickness: float = 1.6

    # Two 2x26 stack headers side by side: 4 columns x 26 rows.
    header_hole_dia: float = 0.9
    header_pitch: float = 2.54
    header_cols: int = 4
    header_rows: int = 26
    header_first_hole: tuple[float, float] = (81.176, 12.456)

    mount_hole_dia: float = 3.2
    mount_holes: tuple[tuple[float, float], ...] = field(
        default_factory=lambda: (
            (3.125, 4.879),
            (88.800, 7.379),
            (88.791, 81.058),
            (3.125, 84.904),
        )
    )

    def __post_init__(self) -> None:
        """Post initialization checks."""
        assert self.header_cols * self.header_rows == 104  # noqa: PLR2004

    def header_pin1(self) -> dict[str, tuple[float, float]]:
        """Pin 1 of H1 (left 2 columns) and H2 (right 2), as in eps2.

        Pin 1 is the top hole of the header's left column, pin 2 is beside it,
        and numbering runs down the rows to pins 51/52 at the bottom.
        """
        x0, y0 = self.header_first_hole
        top = y0 + (self.header_rows - 1) * self.header_pitch
        return {"H1": (x0, top), "H2": (x0 + 2 * self.header_pitch, top)}

    def header_holes(self) -> list[tuple[float, float]]:
        """Centres of all stack header holes."""
        x0, y0 = self.header_first_hole
        return [
            (x0 + c * self.header_pitch, y0 + r * self.header_pitch)
            for c in range(self.header_cols)
            for r in range(self.header_rows)
        ]


def board_outline() -> bd.Face:
    """Board outline face, at the true board edge."""
    face = bd.Face(bd.Wire.make_polygon(PROFILE_MM))
    return bd.offset(face, PROFILE_INSET_MM, kind=bd.Kind.INTERSECTION).face()


def pc104_pcb(spec: Spec) -> bd.Part | bd.Compound:
    """Create a CAD model of the bare PCB."""
    p = bd.extrude(board_outline(), spec.thickness)

    holes = [(spec.header_hole_dia, xy) for xy in spec.header_holes()] + [
        (spec.mount_hole_dia, xy) for xy in spec.mount_holes
    ]
    p -= [
        bd.Pos(x, y, -1)
        * bd.Cylinder(d / 2, spec.thickness + 2, align=bd.Align.NONE)
        for d, (x, y) in holes
    ]

    return p


if __name__ == "__main__":
    spec = Spec()
    pcb = pc104_pcb(spec)

    # Self-check against the reference outline gerber extents (GKO).
    bb = pcb.bounding_box()
    assert abs(bb.size.X - 91.853) < 0.05, bb  # noqa: PLR2004
    assert abs(bb.size.Y - 88.879) < 0.05, bb  # noqa: PLR2004
    assert abs(bb.size.Z - spec.thickness) < 1e-6, bb  # noqa: PLR2004
    assert len(pcb.faces().filter_by(bd.GeomType.CYLINDER)) == 108  # noqa: PLR2004

    parts = {"pc104_pcb": show(pcb)}

    logger.info("Showing CAD model(s)")

    (export_folder := Path(__file__).parent.with_name("build")).mkdir(
        exist_ok=True
    )
    for name, part in parts.items():
        assert isinstance(part, bd.Part | bd.Solid | bd.Compound), (
            f"{name} is not an expected type ({type(part)})"
        )
        if not part.is_manifold:
            logger.warning(f'Part "{name}" is not manifold')

        bd.export_stl(part, str(export_folder / f"{name}.stl"))
        bd.export_step(part, str(export_folder / f"{name}.step"))

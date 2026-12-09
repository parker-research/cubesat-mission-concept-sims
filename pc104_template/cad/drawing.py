"""1:1 drawing of the PC-104 PCB on US Letter, to print at 100% scale."""

from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from loguru import logger
from matplotlib.patches import Circle, Rectangle

from cad.pc104_pcb import Spec, board_outline

PAGE_W, PAGE_H = 215.9, 279.4  # US Letter, mm
OX, OY = 62.0, 150.0  # Page position of the board origin, mm.
TXT = {"fontsize": 7, "ha": "center", "va": "center"}


def p(x: float, y: float) -> tuple[float, float]:
    """Board mm -> page mm."""
    return OX + x, OY + y


def dim(
    a: tuple[float, float], b: tuple[float, float], off: float, label: str
) -> None:
    """Horizontal (a,b same y) or vertical (same x) dimension, off in mm."""
    (x1, y1), (x2, y2) = p(*a), p(*b)
    horiz = abs(y1 - y2) < abs(x1 - x2)
    if horiz:
        y = max(y1, y2) + off if off > 0 else min(y1, y2) + off
        ext = [((x1, y1), (x1, y)), ((x2, y2), (x2, y))]
        d1, d2, t, rot = (x1, y), (x2, y), (0.5 * (x1 + x2), y + 1.8), 0
    else:
        x = max(x1, x2) + off if off > 0 else min(x1, x2) + off
        ext = [((x1, y1), (x, y1)), ((x2, y2), (x, y2))]
        d1, d2, t, rot = (x, y1), (x, y2), (x - 1.8, 0.5 * (y1 + y2)), 90
    for s, e in ext:
        sgn = np.sign(np.subtract(e, s))
        plt.plot(
            [s[0] + sgn[0] * 0.8, e[0] + sgn[0] * 1.2],
            [s[1] + sgn[1] * 0.8, e[1] + sgn[1] * 1.2],
            lw=0.25,
            color="k",
        )
    plt.annotate(
        "",
        d2,
        d1,
        arrowprops={
            "arrowstyle": "<|-|>",
            "lw": 0.35,
            "shrinkA": 0,
            "shrinkB": 0,
            "mutation_scale": 5,
            "color": "k",
        },
    )
    plt.text(
        *t,
        label,
        rotation=rot,
        **TXT,
        bbox={"fc": "w", "ec": "none", "pad": 0.3},
    )


def main() -> None:  # noqa: PLR0915
    """Write the PDF drawing."""
    spec = Spec()
    fig = plt.figure(figsize=(PAGE_W / 25.4, PAGE_H / 25.4))
    ax = fig.add_axes((0, 0, 1, 1))
    ax.set_xlim(0, PAGE_W)
    ax.set_ylim(0, PAGE_H)
    ax.axis("off")

    # Outline and holes.
    wire = board_outline().outer_wire()
    pts = [wire.position_at(t) for t in np.linspace(0, 1, 3000)]
    ax.plot(*zip(*[p(v.X, v.Y) for v in pts], strict=True), lw=0.5, c="k")
    hdr = spec.header_holes()
    for d, holes in (
        (spec.header_hole_dia, hdr),
        (spec.mount_hole_dia, spec.mount_holes),
    ):
        for x, y in holes:
            ax.add_patch(Circle(p(x, y), d / 2, fill=False, lw=0.3))
    for i, (x, y) in enumerate(spec.mount_holes):  # Centre marks + labels.
        cx, cy = p(x, y)
        ax.plot([cx - 2, cx + 2], [cy, cy], lw=0.2, c="k")
        ax.plot([cx, cx], [cy - 2, cy + 2], lw=0.2, c="k")
        left = x < 45  # noqa: PLR2004
        lx, ly = (3.2, 0) if left else (-3.5, 0 if y > 45 else -2)  # noqa: PLR2004
        ax.text(
            cx + lx,
            cy + ly,
            "ABCD"[i],
            fontsize=7,
            weight="bold",
            ha="center",
            va="center",
        )
    ax.plot(*p(0, 0), "k+", ms=6, mew=0.4)

    # Header names and pin 1 (square around the pin-1 hole).
    pin1 = spec.header_pin1()
    for name, (x, y) in pin1.items():
        s = spec.header_pitch * 0.8
        px, py = p(x, y)
        ax.add_patch(
            Rectangle((px - s / 2, py - s / 2), s, s, fill=False, lw=0.6)
        )
        ax.text(
            px + spec.header_pitch / 2,
            py + 2.0,
            name,
            fontsize=6,
            weight="bold",
            ha="center",
            va="center",
        )

    # Overall size.
    bb = board_outline().bounding_box()
    w, h = bb.max.X, bb.max.Y
    assert abs(bb.min.X) < 0.01, bb  # noqa: PLR2004
    assert abs(bb.min.Y) < 0.01, bb  # noqa: PLR2004
    dim((0, 0), (w, 0), -14, f"{w:.2f}")
    dim((0, 0), (0, h), -14, f"{h:.2f}")

    # Header: position of first hole, span, pitch.
    (hx, hy), (lx, ly) = hdr[0], hdr[-1]
    dim((0, 0), (hx, hy), -7, f"{hx:.2f}")
    dim((w, 0), (lx, hy), 6, f"{hy:.2f}")
    dim((hx, hy), (lx, hy), -2.5, f"{lx - hx:.2f}")
    dim((lx, hy), (lx, ly), 12, f"{ly - hy:.2f}")
    dim((hx, hy), (hx, hy + spec.header_pitch), -3, f"{spec.header_pitch}")

    # Corner reliefs (depth of the steps in the outline, from the gerber).
    dim((4.0, 0), (4.0, 1.754), -7, "1.75")
    dim((87.5, 0), (87.5, 3.642), -9, "3.64")
    dim((87.5, 84.304), (87.5, h), -9, f"{h - 84.304:.2f}")

    # Hole table, notes, scale check.
    rows = [("Hole", "X", "Y", "Dia")]
    rows += [
        ("ABCD"[i], f"{x:.3f}", f"{y:.3f}", f"{spec.mount_hole_dia:.2f}")
        for i, (x, y) in enumerate(spec.mount_holes)
    ]
    rows += [
        (f"{n} pin 1", f"{x:.3f}", f"{y:.3f}", f"{spec.header_hole_dia:.2f}")
        for n, (x, y) in pin1.items()
    ]
    tx, ty = 25, 118
    ax.text(
        tx,
        ty + 6,
        "HOLE TABLE (mm, from origin + at lower left)",
        fontsize=8,
        weight="bold",
    )
    for r, row in enumerate(rows):
        for c, cell in enumerate(row):
            ax.text(
                tx + c * 18,
                ty - r * 4.5,
                cell,
                fontsize=7,
                weight="bold" if r == 0 else "normal",
                family="monospace",
            )
    ax.text(
        tx,
        ty - len(rows) * 4.5 - 2,
        f"Stack headers H1 (left) and H2 (right): 2 x {spec.header_rows} "
        f"each, {spec.header_pitch} mm pitch,\n{len(hdr)} holes. Pin 1 = "
        "square. Pin 2 is beside it; odd pins in the\nleft column, "
        "numbering runs down to pins 51/52.",
        fontsize=7,
        va="top",
    )

    notes = (
        "NOTES\n"
        f"1. Bare PCB, FR-4, {spec.thickness} mm thick. All dims in mm.\n"
        "2. Outline, holes and origin from the reference board\n"
        "    spacelab-ufsc/eps2 (ODB++ profile, NC drill file).\n"
        "3. Corner relief curves follow the reference outline.\n"
        "4. Print at 100% / Actual size. Check the 100 mm bar."
    )
    ax.text(115, 124, notes, fontsize=7, va="top", linespacing=1.5)

    bx, by = 25, 40
    ax.plot([bx, bx + 100], [by, by], lw=0.8, c="k")
    for i in range(11):
        ax.plot(
            [bx + 10 * i] * 2,
            [by, by + (3 if i % 5 == 0 else 1.5)],
            lw=0.4,
            c="k",
        )
    ax.text(bx + 50, by - 4, "SCALE CHECK: this bar is 100 mm", **TXT)

    # Title block.
    ax.add_patch(
        Rectangle((10, 10), PAGE_W - 20, PAGE_H - 20, fill=False, lw=0.6)
    )
    ax.plot([10, PAGE_W - 10], [24, 24], lw=0.6, c="k")
    ax.text(
        14,
        17,
        "PC-104 PCB, bare board (1.6 mm)",
        fontsize=10,
        weight="bold",
        va="center",
    )
    ax.text(
        PAGE_W - 14,
        17,
        "SCALE 1:1   UNITS mm   SHEET US Letter",
        fontsize=8,
        ha="right",
        va="center",
    )
    ax.text(
        PAGE_W / 2,
        PAGE_H - 18,
        "TOP VIEW",
        fontsize=9,
        weight="bold",
        ha="center",
    )

    out = Path(__file__).parent.with_name("pc104_pcb_drawing.pdf")
    fig.savefig(out)
    logger.info(f"Wrote {out}")


if __name__ == "__main__":
    main()

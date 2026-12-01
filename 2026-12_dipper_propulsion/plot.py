# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy", "matplotlib"]
# ///
"""Plots for the dipper sim: `uv run plot.py [out_dir]` -> sweep.png, timelines.png."""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

out = Path(sys.argv[1] if len(sys.argv) > 1 else "out")
sw = np.genfromtxt(out / "sweep.csv", delimiter=",", names=True, dtype=None, encoding=None)
thrusters = [t for t in dict.fromkeys(sw["thruster"]) if t != "none"]

fig, ax = plt.subplots(2, 2, figsize=(12, 8), constrained_layout=True)
for th in thrusters:
    s = sw[(sw["thruster"] == th) & sw["reached"]]
    if len(s) == 0:
        continue
    ok = s["sustained"]
    kw = dict(marker="o", label=th)
    for a, col in [(ax[0, 0], "dip_days"), (ax[0, 1], "dv_per_day_ms"), (ax[1, 0], "deorbit_days_after_stop"),
                    (ax[1, 1], "peak_heat_kw_m2")]:
        (line,) = a.plot(s["hp_target_km"][ok], s[col][ok], **kw)
        a.plot(s["hp_target_km"][~ok], s[col][~ok], "x", color=line.get_color(), ms=9)
for a, yl in zip(ax.flat, ["days of dipping (until propellant is gone)", "station-keeping Δv [m/s per day]",
                           "days to re-entry after last burn", "peak FMF heat flux at perigee [kW/m²]"]):
    a.set(xlabel="target perigee altitude [km]", ylabel=yl, yscale="log")
    a.grid(True, which="both", alpha=0.3)
ax[0, 0].legend(title="× = could not hold perigee")
none = sw[sw["thruster"] == "none"]
fig.suptitle(f"3U dipper from {out.name}/sweep.csv  (no-propulsion lifetime from start orbit: "
             f"{none['total_days'][0]:.0f} d)" if len(none) else "3U dipper")
fig.savefig(out / "sweep.png", dpi=130)

runs = sorted((out / "sweep_runs").glob("*.csv")) if (out / "sweep_runs").exists() else []
pick = [p for p in runs if p.stem in ("monoprop_hp150", "monoprop_hp120", "electrospray_hp200", "electrospray_hp150")]
pick += sorted(out.glob("run_*.csv"))
if pick:
    fig, ax = plt.subplots(len(pick), 1, figsize=(11, 2.6 * len(pick)), constrained_layout=True, squeeze=False)
    for a, p in zip(ax[:, 0], pick):
        r = np.genfromtxt(p, delimiter=",", names=True, dtype=None, encoding=None)
        a.plot(r["t_days"], r["ha_km"], label="apogee")
        a.plot(r["t_days"], r["hp_km"], label="perigee")
        for ph, c in [("lower", "tab:orange"), ("dip", "tab:green")]:
            t = r["t_days"][r["phase"] == ph]
            if len(t):
                a.axvspan(t.min(), t.max(), color=c, alpha=0.12, label=ph)
        a.set(title=p.stem, ylabel="altitude [km]")
        a.grid(alpha=0.3)
    ax[0, 0].legend(loc="lower left")
    ax[-1, 0].set_xlabel("days since epoch")
    fig.savefig(out / "timelines.png", dpi=110)
print("wrote", out / "sweep.png", out / "timelines.png")

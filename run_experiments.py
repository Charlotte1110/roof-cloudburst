"""Run every experiment and save the figures to figures/ and a summary to results.md."""
from dataclasses import replace
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from roofsim import profiles
from roofsim.ahp import CLIMATE_MATRICES, ahp_weights
from roofsim.film import film_flow
from roofsim.simulate import Scenario, throw_distance, throw_samples

OUT = Path(__file__).parent / "figures"
OUT.mkdir(exist_ok=True)
plt.rcParams.update({"figure.dpi": 130, "font.size": 10, "axes.spines.top": False,
                     "axes.spines.right": False})
COLORS = ["#2b6cb0", "#c05621", "#2f855a", "#805ad5"]
REGIMES = {"laminar": "Smooth glazed tiles (laminar film)", "manning": "Rough tiles (Manning friction)"}


def compare_roofs(lines):
    roofs = profiles.paper_profiles()
    fig, (ax_shape, ax_bar) = plt.subplots(1, 2, figsize=(11, 4), gridspec_kw={"width_ratios": [1.2, 1]})
    for roof, c in zip(roofs, COLORS):
        ax_shape.plot(roof.x, roof.y, color=c, lw=2, label=roof.name)
    ax_shape.set(xlabel="Distance from ridge (m)", ylabel="Height below ridge (m)",
                 title="Roof cross-sections", aspect="equal")
    ax_shape.legend(fontsize=8, frameon=False, loc="lower left")

    lines += ["## Throw distance from the eave tip (100 mm/h)", "",
              "| Roof | Tip angle | Smooth tiles | Rough tiles |", "|---|---|---|---|"]
    width = 0.38
    results = {}
    for j, regime in enumerate(REGIMES):
        scenario = Scenario(regime=regime)
        results[regime] = [throw_samples(r, scenario) for r in roofs]
        means = [d.mean() for d in results[regime]]
        stds = [d.std() for d in results[regime]]
        ax_bar.bar(np.arange(len(roofs)) + (j - 0.5) * width, means, width, yerr=stds, capsize=3,
                   color=COLORS[j], alpha=0.85, label=REGIMES[regime])
    for i, roof in enumerate(roofs):
        sm, rm = results["laminar"][i], results["manning"][i]
        lines.append(f"| {roof.name} | {roof.tip_angle_deg:.0f}° | {sm.mean():.2f} ± {sm.std():.2f} m "
                     f"| {rm.mean():.2f} ± {rm.std():.2f} m |")
    ax_bar.set_xticks(range(len(roofs)), [r.name.split(" (")[0] for r in roofs], rotation=15)
    ax_bar.set(ylabel="Throw distance from eave tip (m)", title="Where the water lands (mean ± s.d.)")
    ax_bar.set_ylim(0, 0.45)
    ax_bar.legend(fontsize=8, frameon=False, loc="upper right")
    fig.tight_layout()
    fig.savefig(OUT / "roof_comparison.png")
    lines.append("")


def tip_angle_sweep(lines):
    angles = np.arange(3, 71, 1)
    fig, ax = plt.subplots(figsize=(6.5, 4))
    lines += ["## Best eave-tip angle", ""]
    for regime, c in zip(REGIMES, COLORS):
        scenario = Scenario(regime=regime)
        d = np.array([throw_distance(profiles.straight(a), scenario) for a in angles])
        best = angles[np.argmax(d)]
        ax.plot(angles, d, color=c, lw=2, label=REGIMES[regime])
        ax.axvline(best, color=c, ls=":", lw=1)
        lines.append(f"- {REGIMES[regime]}: best tip angle {best}°, throw {d.max():.2f} m")
    ax.set(xlabel="Slope angle at the eave tip (°)", ylabel="Throw distance (m)",
           title="Throw distance peaks near a 30° eave tip")
    ax.legend(frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / "tip_angle.png")
    lines.append("")


def film_momentum(lines):
    roof = profiles.broken(30, 15, break_fraction=0.5)
    s, u, _ = film_flow(roof, inertial=True)
    s_eq, u_eq, _ = film_flow(roof, inertial=False)
    fig, ax = plt.subplots(figsize=(6.5, 4))
    ax.plot(s_eq, u_eq, color="gray", lw=4, alpha=0.5, label="Local equilibrium")
    ax.plot(s, u, color=COLORS[0], lw=1.5, label="With momentum (inertial)")
    ax.set(xlabel="Distance down the roof (m)", ylabel="Film speed (m/s)",
           title="The water sheet forgets the steep upper slope almost immediately")
    ax.legend(frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / "film_momentum.png")
    # How far below the break the inertial film takes to settle within 1% of equilibrium
    s_break = np.interp(0.5 * roof.x[-1], roof.x, roof.s)
    after = s > s_break
    settled = s[after][np.abs(u[after] / np.interp(s[after], s_eq, u_eq) - 1) < 0.01][0]
    lines += ["## Film momentum", "",
              f"- After the 30°→15° break, the film settles to within 1% of equilibrium in "
              f"{(settled - s_break) * 100:.1f} cm.", ""]


def rain_intensity(lines):
    rates = np.linspace(20, 200, 19)
    fig, ax = plt.subplots(figsize=(6.5, 4))
    lines += ["## Sensitivity to rain intensity (smooth tiles)", "",
              "| Roof | 50 mm/h | 100 mm/h | 200 mm/h |", "|---|---|---|---|"]
    for roof, c in zip(profiles.paper_profiles(), COLORS):
        d = [throw_distance(roof, Scenario(rain_mm_per_h=r)) for r in rates]
        dashed = roof.name.startswith("Horseback")  # same 30° tip as the courtyard roof, so the lines overlap
        ax.plot(rates, d, color=c, lw=2, ls="--" if dashed else "-", label=roof.name)
        pick = [throw_distance(roof, Scenario(rain_mm_per_h=r)) for r in (50, 100, 200)]
        lines.append(f"| {roof.name} | " + " | ".join(f"{v:.2f} m" for v in pick) + " |")
    ax.set(xlabel="Rain intensity (mm/h)", ylabel="Throw distance (m)",
           title="Heavier rain is thrown further, but the ranking holds")
    ax.text(0.98, 0.04, "Courtyard and horseback roofs overlap (same 30° tip)", transform=ax.transAxes,
            ha="right", fontsize=8, color="gray")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "rain_intensity.png")
    lines.append("")


def landing_maps():
    """Plan view of where water lands around three roof types, like our competition plots."""
    length, width, overhang = 10.0, 7.0, 0.8
    roof = profiles.straight(30)
    base = Scenario(n_samples=300)
    plans = {"Gable roof (two sides drain)": ["N", "S"],
             "Hip roof (four sides drain)": ["N", "S", "E", "W"],
             "Shed roof (one side drains)": ["S"]}
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.2))
    for k, (ax, (title, sides)) in enumerate(zip(axes, plans.items())):
        ax.add_patch(plt.Rectangle((0, 0), length, width, fill=False, lw=1.5, label="Walls"))
        ax.add_patch(plt.Rectangle((-overhang, -overhang), length + 2 * overhang, width + 2 * overhang,
                                   fill=False, ls="--", lw=1, color="gray", label="Eave line"))
        for j, side in enumerate(sides):
            d = overhang + throw_samples(roof, replace(base, seed=10 * k + j))
            along = np.random.default_rng(100 + 10 * k + j).uniform(0, 1, d.size)
            if side == "N":
                xs, ys = along * length, width + d
            elif side == "S":
                xs, ys = along * length, -d
            elif side == "E":
                xs, ys = length + d, along * width
            else:
                xs, ys = -d, along * width
            ax.scatter(xs, ys, s=2, color=COLORS[0], alpha=0.5)
        ax.set(title=title, aspect="equal", xlim=(-2.5, length + 2.5), ylim=(-2.5, width + 2.5))
        ax.axis("off")
    axes[0].legend(fontsize=8, frameon=False, loc="center")
    fig.suptitle("Where rainwater lands around the building (straight 30° roof, 0.8 m overhang, 100 mm/h)")
    fig.tight_layout()
    fig.savefig(OUT / "landing_maps.png")


def model_b(lines):
    lines += ["## Model B: corrected AHP weights", "",
              "| Climate | Shape | Material | Culture | Consistency ratio |", "|---|---|---|---|---|"]
    for name, matrix in CLIMATE_MATRICES.items():
        w, _, cr = ahp_weights(matrix)
        lines.append(f"| {name} | {w[0]:.3f} | {w[1]:.3f} | {w[2]:.3f} | {cr:.3f} |")
    lines.append("")


if __name__ == "__main__":
    lines = ["# Results", "", "Generated by `run_experiments.py`.", ""]
    for step in (compare_roofs, tip_angle_sweep, film_momentum, rain_intensity, model_b):
        step(lines)
    landing_maps()
    (Path(__file__).parent / "results.md").write_text("\n".join(lines))
    print("\n".join(lines))

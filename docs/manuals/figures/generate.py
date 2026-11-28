# SPDX-License-Identifier: MIT
"""Regenerate the figures after running the examples and fvqual-verify."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

FIGURES = Path(__file__).resolve().parent
ROOT = FIGURES.parents[2]
EXAMPLES = ROOT / "examples"
BLUE, RUST, TEAL, INK = "#245783", "#a34325", "#11756d", "#223342"
plt.rcParams.update({
    "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
    "axes.labelcolor": INK, "text.color": INK, "axes.edgecolor": "#687985",
    "axes.titlelocation": "left", "axes.titleweight": "bold", "legend.frameon": False,
    "svg.fonttype": "none", "svg.hashsalt": "fvqual-manuals",
})


def save(fig, name, description):
    path = FIGURES / f"fvq_{name}.svg"
    fig.savefig(path, bbox_inches="tight",
                metadata={"Date": None, "Description": description})
    plt.close(fig)
    path.write_text("".join(line.rstrip() + "\n" for line in path.read_text().splitlines()))


def records(case):
    with (EXAMPLES / case / "output/fields.csv").open() as stream:
        series = {}
        for row in csv.DictReader(stream):
            if row["index"] == "0":
                series.setdefault(row["item"], []).append((float(row["time"]), float(row["value"])))
    return series


def arguments(case):
    spec = json.loads((EXAMPLES / case / "composition.json").read_text())
    return spec["components"][0]["arguments"]


def grid(ax):
    ax.grid(axis="y", alpha=0.2)
    ax.set_axisbelow(True)


def domain():
    case = arguments("reservoir_operations")
    geometry = {}
    for line in (EXAMPLES / "swmm_reservoir/reservoir.2dm").read_text().splitlines():
        if line.startswith("["):
            rows = geometry.setdefault(line, [])
        elif line and not line.startswith(";"):
            rows.append(line.split())
    vertices = [tuple(map(float, row)) for row in geometry["[2D_VERTICES]"]]
    faces = [list(map(int, row[:count])) for count, section in
             ((3, "[2D_TRIANGLES]"), (4, "[2D_QUADS]")) for row in geometry[section]]
    fig, (plan, section) = plt.subplots(1, 2, figsize=(9.2, 3.3), layout="constrained")
    inlet = case["sources"]["value"][0]["column"]
    pump = case["structures"]["value"][0]["column"]
    for face, indices in enumerate(faces):
        xy = [vertices[i][:2] for i in indices]
        plan.add_patch(Polygon(xy, closed=True, facecolor="#e4eff3", edgecolor=BLUE))
        x, y = (sum(p[j] for p in xy) / len(xy) for j in (0, 1))
        label = f"Face {face}"
        if face == inlet:
            label += "\ntributary"
        if face == pump:
            label += "\npump"
        plan.text(x, y, label, ha="center", va="center", fontsize=9)
    a, b = case["open_boundaries"]["value"][0]["node_pairs"][0]
    plan.plot(*zip(vertices[a][:2], vertices[b][:2]), lw=4, color=RUST, label="Inflow edge")
    for i, (x, y, _) in enumerate(vertices):
        plan.plot(x, y, "o", color=INK, markersize=3.5)
        plan.annotate(f"n{i}", (x, y), xytext=(0, 5 if y else -5),
                      textcoords="offset points", ha="center",
                      va="bottom" if y else "top", color=INK, fontsize=9)
    plan.set(xlim=(-1.5, 21.5), ylim=(-2.3, 12.3), aspect="equal", xlabel="x (m)", ylabel="y (m)",
             title="Plan view")
    plan.legend(loc="upper left", bbox_to_anchor=(0, -0.28))
    temps = case["initial_temperature_c"]["values"]
    depth = -vertices[0][2]
    for k, (temp, color) in enumerate(zip(temps, ("#d7e8db", "#aed5de", "#75a3c3"))):
        top, bottom = -depth * k / len(temps), -depth * (k + 1) / len(temps)
        section.axhspan(bottom, top, facecolor=color, edgecolor="white")
        section.text(0.5, (top + bottom) / 2, f"Layer {k}   ·   {temp} °C", ha="center", va="center")
    section.set(xlim=(0, 1), ylim=(-depth, 0), xticks=[], ylabel="Elevation (m)",
                title="Initial vertical profile")
    save(fig, "domain", "Source mesh faces, inflow edge, operations and initial layer temperatures.")


def reaction():
    case = arguments("reactive_transport")
    vals = case["geometry_values"]["values"]
    initial_volume = vals[0] * vals[1] * vals[2]
    initial = {}
    for row in (EXAMPLES / "reactive_transport/reaction.rxn").read_text().split("[SPECIES]")[1].split("[")[0].splitlines():
        if row.strip():
            species, _, value = row.split()
            initial[species] = float(value) * initial_volume
    source = case["sources"]["value"][0]
    results = records("reactive_transport")
    fig, ax = plt.subplots(figsize=(7.4, 3.6), layout="constrained")
    for species, color in (("A", BLUE), ("B", TEAL)):
        t, m = zip(*([(0, initial[species])] + results["inventory_" + species]))
        ax.plot([v / 3600 for v in t], m, color=color, label=species, linewidth=2.2)
    ax.plot([v / 3600 for v in t], [sum(initial.values()) + v * source["discharge_m3_s"]
            * sum(source["concentrations"].values()) for v in t], "--", color=RUST, label="Initial A+B + inlet")
    a, b = results["inventory_A"], results["inventory_B"]
    ax.scatter([v / 3600 for v, _ in a], [x[1] + y[1] for x, y in zip(a, b)],
               color=INK, s=12, label="Recorded A+B", zorder=3)
    ax.set(xlabel="Elapsed time (hours)", ylabel="Inventory (kg)", title="Conversion of A to B in a receiving basin")
    grid(ax)
    ax.legend(ncols=4, loc="upper center", bbox_to_anchor=(0.5, -0.20))
    save(fig, "reaction", "Six-hour species inventories compared with independently accumulated inlet mass.")


def operations():
    series = records("reservoir_operations")
    timeline, volume = zip(*series["water_volume"])
    initial = series["budget_water_initial"][0][1]
    # Independent integration of this fixture's two control knots and its 10 m boundary.
    times = [0, 33.5, 40.5, 120]
    def storage(t):
        inlet = 0.01 * min(t, 33.5) + 0.02 * max(t - 33.5, 0)
        release = 0.0005 * min(t, 40.5) + 0.001 * max(t - 40.5, 0)
        return inlet - release + 10 * 0.0001 * t
    fig, ax = plt.subplots(figsize=(7.4, 3.6), layout="constrained")
    ax.plot(times, [storage(t) for t in times], color=TEAL, lw=2.3, label="Integrated controls")
    ax.scatter(timeline, [v - initial for v in volume], color=BLUE, s=21, label="Recorded storage change")
    for t in times[1:-1]:
        ax.axvline(t, color=RUST, ls=":", lw=1.2)
    ax.text(32, 1.36, "Tributary\n33.5 s", ha="right", color=RUST)
    ax.text(42, 1.36, "Release\n40.5 s", ha="left", color=RUST)
    ax.set(xlabel="Elapsed time (s)", ylabel="Volume above initial storage (m³)", title="Water balance across two scheduled changes")
    grid(ax)
    ax.legend(loc="upper left")
    save(fig, "operations", "Volume from output compared with integrated source, release and edge discharge.")


def benchmarks():
    data = json.loads((ROOT / "verification/data.json").read_text())
    cases = {s["id"]: s for s in data["scenarios"]}
    pulse = cases["transport"]
    fig, ax = plt.subplots(figsize=(7.4, 3.4), layout="constrained")
    for key, label, color, linestyle in (("analytic", "Exact translation", INK, "--"),
            ("model", "MUSCL + FCT", TEAL, "-"), ("comparison", "First-order upwind", RUST, "-.")):
        ax.plot(pulse["x"], pulse[key][-1], label=label, color=color, linestyle=linestyle, lw=2)
    ax.set(xlabel="Distance (m)", ylabel="Concentration", title=f"Transport of a square pulse after {pulse['times'][-1]:g} s")
    grid(ax)
    ax.legend(loc="upper left")
    save(fig, "transport", "Exact, higher-order and upwind final profiles from the transport benchmark.")
    fig, axes = plt.subplots(2, 1, figsize=(7.4, 5.4), layout="constrained")
    for ax, case_id, title, ylabel in zip(axes, ("seiche", "internal-seiche"),
            ("Surface seiche", "Internal seiche"), ("Surface elevation (m)", "Interface elevation (m)")):
        case = cases[case_id]
        t = [v / 60 for v in case["times"]]
        ax.plot(t, case["trace"], label="FVQual", color=BLUE, lw=2)
        ax.plot(t, case["traceReference"], "--", label="Analytical", color=RUST)
        ax.set(xlabel="Elapsed time (min)", ylabel=ylabel, title=title)
        grid(ax)
    axes[0].legend(ncols=2, loc="lower center", bbox_to_anchor=(0.5, 1.0))
    save(fig, "seiches", "Closed-end traces from separate surface and internal standing-wave benchmarks.")


def degray():
    summary = json.loads((FIGURES.parent / "evidence/degray-summary.json").read_text())
    errors = summary["errors"]
    fig, ax = plt.subplots(figsize=(7.6, 3.6), layout="constrained")
    for offset, split, label, color, marker in (
        (-0.12, "all", "All common observations", BLUE, "o"),
        (0.12, "reserved_review", "Reserved observations", RUST, "s"),
    ):
        ax.scatter([row[split]["rmse_c"] for row in errors.values()],
                   [i + offset for i in range(len(errors))], color=color, marker=marker, label=label)
    ax.set(yticks=range(len(errors)), yticklabels=list(errors), xlim=(0, 12),
           xlabel="Temperature RMSE (°C)", title="DeGray dam profiles, 1980")
    ax.invert_yaxis()
    ax.grid(axis="x", alpha=0.2)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.20), ncols=2)
    save(fig, "degray", "Temperature RMSE calculated from paired modeled and measured profiles.")


if __name__ == "__main__":
    domain()
    reaction()
    operations()
    benchmarks()
    degray()

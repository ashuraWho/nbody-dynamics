from pathlib import Path
import csv
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
BLUE, GOLD, TEAL, INK = "#21559a", "#b75519", "#00816d", "#142e48"


def canvas(*args, **kwargs):
    plt.rcParams.update(
        {
            "font.size": 11,
            "axes.titlesize": 13,
            "axes.titleweight": "bold",
            "axes.titlepad": 12,
            "axes.labelpad": 6,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#9cacba",
            "axes.labelcolor": INK,
            "axes.axisbelow": True,
            "axes.grid": True,
            "grid.color": "#e6edf2",
            "text.color": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "legend.fontsize": 10,
            "legend.frameon": False,
            "lines.linewidth": 2.2,
            "lines.markersize": 5,
            "xtick.direction": "out",
            "ytick.direction": "out",
        }
    )
    return plt.subplots(*args, **kwargs, layout="constrained")


def save(fig, name):
    (ROOT / "figures").mkdir(exist_ok=True)
    fig.savefig(
        ROOT / "figures" / (name + ".png"),
        dpi=170,
        facecolor="white",
        bbox_inches="tight",
        pad_inches=0.16,
    )
    plt.close(fig)


def table(name, header, rows):
    (ROOT / "results").mkdir(exist_ok=True)
    with (ROOT / "results" / (name + ".csv")).open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(header.split(","))
        writer.writerows(rows)


import io
import subprocess


def build():
    subprocess.run(["make", "all"], cwd=ROOT, check=True)


def integrate(path, dt, steps, epsilon=0.0, stride=1):
    args = [ROOT / "build/nbody", path, str(dt), str(steps), str(epsilon), str(stride)]
    output = subprocess.check_output(args, cwd=ROOT)
    return np.genfromtxt(io.BytesIO(output), delimiter=",", names=True)


def orbit(steps):
    data = integrate("examples/binary.dat", 2 * np.pi / steps, steps)
    b = data[data["id"] == 1]
    error = np.hypot(b["x"][-1] - 0.5, b["y"][-1])
    energy = np.max(np.abs(b["energy"] / b["energy"][0] - 1))
    return error, energy


def run():
    build()
    steps = np.array([32, 64, 128, 256, 512, 1024])
    pos, en = np.array([orbit(n) for n in steps]).T
    slopes = np.log2(pos[:-1] / pos[1:])
    table(
        "convergence",
        "steps_per_period,position_error,peak_relative_energy_error,position_order",
        [
            (n, f"{p:.8e}", f"{e:.8e}", "" if j == 0 else f"{slopes[j-1]:.5f}")
            for j, (n, p, e) in enumerate(zip(steps, pos, en))
        ],
    )
    data = integrate("examples/triple.dat", 0.0005, 12652, stride=8)
    fig, (a, b) = canvas(1, 2, figsize=(11, 4.2))
    t = data["time"].max() / 3
    for j, col in enumerate((BLUE, GOLD, TEAL)):
        body = data[data["id"] == j]
        a.plot(body["x"], body["y"], color="#adbccc", lw=1, alpha=0.55)
        early = body[body["time"] <= t * 0.65]
        a.plot(early["x"], early["y"], color=col, lw=2.6)
        a.scatter(early["x"][0], early["y"][0], s=55, color=col, zorder=4)
    a.set_aspect("equal", adjustable="box")
    a.set(xlabel="x  (code units)", ylabel="y  (code units)", ylim=(-0.52, 0.52))
    a.set_title("Three equal masses", loc="left")
    b.loglog(steps, pos, "o-", color=BLUE, label="Position error")
    b.loglog(
        steps,
        pos[0] * (steps[0] / steps) ** 2,
        "--",
        color=GOLD,
        label="Second-order reference",
        lw=1.5,
    )
    b.set(xlabel="Steps per orbit", ylabel="Position error  (code units)")
    b.set_title("Circular binary after one period", loc="left")
    b.legend(loc="lower left")
    save(fig, "orbits")
    print("Final observed order", slopes[-1])


if __name__ == "__main__":
    run()

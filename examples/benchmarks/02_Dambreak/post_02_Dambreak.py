# Water heights H1-H4 and pressures P1-P8 of the 3D dambreak (SPHERIC Test 2)
import os
import glob
import pandas as pd
import matplotlib.pyplot as plt

os.chdir(os.path.dirname(os.path.abspath(__file__)))

grey = "#8a94a3"
blue = "#4c8bf5"
plt.rcParams.update({
    "font.size": 11,
    "axes.edgecolor": grey, "axes.labelcolor": grey, "axes.linewidth": 1.0,
    "xtick.color": grey, "ytick.color": grey,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True,
    "xtick.minor.visible": True, "ytick.minor.visible": True,
    "legend.frameon": False, "legend.labelcolor": grey,
    "lines.linewidth": 1.6,
})

exp = pd.read_excel("reference/test_case_2_exp_data.xls", sheet_name="Experimental_data")

def read_measure(pattern, word):
    file = glob.glob(pattern)[0]
    lines = open(file).readlines()
    skip = [i for i, l in enumerate(lines) if "Time [s]" in l][0]
    data = pd.read_csv(file, sep=";", skiprows=skip)
    return data["Time [s]"], [data[c] for c in data.columns if word in c]

# Elevation.txt lists H4, H3, H2, H1. In the workbook the labels
# of H1 and H3 are swapped with respect to the probe positions, and compatible with the sketch presented in the doc.
t, h = read_measure("Dambreak_out/measure/WaterColumn*DepthFirst*.csv", "DepthFirst")
gauges = {"H1": ("H3 (m)", 3), "H2": ("H2 (m)", 2), "H3": ("H1 (m)", 1), "H4": ("H4 (m)", 0)}

fig, axes = plt.subplots(2, 2, figsize=(7.6, 4.6), sharex=True, sharey=True)
for ax, name in zip(axes.flat, gauges):
    col, k = gauges[name]
    ax.plot(exp["Time (s)"], exp[col], color=grey, label="Experiment")
    ax.plot(t, h[k], color=blue, label="DualSPHysics")
    ax.text(0.96, 0.92, name, transform=ax.transAxes, ha="right", va="top", color=grey, weight="bold")
ax.set_xlim(0, 7.4)
ax.set_ylim(0, 0.6)
axes[0, 0].legend(loc="upper left")
fig.supxlabel("Time [s]", color=grey)
fig.supylabel("Water height [m]", color=grey)
fig.tight_layout()
fig.savefig("02_Dambreak_SurfaceElevation.png", dpi=300)

t, p = read_measure("Dambreak_out/measure/Pressure*Press*.csv", "Press")

fig, axes = plt.subplots(4, 2, figsize=(7.6, 8), sharex=True, sharey=True)
for i, ax in enumerate(axes.flat):
    ax.plot(exp["Time (s)"], exp[f"P{i + 1} (Pa)"], color=grey, label="Experiment")
    ax.plot(t, p[i], color=blue, label="DualSPHysics")
    ax.text(0.96, 0.92, f"P{i + 1}", transform=ax.transAxes, ha="right", va="top", color=grey, weight="bold")
ax.set_xlim(0, 7.4)
ax.set_ylim(-500, 10000)
axes[0, 0].legend(loc="upper left")
fig.supxlabel("Time [s]", color=grey)
fig.supylabel("Pressure [Pa]", color=grey)
fig.tight_layout()
fig.savefig("02_Dambreak_Pressure.png", dpi=300)
plt.show()

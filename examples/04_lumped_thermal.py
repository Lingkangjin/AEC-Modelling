"""0D thermal model: lye-flow sizing, warm-up and a load step of an industrial stack.

Run:  python examples/04_lumped_thermal.py
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from aec_modelling import LumpedThermalModel, Stack, datasets, fit_polarization
from aec_modelling.plotting import COLD, HOT, TERM_COLORS, use_style

OUT = Path(__file__).parent / "figures"
OUT.mkdir(exist_ok=True)

# 1) calibrated cell model
cell = fit_polarization(datasets.load("sakas")).model

# 2) stack: 100 cells of 2.6 m2 (illustrative MW-scale stack)
stack = Stack(cell, n_cells=100, cell_area=2.6e4)
I_nom = stack.current(300.0)  # A at 300 mA/cm2
print(
    f"Nominal: I = {I_nom:.0f} A, P_el = {stack.power(I_nom, 353.15) / 1e6:.2f} MW, "
    f"H2 = {stack.hydrogen_production_kg_h(I_nom):.1f} kg/h"
)

# 3) thermal model: heat capacity of stack + lye hold-up, heat losses to ambient
thermal = LumpedThermalModel(stack, heat_capacity=2.0e7, thermal_resistance=0.01, T_amb=298.15)

T_in, T_out = 343.15, 353.15
m_lye = thermal.required_lye_flow(I_nom, T_out=T_out, T_in=T_in)
print(f"Lye flow to keep 70 -> 80 degC: {m_lye:.2f} kg/s")
print(
    "Heat balance at nominal point [kW]:",
    {
        k: round(float(v) / 1000, 1)
        for k, v in thermal.heat_flows(T_out, I_nom, T_in, m_lye).items()
        if k != "dTdt"
    },
)

# 4) transient: cold start at 40 degC, full load, then 50 % load after 2 h
t = np.linspace(0, 4 * 3600, 400)
load = lambda t: I_nom if t < 2 * 3600 else 0.5 * I_nom  # noqa: E731
sim = thermal.simulate(t, I=load, T_in=T_in, m_lye=m_lye, T0=313.15)

use_style()
fig, axes = plt.subplots(3, 1, figsize=(7, 7.5), sharex=True, layout="constrained")
h = sim["t"] / 3600
axes[0].plot(h, sim["T"] - 273.15, color=HOT, label="stack and lye outlet")
axes[0].plot(h, sim["T_in"] - 273.15, "--", color=COLD, label="lye inlet")
axes[0].set(ylabel="Temperature [°C]", title="Cold start at full load, 50 % load after 2 h")

axes[1].plot(h, sim["V_cell"], color=TERM_COLORS["rev"], label=r"$V_\mathrm{cell}$")
axes[1].set_ylabel(r"Cell voltage $V_\mathrm{cell}$ [V]")
eff = axes[1].twinx()
eff.plot(h, 100 * sim["efficiency"], color=TERM_COLORS["act"], label="HHV efficiency")
eff.set_ylabel("HHV efficiency [%]")
axes[1].tick_params(right=False, which="both")
lines = axes[1].get_lines() + eff.get_lines()
axes[1].legend(lines, [ln.get_label() for ln in lines], loc="center right")

labels = {
    "Q_gen": r"$\dot Q_\mathrm{gen}$, generated",
    "Q_lye": r"$\dot Q_\mathrm{lye}$, carried away by the lye",
    "Q_loss": r"$\dot Q_\mathrm{loss}$, lost to ambient",
}
colors = {"Q_gen": HOT, "Q_lye": COLD, "Q_loss": "#4a5a60"}
for k, lab in labels.items():
    axes[2].plot(h, sim[k] / 1000, color=colors[k], label=lab)
axes[2].set(ylabel="Heat flow [kW]", xlabel="Time [h]", xlim=(0, h.max()))
for ax in axes:
    ax.axvline(2, color="#a9b4b2", lw=0.8, ls=":")
    ax.grid(True)
axes[0].legend(loc="lower right")
axes[2].legend(loc="upper right")

fig.savefig(OUT / "04_lumped_thermal.png")
plt.show()

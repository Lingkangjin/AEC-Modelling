"""1D thermal model: temperature rise along the cell and current maldistribution.

Lower lye flow -> larger temperature rise -> downstream regions draw more
current. The 0D model at the mean temperature is shown for comparison.

Run:  python examples/05_axial_thermal.py
"""

from pathlib import Path

import matplotlib.pyplot as plt

from aec_modelling import AxialThermalModel, Stack, datasets, fit_polarization
from aec_modelling.plotting import use_style

OUT = Path(__file__).parent / "figures"
OUT.mkdir(exist_ok=True)

cell = fit_polarization(datasets.load("sakas")).model
stack = Stack(cell, n_cells=100, cell_area=2.6e4)
model = AxialThermalModel(stack, n_segments=50)

I = stack.current(300.0)
T_in = 343.15

use_style()
fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
flows = (6.0, 8.0, 12.0, 16.0)
shades = plt.get_cmap("Blues")([0.95, 0.75, 0.55, 0.38])
print(f"{'m_lye [kg/s]':>12} {'T_out [C]':>10} {'V_1D [V]':>9} {'V_0D(Tmean)':>12} {'maldist.':>9}")
for m_lye, c in zip(flows, shades):
    r = model.solve(I, T_in, m_lye)
    v0d = float(stack.cell_voltage(I, r.T_mean))
    print(
        f"{m_lye:>12.1f} {r.T_out - 273.15:>10.2f} {r.V_cell:>9.4f} {v0d:>12.4f} "
        f"{100 * r.current_maldistribution:>8.1f}%"
    )
    axes[0].plot(r.profile["z"], r.profile["T"] - 273.15, color=c, label=f"{m_lye:g} kg/s")
    axes[1].plot(r.profile["z"], r.profile["j"], color=c, label=f"{m_lye:g} kg/s")

axes[0].set(
    xlabel="Normalised position along the lye flow [–]",
    ylabel="Temperature [°C]",
    title="Temperature rise along the cell",
)
axes[1].set(
    xlabel="Normalised position along the lye flow [–]",
    ylabel=r"Current density $j$ [mA cm$^{-2}$]",
    title="Resulting current distribution",
)
for ax in axes:
    ax.set_xlim(0, 1)
    ax.legend(title="Lye flow", loc="upper left")
    ax.grid(True)

fig.savefig(OUT / "05_axial_thermal.png")
plt.show()

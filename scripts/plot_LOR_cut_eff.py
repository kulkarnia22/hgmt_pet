import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, AutoMinorLocator, FormatStrFormatter

cuts = [0, 6, 12, 18, 24, 25.5, 27, 28.5, 29]
lor_eff = [0.17, 0.091, 0.088, 0.079, 0.061, 0.057, 0.045, 0.037, 0.019]
#lor_eff = [0.24, 0.091, 0.088, 0.079, 0.061, 0.057, 0.045, 0.037, 0.019]

plt.rcParams.update({
    "figure.figsize": (8, 5),
    "axes.linewidth": 1.5,
    "font.size": 14,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
})

fig, ax = plt.subplots()
ax.plot(cuts, lor_eff, marker='o', linewidth=2)

ax.set_xlabel("Path Length Cut (cm)", fontsize=16)
ax.set_ylabel(r"LOR's per Annihilation", fontsize=16)
ax.set_title("LOR Efficiency vs Path Length Cut", fontsize=18)


# Keep your zoom but give ticks that actually land inside it
ax.set_xlim(0, 30)
#ax.set_ylim(0, 0.30)

ax.xaxis.set_minor_locator(AutoMinorLocator(2))
ax.yaxis.set_minor_locator(AutoMinorLocator(2))


ax.tick_params(which='major', length=8, width=1.5, labelsize=12)
ax.tick_params(which='minor', length=4, width=1.0)

fig.tight_layout()
plt.savefig("plots/loreff_vs_pathlength.png")
plt.show()
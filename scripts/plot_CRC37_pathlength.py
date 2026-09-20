import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, AutoMinorLocator, FormatStrFormatter

CRC = [20.73, 21.30, 21.27, 21.24, 44.72, 58.54, 89.13, 92.83, 77.92]
path_length  = [0, 6, 12, 18, 24, 25.5, 27, 28.5, 29.5]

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
ax.plot(path_length, CRC, marker='o', linewidth=2)

ax.set_xlabel("Path Length Cut(cm)", fontsize=16)
ax.set_ylabel("37 mm Sphere CRC(%)", fontsize=16)
ax.set_title("37 mm Sphere CRC vs Path Length Cut", fontsize=18)

# Keep your zoom but give ticks that actually land inside it
ax.set_xlim(0, 30)
ax.set_ylim(0, 100)

# Minor ticks
ax.xaxis.set_minor_locator(AutoMinorLocator(2))
ax.yaxis.set_minor_locator(AutoMinorLocator(2))

ax.tick_params(which='major', length=8, width=1.5, labelsize=12)
ax.tick_params(which='minor', length=4, width=1.0)

fig.tight_layout()
plt.savefig("plots/crc_vs_path_length_1bil.png")
plt.show()

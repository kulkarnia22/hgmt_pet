import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, AutoMinorLocator, FormatStrFormatter

plt.rcParams.update({
    "figure.figsize": (8, 5),
    "axes.linewidth": 1.5,
    "font.size": 14,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
})

# -------------------------
# User settings
# -------------------------
filename = "data/HGMTNEMAIQ_1st100_truthtest.lor"
num_bins = 60
r_max = 15.0  # cm

# Minimum number of LOR centers required for a radial bin
min_counts_per_bin = 20

# -------------------------
# Read binary LOR file
# -------------------------
data = np.fromfile(filename, dtype=np.float64)

if data.size % 9 != 0:
    raise ValueError(
        f"File contains {data.size} doubles, which is not divisible by 9."
    )

data = data.reshape(-1, 9)

x = data[:, 0]
y = data[:, 1]

r = np.sqrt(x**2 + y**2)

# Keep only finite radii inside the requested range
valid_lors = np.isfinite(r) & (r >= 0.0) & (r <= r_max)
r = r[valid_lors]

# -------------------------
# Radial histogram
# -------------------------
counts, edges = np.histogram(
    r,
    bins=num_bins,
    range=(0.0, r_max)
)

centers = 0.5 * (edges[:-1] + edges[1:])

annulus_areas = np.pi * (
    edges[1:]**2 - edges[:-1]**2
)

# Defensive check
valid_area = annulus_areas > 0.0

count_density = np.full(num_bins, np.nan)

count_density[valid_area] = (
    counts[valid_area] / annulus_areas[valid_area]
)

# Exclude bins whose density estimate is dominated by tiny statistics
valid_bins = (
    valid_area
    & np.isfinite(count_density)
    & (counts >= min_counts_per_bin)
)

relative_density = np.full(num_bins, np.nan)

if not np.any(valid_bins):
    raise RuntimeError(
        "No radial bins passed the minimum-count requirement."
    )

# Normalize by the mean density of only the statistically valid bins
mean_density = np.mean(count_density[valid_bins])

relative_density[valid_bins] = (
    count_density[valid_bins] / mean_density
)

# -------------------------
# Diagnostics
# -------------------------
print(f"Total LOR centers read: {len(data)}")
print(f"LOR centers inside r < {r_max} cm: {len(r)}")
print(f"Valid radial bins: {np.count_nonzero(valid_bins)} / {num_bins}")
print(f"Mean valid-bin density: {mean_density:.6f} LORs/cm^2")

print("\nFirst ten bins:")
for i in range(min(10, num_bins)):
    print(
        f"r = {centers[i]:.3f} cm | "
        f"counts = {counts[i]:6d} | "
        f"area = {annulus_areas[i]:.6f} cm^2 | "
        f"density = {count_density[i]:.6f} | "
        f"relative = {relative_density[i]}"
    )

# -------------------------
# Plot
# -------------------------
fig, ax = plt.subplots()

ax.plot(
    centers[valid_bins],
    relative_density[valid_bins],
    "o-"
)

ax.axhline(1.0, linestyle="--")

ax.set_xlabel("Radius (cm)", fontsize = 14)
ax.set_ylabel("Relative LOR-center Density", fontsize = 14)
ax.set_title("LOR-Center Density vs Radial Position", fontsize = 14)

# Keep your zoom but give ticks that actually land inside it
#ax.set_xlim(0, 15)
ax.set_ylim(0, 1.6)

# Minor ticks
ax.xaxis.set_minor_locator(AutoMinorLocator(2))
ax.yaxis.set_minor_locator(AutoMinorLocator(2))

ax.tick_params(which='major', length=8, width=1.5, labelsize=12)
ax.tick_params(which='minor', length=4, width=1.0)

plt.tight_layout()

plt.savefig(
    "plots/radial_lor_density.png",
    dpi=200
)

plt.show()
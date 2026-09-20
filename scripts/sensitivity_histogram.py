import numpy as np
import matplotlib.pyplot as plt

"""S = np.loadtxt("data/sensitivity.txt")

print(f"Number of voxels: {len(S)}")
print(f"Mean: {np.mean(S):.6f}")
print(f"Median: {np.median(S):.6f}")
print(f"Std: {np.std(S):.6f}")
print(f"Min: {np.min(S):.6f}")
print(f"Max: {np.max(S):.6f}")

plt.figure(figsize=(8,5))
plt.hist(S, bins=100)
plt.xlabel("Sensitivity ratio")
plt.ylabel("Number of voxels")
plt.title("Sensitivity Map Histogram")
plt.grid(True)

plt.figure(figsize=(8,5))
plt.hist(1/S, bins=100)
plt.xlabel("Correction factor (1/S)")
plt.ylabel("Number of voxels")
plt.title("Applied Correction Factor")
plt.grid(True)

plt.show()
plt.savefig("plots/sensitivity_histogram")"""

import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt("data/sensitivity.txt")

x = data[:, 0]
y = data[:, 1]
z = data[:, 2]
r = data[:, 3]
S = data[:, 4]

print("Total sensitivity voxels:", len(S))
print("Mean S:", np.mean(S))
print("Min S:", np.min(S))
print("Max S:", np.max(S))

# Optional: inspect only the central axial slice
# With 1 cm thick z voxels, use a suitable tolerance.
z_tolerance = 0.51
central = np.abs(z) <= z_tolerance

r_plot = r[central]
S_plot = S[central]

# Radial bins from 0 to 15 cm
bin_width = 0.5
bin_edges = np.arange(0.0, 15.0 + bin_width, bin_width)
bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])

radial_mean = np.full(len(bin_centers), np.nan)
radial_std = np.full(len(bin_centers), np.nan)
radial_count = np.zeros(len(bin_centers), dtype=int)

for b in range(len(bin_centers)):
    mask = (
        (r_plot >= bin_edges[b]) &
        (r_plot < bin_edges[b + 1])
    )

    radial_count[b] = np.count_nonzero(mask)

    if radial_count[b] > 0:
        radial_mean[b] = np.mean(S_plot[mask])
        radial_std[b] = np.std(S_plot[mask])

print("\nRadial sensitivity:")
for rc, mean, std, count in zip(
    bin_centers,
    radial_mean,
    radial_std,
    radial_count
):
    print(
        f"r = {rc:5.2f} cm | "
        f"mean S = {mean:8.4f} | "
        f"std = {std:8.4f} | "
        f"N = {count}"
    )

plt.figure(figsize=(8, 5))

plt.errorbar(
    bin_centers,
    radial_mean,
    yerr=radial_std,
    marker="o",
    capsize=3
)

plt.axhline(1.0, linestyle="--")
plt.xlabel("Radius (cm)")
plt.ylabel("Mean relative sensitivity")
plt.title("Sensitivity versus radial position")
plt.grid(True)
plt.tight_layout()
plt.show()

plt.savefig("plots/sensitivity_radial_hist.png")
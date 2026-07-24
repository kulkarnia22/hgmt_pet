import numpy as np
import matplotlib.pyplot as plt

# -------------------------
# User settings
# -------------------------
filename = "data/HGMTNEMAIQ_1st100k_truthtest.lor"
num_bins = 60
r_max = 15.0      # cm

# -------------------------
# Read binary file
# -------------------------
data = np.fromfile(filename, dtype=np.float64)

# Each LOR consists of:
# x, y, z, then 6 covariance values
data = data.reshape(-1, 9)

# Extract center coordinates
x = data[:, 0]
y = data[:, 1]

# Compute radial coordinate
r = np.sqrt(x**2 + y**2)

# -------------------------
# Histogram
# -------------------------
counts, edges = np.histogram(r, bins=num_bins, range=(0, r_max))

# Bin centers for plotting
centers = (edges[:-1] + edges[1:]) / 2

# -------------------------
# Plot
# -------------------------
plt.figure(figsize=(8,5))
plt.plot(centers, counts, 'o')
plt.xlabel("Radius (cm)")
plt.ylabel("Number of LORs")
plt.title("Radial Distribution of LOR Centers")
plt.savefig("plots/rad_dist_plot.png")
plt.show()

# Print some statistics
print(f"Number of LORs: {len(r)}")
print(f"Minimum radius: {r.min():.3f} cm")
print(f"Maximum radius: {r.max():.3f} cm")
print(f"Mean radius: {r.mean():.3f} cm")
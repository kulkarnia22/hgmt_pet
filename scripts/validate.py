import numpy as np
import matplotlib.pyplot as plt

energies = np.fromfile("data/energy_dist.data", dtype=np.float64)
angles = np.fromfile("data/angular_output.data", dtype=np.float64)

E = 511.0
me = 511.0

phi = np.linspace(0.001, np.pi/2 - 0.001, 500)
T = 1022.0 / (3.0 + 4.0 * np.tan(phi)**2)

plt.figure(figsize=(8, 5))

h = plt.hist2d(
    angles,
    energies,
    bins=[200, 200],
    range=[[0, np.pi/2], [0, 360]],
    cmap="viridis"
)

plt.colorbar(label="Counts")
plt.plot(phi, T, "w--", linewidth=2, label="Compton kinematic curve")

plt.xlabel("Primary Scattered Electron Angle Relative to Incoming gamma (rad)", fontsize=13)
plt.ylabel("Primary Scattered Electron Kinetic Energy (keV)", fontsize=13)
plt.title("Compton Kinematics Validation of Primary Scattered Electrons", fontsize=13)
plt.legend()
plt.tight_layout()
plt.savefig("plots/validate.png", dpi=300)
plt.show()
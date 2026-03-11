# %%
import matplotlib.pyplot as plt
import numpy as np
import os

RESULTS_DIR = "../results"

# %%
density_vectors = {}
L_vector = []
for filename in os.listdir(RESULTS_DIR):
    if filename.endswith(".npz"):
        data = np.load(os.path.join(RESULTS_DIR, filename))
        initial_density = float(data["initial_density"])
        density_vectors[initial_density] = {
            'density_vector': data["density_vector"],
            'L': float(data["L"])
        }

delta_x = float(data["delta_x"])
num_particles = int(data["num_particles"])
warm_up_steps = int(data["warm_up_steps"])
simulation_steps = int(data["simulation_steps"])


# %%
fig, ax = plt.subplots(dpi=150)

for initial_density, values in density_vectors.items():
    density_vector = values['density_vector']
    L = values['L']
    x = np.arange(0.5, len(density_vector)) * delta_x
    ax.plot(x, density_vector, label=f"Densidad inicial: {initial_density:.2f}")
    ideal_pressure = initial_density / (1 - (num_particles - 1) / L)
    real_pressure = density_vector[0]
    print(f"Densidad inicial: {initial_density:.2f}, Presión esperada: {ideal_pressure:.2f}, Presión real: {real_pressure:.2f}")

ax.set_xlabel("Distancia")
ax.set_ylabel("Densidad")
ax.legend()
ax.set_title("Densidad en función de la distancia")
ax.grid()
plt.show()



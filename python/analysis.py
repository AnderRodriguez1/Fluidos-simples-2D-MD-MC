# Código encargado de analizar los resultados de las simulaciones y generar gráficos de densidad y función de correlación de par.
import matplotlib.pyplot as plt
import numpy as np
import os
from mpl_toolkits.axes_grid1.inset_locator import inset_axes, mark_inset

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(BASE_DIR, "..", "results")

# Cargar los datos de las simulaciones desde los archivos .npz generados por el script de simulación.
density_vectors = {}
g_r_vectors = {}
for filename in os.listdir(RESULTS_DIR):
    if filename.endswith(".npz"):
        data = np.load(os.path.join(RESULTS_DIR, filename))
        initial_density = float(data["initial_density"])
        density_vectors[initial_density] = data["density_vector"]
        g_r_vectors[initial_density] = data["g_r_vector"]
# Estos valores son constantes, se pueden coger del último archivo y ya
delta_x = float(data["delta_x"])
num_particles = int(data["num_particles"])
warm_up_steps = int(data["warm_up_steps"])
simulation_steps = int(data["simulation_steps"])
delta_r = float(data["delta_r"])

# Generar los gráficos de densidad n(x), con insets para la primera curva
density_items = sorted(density_vectors.items())
num_densities = len(density_items)
fig, axes = plt.subplots(1, num_densities, figsize=(12, 3), dpi=150, constrained_layout=True)
axes = np.atleast_1d(axes)
colors = plt.cm.viridis(np.linspace(0.15, 0.9, num_densities))

for idx, (initial_density, density_vector) in enumerate(density_items):
    ax = axes[idx]
    x = np.arange(0.5, len(density_vector)) * delta_x
    ax.plot(x, density_vector, color=colors[idx], linewidth=0.8)
    L = num_particles / initial_density
    pressure = initial_density / (1 - (num_particles - 1) / L) # Presión esperada
    print(f"Densidad inicial: {initial_density:.2f}, Presión esperada: {pressure:.3f}, Presión real: {density_vector[0]:.3f}")
    ax.set_xlabel("Distancia (x)")
    if idx == 0:
        ax.set_ylabel("Densidad (n(x))")
    ax.set_title(rf"Densidad inicial $\bar{{n}}$={initial_density:.2f}")
    ax.grid(True, alpha=0.35)
    ax.set_xlim(min(x)-1, max(x)+1)
    ax.set_ylim(min(density_vector)-0.1, max(density_vector)+0.1)

    if idx == 0:
        # Inset de zoom solo para la primera curva
        x1 = 0.015 * np.max(x)
        x2 = 0.08 * np.max(x)
        zoom_mask = (x >= x1) & (x <= x2)
        if np.any(zoom_mask):
            y_zoom = density_vector[zoom_mask]
            y_pad = max(0.02, 0.08 * np.ptp(y_zoom))

            axins = inset_axes(ax, width="45%", height="45%", loc="upper right", borderpad=1)
            axins.plot(x, density_vector, color=colors[idx], linewidth=1.2)
            axins.set_xlim(x1, x2)
            axins.set_ylim(np.min(y_zoom) - y_pad, np.max(y_zoom) + y_pad)
            axins.grid(True, alpha=0.2)
            axins.set_xticks([])
            axins.set_yticks([])
            mark_inset(ax, axins, loc1=2, loc2=4, fc="none", ec="0.4", lw=0.8)

plt.show()

# Gráfico de g(r) para cada densidad, con insets para la primera curva.
g_r_items = sorted(g_r_vectors.items())
fig, axes = plt.subplots(1, num_densities, figsize=(12.5, 3), dpi=150, constrained_layout=True)
axes = np.atleast_1d(axes)

for idx, (initial_density, g_r_vector) in enumerate(g_r_items):
    ax = axes[idx]
    r_axis = (np.arange(len(g_r_vector)) + 0.5) * delta_r
    L = num_particles / initial_density
    valid = r_axis <= (L / 2.0)
    r_valid = r_axis[valid]
    g_valid = g_r_vector[valid]

    ax.plot(r_valid, g_valid, color=colors[idx])
    ax.axhline(1.0, color="red", linestyle="--", linewidth=1.0)
    ax.set_xlabel("Distancia absoluta (|x|)")
    if idx == 0:
        ax.set_ylabel("Función de correlación de par (g(|x|))")
    ax.set_title(rf"Densidad inicial $\bar{{n}}$={initial_density:.2f}")
    ax.grid(True, alpha=0.35)
    ax.set_xlim(0, L / 2.0)
    ax.set_ylim(np.min(g_valid) - 0.1, np.max(g_valid) + 0.1)
    print(f"Densidad inicial: {initial_density:.2f}")

    if idx == 0:
        # Inset de zoom solo para la primera curva.
        x1 = 0.028 * np.max(r_axis)
        x2 = 0.08 * np.max(r_axis)
        zoom_mask = (r_axis >= x1) & (r_axis <= x2)
        if np.any(zoom_mask):
            y_zoom = g_r_vector[zoom_mask]
            y_pad = max(0.02, 0.08 * np.ptp(y_zoom))

            axins = inset_axes(ax, width="45%", height="45%", loc="upper right", borderpad=1)
            axins.plot(r_valid, g_valid, color=colors[idx], linewidth=1.2)
            axins.set_xlim(x1, x2)
            axins.set_ylim(np.min(y_zoom) - y_pad, np.max(y_zoom) + y_pad)
            axins.grid(True, alpha=0.2)
            axins.set_xticks([])
            axins.set_yticks([])
            mark_inset(ax, axins, loc1=2, loc2=4, fc="none", ec="0.4", lw=0.8)

plt.show()



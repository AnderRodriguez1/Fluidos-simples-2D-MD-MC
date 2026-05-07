import numpy as np
import matplotlib.pyplot as plt

# Estilo para que parezca de artículo científico
plt.rcParams.update({
    'font.size': 14,
    'axes.labelsize': 14,
    'legend.fontsize': 12,
    'xtick.labelsize': 12,
    'ytick.labelsize': 12,
    'font.family': 'serif'
})

r = np.linspace(0.85, 3.0, 500)
epsilon = 1.0
sigma = 1.0

# Fórmulas
v_repulsivo = epsilon * (sigma / r)**6
v_lj = epsilon * ((sigma / r)**12 - (sigma / r)**6)

plt.figure(figsize=(8, 5))

# Línea del 0
plt.axhline(0, color='black', linewidth=1, linestyle='--')

# Dibujar potenciales
plt.plot(r, v_repulsivo, label=r'Potencial Repulsivo', color='red', linestyle='--', linewidth=2.5)
plt.plot(r, v_lj, label=r'Lennard-Jones', color='blue', linewidth=2.5)

# Marcar el mínimo del pozo L-J
r_min = 2**(1/6) * sigma
plt.plot(r_min, -epsilon/4, 'o', color='blue', markersize=8)
plt.vlines(r_min, -1.5, -epsilon/4, colors='gray', linestyles='dotted')
plt.text(r_min + 0.1, -epsilon/4 - 0.1, r'Mínimo ($-\epsilon / 4$)', verticalalignment='center', color='blue')

# Configuración de ejes
plt.ylim(-0.5, 3.0)
plt.xlim(0.8, 3.0)
plt.xlabel(r'Distancia interpartícula ($r/\sigma$)')
plt.ylabel(r'Energía ($w_{int}/\epsilon$)')
plt.grid(alpha=0.3)
plt.legend(loc='upper right')

# Guardar en PDF (vectorial, perfecto para LaTeX)
plt.tight_layout()
plt.savefig('potenciales_lj_repulsivo.pdf', format='pdf')
plt.show()
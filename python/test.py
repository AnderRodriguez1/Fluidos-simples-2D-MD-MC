"""
Test del modulo mdmc_core (C++ con pybind11).
"""
from mdmc import mdmc_core
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import math

def test_system():
    try:
        # Crear sistema 2D e inicializar particulas en una malla dentro de la caja.
        system = mdmc_core.System(num_particles=4, density=0.5, temperature=1.0)

        # Verificar que el sistema se inicializa correctamente.
        print(f"system.num_particles: {system.num_particles}")
        print(f"system.x: {system.x}")
        print(f"system.y: {system.y}")
        print(f"system.vx: {system.vx}")
        print(f"system.vy: {system.vy}")
        print(f"system.side_length: {system.side_length}")

        # Si se volvió a cambiar la posicion de particulas desde C++, forzar reinicializacion.
        system.initialize_particles()

        # Radio visual aproximado segun densidad areal: rho = N*pi*r^2 / L^2.
        particle_radius = math.sqrt(0.45 / (math.pi * system.density))

        fig, ax = plt.subplots(figsize=(7, 7))

        for xi, yi in zip(system.x, system.y):
            particle = patches.Circle(
                (xi, yi), particle_radius,
                edgecolor='black',
                facecolor='tab:blue',
                alpha=0.8
            )
            ax.add_patch(particle)

        ax.set_xlim(0, system.side_length)
        ax.set_ylim(0, system.side_length)
        ax.set_aspect('equal', adjustable='box')
        ax.set_xlabel("x")
        ax.set_ylabel("y")
        ax.set_title("Inicializacion 2D de particulas")
        ax.grid(alpha=0.2)

        plt.tight_layout()
        plt.show()
    except Exception as e:
        print("Test de System: FALLIDO", e)
        import traceback
        traceback.print_exc()

if __name__ == "__main__":
    test_system()

"""
Test del modulo mdmc_core (C++ con pybind11).
"""
from mdmc import mdmc_core as mdmc
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import math

def test_system():
    try:
        # Crear sistema 2D e inicializar particulas en una malla dentro de la caja.
        system = mdmc.System(num_particles=100, density=0.3, temperature=1.0, r_int=2.5, r_cut=2.5, use_pbc=True, use_lj=True)
        system.initialize_particles_random()
        system.initialize_velocities()

        # Verificar que el sistema se inicializa correctamente.
        print(f"system.num_particles: {system.num_particles}")
        print(f"system.x: {system.x}")
        print(f"system.y: {system.y}")
        print(f"system.vx: {system.vx}")
        print(f"system.vy: {system.vy}")
        print(f"system.side_length: {system.side_length}")
        print(f"system.r_int: {system.r_int}")
        print(f"system.potential_energy: {system.total_potential_energy()}")
        print(f"system.kinetic_energy: {system.total_kinetic_energy()}")

        # Radio visual aproximado segun densidad areal: rho = N*pi*r^2 / L^2.
        particle_radius = system.r_int / 2

        fig, ax = plt.subplots(figsize=(7, 7))

        for xi, yi in zip(system.x, system.y):
            particle = patches.Circle(
                (xi, yi), particle_radius,
                edgecolor='black',
                facecolor='tab:blue',
                alpha=0.8
            )
            ax.add_patch(particle)

        # Escalar flechas para que la mayor tenga longitud visual controlada.
        max_speed = max(math.hypot(vxi, vyi) for vxi, vyi in zip(system.vx, system.vy))
        arrow_length_target = 1.5 * particle_radius
        velocity_scale = (arrow_length_target / max_speed) if max_speed > 0 else 0.0
        u = [vxi * velocity_scale for vxi in system.vx]
        v = [vyi * velocity_scale for vyi in system.vy]

        ax.quiver(
            system.x,
            system.y,
            u,
            v,
            angles='xy',
            scale_units='xy',
            scale=1,
            color='tab:red',
            width=0.004,
            alpha=0.9,
            zorder=3
        )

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

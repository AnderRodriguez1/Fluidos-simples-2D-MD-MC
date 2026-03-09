"""
Test del modulo mdmc_core (C++ con pybind11).
Ejecutar desde la carpeta donde esta el archivo .pyd:
    python test_mdmc.py
"""
from mdmc import mdmc_core
import matplotlib.pyplot as plt
import matplotlib.patches as patches

def test_system():
    try:
        # Sistema de cuatro particulas (variables cogidas para que den enteros)
        system = mdmc_core.System(num_particles=41, density=0.9, temperature=1.0)
        # Verificar que el sistema se inicializa correctamente
        print(f"system.num_particles: {system.num_particles}")
        print(f"system.x: {system.x}")
        print(f"system.vx: {system.vx}")
        print(f"system.length: {system.length}")

        fig, ax = plt.subplots(figsize=(10, 2))

        for xi in system.x:
            rect = patches.Rectangle(
                (xi, 0), 1, 1,
                edgecolor='black',
                facecolor='tab:blue',
                alpha=0.8
            )
            ax.add_patch(rect)

        ax.set_xlim(0, system.length + 1)
        ax.set_ylim(0, 1)
        ax.set_yticks([])
        ax.set_xlabel("x")
        ax.set_title("Gas de Tonks (hard rods en 1D)")

        plt.tight_layout()
        plt.show()
    except AssertionError as e:
        print("Test de System: FALLIDO", e)
        import traceback
        traceback.print_exc()

if __name__ == "__main__":
    test_system()

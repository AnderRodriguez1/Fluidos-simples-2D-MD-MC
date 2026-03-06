"""
Test del modulo mdmc_core (C++ con pybind11).
Ejecutar desde la carpeta donde esta el archivo .pyd:
    python test_mdmc.py
"""
from mdmc import mdmc_core

def test_system():
    try:
        # Sistema de cuatro particulas (variables cogidas para que den enteros)
        system = mdmc_core.System(num_particles=4, density=0.25, temperature=1.0)
        # Verificar que el sistema se inicializa correctamente
        print(f"system.num_particles: {system.num_particles}")
        print(f"system.x: {system.x}")
        print(f"system.y: {system.y}")
        print(f"system.vx: {system.vx}")
        print(f"system.vy: {system.vy}")
        print(f"system.side_length: {system.side_length}")
    except AssertionError as e:
        print("Test de System: FALLIDO", e)
        import traceback
        traceback.print_exc()

if __name__ == "__main__":
    test_system()

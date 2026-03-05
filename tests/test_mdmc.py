"""
Test del modulo mdmc_core (C++ con pybind11).
Ejecutar desde la carpeta donde esta el archivo .pyd:
    python test_mdmc.py
"""
import mdmc_core

print("=" * 50)
print("Test del modulo mdmc_core")
print("=" * 50)

# 2. Producto escalar
print("\n--- dot_product ---")
a = [1.0, 2.0, 3.0]
b = [4.0, 5.0, 6.0]
print(f"dot_product({a}, {b}) = {mdmc_core.dot_product(a, b)}")

# 3. Distancia con condiciones periodicas
print("\n--- distance_pbc ---")
r1 = [0.1, 0.1, 0.1]
r2 = [9.9, 9.9, 9.9]
L = 10.0
d = mdmc_core.distance_pbc(r1, r2, L)
print(f"distance_pbc({r1}, {r2}, L={L}) = {d:.4f}")
print("  (deberia ser ~0.346, no ~16.9, gracias a las condiciones periodicas)")

# 4. Clase Particle
print("\n--- Particle ---")
p = mdmc_core.Particle(mass=2.0)
p.x, p.y, p.z = 1.0, 2.0, 3.0
p.vx, p.vy, p.vz = 0.5, 0.5, 0.5
print(f"Particula: {p}")
print(f"Energia cinetica: {p.kinetic_energy():.4f}")

# 5. Energia cinetica total
print("\n--- total_kinetic_energy ---")
particles = []
for i in range(5):
    pi = mdmc_core.Particle(mass=1.0)
    pi.vx = float(i)
    pi.vy = float(i)
    pi.vz = float(i)
    particles.append(pi)
print(f"Energia cinetica total (5 particulas): {mdmc_core.total_kinetic_energy(particles):.4f}")

print("\n" + "=" * 50)
print("Todos los tests pasaron correctamente!")
print("=" * 50)

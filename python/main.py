"""
Codigo principal para ejecutar la simulación, llama a simulation.run_simulation() con los parámetros deseados y guarda los
resultados en archivos .npz para su posterior análisis.
"""

import simulation
import numpy as np
import os

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(BASE_DIR, "..", "results")

def main():
    num_particles = 41
    densities = [0.5, 0.7, 0.9]
    delta_x = 0.005
    delta_r = 0.001
    eta = 0.25
    warm_up_steps = 10**5
    simulation_steps = 10**8
    os.makedirs(RESULTS_DIR, exist_ok=True)
    
    for density in densities:
        results = simulation.run_simulation(num_particles, density, delta_x, eta, warm_up_steps, simulation_steps, delta_r=delta_r)
        np.savez(os.path.join(RESULTS_DIR, f"density_{density:.3f}.npz"), 
                density_vector = results['density'],
                g_r_vector = results['g_r'],
                initial_density = np.array(density),
                num_particles=np.array(num_particles),
                delta_x=np.array(delta_x),
                delta_r=np.array(delta_r),
                L=np.array(num_particles/density),
                warm_up_steps=np.array(warm_up_steps),
                simulation_steps=np.array(simulation_steps))

if __name__ == "__main__":
    main()
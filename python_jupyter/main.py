import simulation
import numpy as np
import os

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(BASE_DIR, "..", "results")

def main():
    num_particles = 41
    densities = [0.5, 0.7, 0.9]
    delta_x = 0.1
    eta = 0.25
    warm_up_steps = 10**5
    simulation_steps = 10**6
    os.makedirs(RESULTS_DIR, exist_ok=True)
    for density in densities:
        results = simulation.run_simulation(num_particles, density, delta_x, eta, warm_up_steps, simulation_steps)
        np.save(os.path.join(RESULTS_DIR, f"density_{density:.2f}.npy"), results['density'])

if __name__ == "__main__":
    main()
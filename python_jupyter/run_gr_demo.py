import os
import numpy as np
import matplotlib.pyplot as plt

import simulation

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(BASE_DIR, "..", "results")


def main():
    num_particles = 41
    density = 0.7
    delta_x = 0.01
    delta_r = 0.05
    eta = 0.25
    warm_up_steps = 2000
    simulation_steps = 20000

    results = simulation.run_simulation(
        num_particles=num_particles,
        initial_density=density,
        delta_x=delta_x,
        eta=eta,
        warm_up_steps=warm_up_steps,
        simulation_steps=simulation_steps,
        delta_r=delta_r,
        seed=12345,
    )

    g_r = np.asarray(results["g_r"])
    r = (np.arange(len(g_r)) + 0.5) * delta_r

    os.makedirs(RESULTS_DIR, exist_ok=True)
    data_path = os.path.join(RESULTS_DIR, "density_0.700_demo.npz")
    plot_path = os.path.join(RESULTS_DIR, "g_r_demo.png")

    np.savez(
        data_path,
        density_vector=np.asarray(results["density"]),
        g_r_vector=g_r,
        initial_density=np.array(density),
        num_particles=np.array(num_particles),
        delta_x=np.array(delta_x),
        delta_r=np.array(delta_r),
        L=np.array(num_particles / density),
        warm_up_steps=np.array(warm_up_steps),
        simulation_steps=np.array(simulation_steps),
    )

    plt.figure(dpi=150)
    plt.plot(r, g_r, label=f"Densidad inicial: {density:.2f}")
    plt.xlabel("r")
    plt.ylabel("g(r)")
    plt.title("Funcion de correlacion de pares g(r)")
    plt.grid(True)
    plt.legend()
    plt.tight_layout()
    plt.savefig(plot_path)

    print(f"SAVED_PLOT {plot_path}")
    print(f"SAVED_DATA {data_path}")


if __name__ == "__main__":
    main()

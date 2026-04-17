from mdmc import mdmc_core as mdmc
import tqdm
import matplotlib.pyplot as plt

def test_system():
    system = mdmc.System(num_particles=1000, density=0.5, temperature=1.0, r_int=1.0, r_cut=3.0, use_pbc=True, use_lj=True)

    system.initialize_particles_random()
    system.initialize_velocities()

    md_simulation = mdmc.MDSimulation(system, dt=0.001, tau=0.1, r_skin=0.5)

    fig, ax = plt.subplots()
    scatter = ax.scatter(system.x, system.y, s=5, edgecolor='black', facecolor='tab:blue', alpha=0.8)
    ax.set_xlim(0, system.side_length)
    ax.set_ylim(0, system.side_length)

    chunks = 1000
    steps = 100
    pbar = tqdm.tqdm(total=chunks*steps, desc="Running MD Simulation")
    for _ in range(chunks):
        md_simulation.run(steps)
        scatter.set_offsets(list(zip(system.x, system.y)))
        plt.pause(0.001)
        if _ % 100 == 0:
            print(f"Energia potencial total: {system.total_potential_energy():.4f}, Energia cinetica total: {system.total_kinetic_energy():.4f}")
            print(f"Energia total: {system.total_kinetic_energy() + system.total_potential_energy():.4f}")
        pbar.update(steps)

if __name__ == "__main__":
    test_system()
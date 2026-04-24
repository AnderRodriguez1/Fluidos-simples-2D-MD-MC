from mdmc import mdmc_core as mdmc
import tqdm
import numpy as np
import os
import matplotlib.pyplot as plt
from matplotlib import animation


def test_system(
    save_gif=True,
    gif_path="results/md_simulation.gif",
    fps=25,
    steps_per_frame=50,
    chunks=1000
):
    system = mdmc.System(
        num_particles=1000,
        density=0.5,
        temperature=1.0,
        r_int=1.0,
        r_cut=3.0,
        use_pbc=False,
        use_lj=True
    )

    system.initialize_particles_random()
    system.initialize_velocities()

    md_simulation = mdmc.MDSimulation(system, dt=0.001, tau=0.1, r_skin=0.5)

    project_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    if not os.path.isabs(gif_path):
        gif_path = os.path.join(project_root, gif_path)

    fig, ax = plt.subplots()
    scatter = ax.scatter(system.x, system.y, s=5, edgecolor="black", facecolor="tab:blue", alpha=0.8)
    ax.set_xlim(0, system.side_length)
    ax.set_ylim(0, system.side_length)
    ax.set_aspect("equal", adjustable="box")

    pbar = tqdm.tqdm(total=chunks * steps_per_frame, desc="Running MD Simulation")

    if save_gif:
        gif_dir = os.path.dirname(gif_path)
        if gif_dir:
            os.makedirs(gif_dir, exist_ok=True)

        writer = animation.PillowWriter(fps=fps)
        print(f"Guardando GIF en: {os.path.abspath(gif_path)}")

        with writer.saving(fig, gif_path, dpi=130):
            for _ in range(chunks):
                md_simulation.run(steps_per_frame)
                potential_energy = system.total_potential_energy() / system.num_particles
                kinetic_energy = system.total_kinetic_energy() / system.num_particles
                print(f"Energia potencial por partícula: {potential_energy:.4f}")
                print(f"Energia cinética por partícula: {kinetic_energy:.4f}")
                scatter.set_offsets(np.column_stack((system.x, system.y)))
                fig.canvas.draw()
                writer.grab_frame()
                pbar.update(steps_per_frame)
    else:
        for _ in range(chunks):
            md_simulation.run(steps_per_frame)
            pbar.update(steps_per_frame)

    pbar.close()
    plt.close(fig)


if __name__ == "__main__":
    test_system(save_gif=True, gif_path="results/md_simulation.gif", fps=10, steps_per_frame=50)
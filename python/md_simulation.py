from mdmc import mdmc_core as mdmc
import numpy as np
import tqdm
from pathlib import Path

def run_md_simulation(num_particles, density, temperature, equil_steps, measure_steps, delta_x, delta_r, 
                      output_file, seed=None, r_int=1.0, r_cut=2.5, r_skin=0.5, dt=0.001, 
                      tau=0.1, sample_stride=100, use_pbc=False, use_lj=False):
    """
    Funcion para hacer simulación de dinámica molecular 2D. Guarda un .npz con los resultados.
    """

    if seed is not None:
        system = mdmc.System(num_particles=num_particles, density=density, temperature=temperature, r_int=r_int, r_cut=r_cut, seed=seed, use_pbc=use_pbc, use_lj=use_lj)
    else:
        system = mdmc.System(num_particles=num_particles, density=density, temperature=temperature, r_int=r_int, r_cut=r_cut, use_pbc=use_pbc, use_lj=use_lj)

    #system.initialize_particles_random()
    system.initialize_velocities()

    md_simulation = mdmc.MDSimulation(system=system, dt=dt, tau=tau, r_skin=r_skin)

    observables = mdmc.Observables(system=system, delta_x=delta_x, delta_r=delta_r)

    # Fase de equilibrio
    chunks = 1000 if equil_steps >= 1000 else 1
    steps = equil_steps // chunks
    remaining_steps = equil_steps % chunks

    pbar = tqdm.tqdm(total=equil_steps, desc="Equilibrando")
    for _ in range(chunks):
        md_simulation.run(steps)
        pbar.update(steps)
    if remaining_steps > 0:
        md_simulation.run(remaining_steps)
        pbar.update(remaining_steps)
    pbar.close()

    # Fase de medición
    if sample_stride <= 0:
        raise ValueError("sample_stride debe ser un entero positivo.")

    full_blocks = measure_steps // sample_stride
    remaining_steps = measure_steps % sample_stride
    temperatures = []
    pbar = tqdm.tqdm(total=measure_steps, desc="Midiendo")
    for _ in range(full_blocks):
        md_simulation.run(sample_stride)
        observables.accumulate(system.x, system.y)
        K = system.total_kinetic_energy()
        grados_libertad = num_particles - (1 if use_pbc else 0) # Los doses se cancelan
        T = K / grados_libertad
        temperatures.append(T)
        pbar.update(sample_stride)
    if remaining_steps > 0:
        md_simulation.run(remaining_steps)
        observables.accumulate(system.x, system.y)
        pbar.update(remaining_steps)
    pbar.close()

    # Guardar resultados en un archivo .npz

    u_int_mean = observables.get_mean_potential_energy() / num_particles
    u_int_dispersion = observables.get_potential_energy_dispersion() / num_particles

    output_path = Path(output_file)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    np.savez(output_path,
             method="md",
             pbc=use_pbc,
             lj=use_lj,
             num_particles=num_particles,
             density=density,
             temperature=temperature,
             equil_steps=equil_steps,
             measure_steps=measure_steps,
             sample_stride=sample_stride,
             r_int=r_int,
             r_cut=r_cut,
             r_skin=r_skin,
             dt=dt,
             tau=tau,
             delta_x=delta_x,
             delta_r=delta_r,
             x_values=observables.get_x_values(),
             y_values=observables.get_y_values(),
             r_values=observables.get_r_values(),
             g_r=observables.get_g_r(),
             density_profile=observables.get_density(),
             u_int_mean=u_int_mean,
             u_int_dispersion=u_int_dispersion,
             temperatures=np.array(temperatures, dtype=float))




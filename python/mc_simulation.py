from mdmc import mdmc_core as mdmc
import numpy as np
import tqdm
from pathlib import Path

def run_mc_simulation(num_particles, density, temperature, equil_steps, measure_steps, eta, output_file,
                      delta_x, delta_r,seed=None, sample_stride=100, use_pbc=False, use_lj=False):
    """
    Ejecuta la simulación de Monte Carlo para un sistema de partículas en 2D y genera un .npz con los resultados.
    """
    system = mdmc.System(num_particles=num_particles, density=density, temperature=temperature, use_pbc=use_pbc, use_lj=use_lj)

    if seed is not None:
        mcsimulation = mdmc.MCSimulation(system, eta=eta, seed=seed)
    else:
        mcsimulation = mdmc.MCSimulation(system, eta=eta)

    observables = mdmc.Observables(system, delta_x, delta_r)


    # Ajustar eta
    patience = 10
    patience_counter = 0
    target_acceptance = 0.5
    tolerance = 0.05
    for _ in range(10000):
        mcsimulation.mc_step()
        mcsimulation.adjust_eta()
        rate = mcsimulation.acceptance_rate

        if abs(rate - target_acceptance) < tolerance:
            patience_counter += 1
            if patience_counter >= patience:
                break
        else:
            patience_counter = 0



    # Fase de equilibrio
    chunks = 1000 if equil_steps >= 1000 else 1
    steps = equil_steps // chunks
    remaining_steps = equil_steps % chunks

    pbar = tqdm.tqdm(total=equil_steps, desc="Equilibrando")
    for _ in range(chunks):
        mcsimulation.run(steps)
        pbar.update(steps)
    if remaining_steps > 0:
        mcsimulation.run(remaining_steps)
        pbar.update(remaining_steps)
    pbar.close()

    # Fase de medición
    if sample_stride <= 0:
        raise ValueError("sample_stride debe ser un entero positivo.")

    full_blocks = measure_steps // sample_stride
    remaining_steps = measure_steps % sample_stride

    pbar = tqdm.tqdm(total=measure_steps, desc="Midiendo")
    for _ in range(full_blocks):
        mcsimulation.run(sample_stride)
        observables.accumulate(system.x, system.y)
        pbar.update(sample_stride)
    if remaining_steps > 0:
        mcsimulation.run(remaining_steps)
        observables.accumulate(system.x, system.y)
        pbar.update(remaining_steps)
    pbar.close()

    # Guardar resultados en un archivo .npz

    u_int_mean = observables.get_mean_potential_energy() / num_particles
    u_int_dispersion = observables.get_potential_energy_dispersion() / num_particles
    e_k_mean = observables.get_mean_kinetic_energy() / num_particles
    total_energy_mean = observables.get_mean_total_energy() / num_particles
    total_energy_dispersion = observables.get_energy_dispersion() / num_particles

    output_path = Path(output_file)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    np.savez(output_path,
             method="mc",
             pbc=use_pbc,
             lj=use_lj,
             num_particles=num_particles,
             density=density,
             temperature=temperature,
             equil_steps=equil_steps,
             measure_steps=measure_steps,
             sample_stride=sample_stride,
             eta=eta,
             delta_x=delta_x,
             delta_r=delta_r,
             x_values=observables.get_x_values(),
             y_values=observables.get_y_values(),
             r_values=observables.get_r_values(),
             g_r=observables.get_g_r(),
             density_profile=observables.get_density(),
             u_int_mean=u_int_mean,
             u_int_dispersion=u_int_dispersion,
             e_k_mean=e_k_mean,
             total_energy_mean=total_energy_mean,
             total_energy_dispersion=total_energy_dispersion)
    

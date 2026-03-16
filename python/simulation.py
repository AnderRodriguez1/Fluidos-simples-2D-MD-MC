"""
Codigo que incluye la funcion encargada de ejecutar la simulacion de Monte Carlo, utilizando el modulo mdmc_core 
(C++ con pybind11) para la parte computacional y gestionando el proceso de ajuste de eta y toma de datos.
"""

from mdmc import mdmc_core as mdmc
import tqdm
import numpy as np

def run_simulation(num_particles, initial_density, delta_x, eta, warm_up_steps, simulation_steps, target_acceptance_rate=0.5,
                   tolerance=0.05, seed=None, delta_r=0.1):
    """
    Funcion encargada de ejecutar la simulacion de Monte Carlo.
    
    Args:
        - num_particles: numero de particulas
        - initial_density: densidad inicial del sistema
        - delta_x: valor de la separación entre celdas para la discretización con M
        - eta: amplitud de la gaussiana para la función de aceptación
        - warm_up_steps: número de pasos de calentamiento (equilibración)
        - simulation_steps: número de pasos de simulación (toma de datos)
        - delta_r: ancho de bin para calcular g(r)
    Returns:
        - observables: diccionario con observables calculados durante la simulación
    """
    system = mdmc.System(num_particles, initial_density, temperature=1.0)
    observables = mdmc.Observables(system, delta_x, delta_r)
    
    if seed is None:
        seed = np.random.randint(1, 2**31 - 1)
    mc_simulation = mdmc.MCSimulation(system, eta, seed)

    observables_dict = {}

    max_steps = 10**6  
    steps = 0
    successful_acceptance = 0
    required_successes = 10

    while successful_acceptance < required_successes and steps < max_steps:
        mc_simulation.mc_step()
        steps += 1
        
        if abs(mc_simulation.acceptance_rate - target_acceptance_rate) <= tolerance:
            successful_acceptance += 1
        else:
            successful_acceptance = 0 
            mc_simulation.adjust_eta(target_acceptance_rate)
            
    if steps >= max_steps:
        print(f"Warning: Maximum number of steps reached while trying to adjust eta. Final acceptance rate: {mc_simulation.acceptance_rate:.2f}")
    else:
        print(f"Eta adjusted (Eta: {mc_simulation.eta:.4f}), acceptance rate: {mc_simulation.acceptance_rate:.3f} after {steps} steps.")

    chunk_size = 10000
    with tqdm.tqdm(total=warm_up_steps + simulation_steps, desc=f"Density: {initial_density}") as pbar:
        for _ in range(warm_up_steps // chunk_size):
            mc_simulation.run(chunk_size)
            pbar.update(chunk_size)
        # pasos restantes
        remaining = warm_up_steps % chunk_size
        if remaining > 0:
            mc_simulation.run(remaining)
            pbar.update(remaining)
        
        for _ in range(simulation_steps // chunk_size):
            mc_simulation.run(chunk_size, observables)
            pbar.update(chunk_size)

        remaining = simulation_steps % chunk_size
        if remaining > 0:
            mc_simulation.run(remaining, observables)
            pbar.update(remaining)

    density_vector = observables.get_density()
    g_r_vector = observables.get_g_r()
    observables_dict['density'] = density_vector
    observables_dict['g_r'] = g_r_vector

    return observables_dict
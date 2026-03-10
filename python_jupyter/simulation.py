from mdmc import mdmc_core as mdmc
import tqdm
import numpy as np

def run_simulation(num_particles, initial_density, delta_x, eta, warm_up_steps, simulation_steps, target_acceptance_rate=0.5,
                   tolerance=0.05, seed=None):
    """
    Funcion encargada de ejecutar la simulacion de Monte Carlo.

    Args:
        - num_particles: numero de particulas
        - initial_density: densidad inicial del sistema
        - delta_x: valor de la separación entre celdas para la discretización con M
        - eta: amplitud de la gaussiana para la función de aceptación
        - warm_up_steps: número de pasos de calentamiento (equilibración)
        - simulation_steps: número de pasos de simulación (toma de datos)
    Returns:
        - observables: diccionario con los observables calculados durante la simulación (por ahora solo n(x))
    """
    # Inicializar el sistema con las condiciones dadas (la temperatura se fija a 1.0)
    system = mdmc.System(num_particles, initial_density, temperature=1.0)

    observables = mdmc.Observables(system, delta_x)
    if seed is None:
        seed = np.random.randint(1, 2**31 - 1)
    mc_simulation = mdmc.MCSimulation(system, eta, seed)

    observables_dict = {}
    max_steps = 10**6  # Número máximo de pasos para ajustar eta
    steps = 0

    while (abs(mc_simulation.acceptance_rate - target_acceptance_rate) > tolerance and steps < max_steps):
        mc_simulation.mc_step()
        mc_simulation.adjust_eta(target_acceptance_rate)
        steps += 1
        if steps == max_steps:
            print("Warning: Maximuma number of steps reached while trying to adjust eta. Final acceptance rate: {:.2f}".format(mc_simulation.acceptance_rate))
    print(f"Eta adjusted (Eta: {mc_simulation.eta}), final acceptance rate: {mc_simulation.acceptance_rate:.2f} after {steps} steps.")

    pbar = tqdm.tqdm(total=warm_up_steps + simulation_steps, desc=f"Running simulation, density: {initial_density}")

    for _ in range(warm_up_steps):
        mc_simulation.mc_step()
        pbar.update(1)
    
    for _ in range(simulation_steps):
        mc_simulation.mc_step()
        observables.accumulate(system.x)
        pbar.update(1)

    density_vector = observables.get_density()
    observables_dict['density'] = density_vector

    return observables_dict
    
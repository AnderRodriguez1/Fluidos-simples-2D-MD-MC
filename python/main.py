import md_simulation
import mc_simulation
from pathlib import Path

# Parámetros
NUM_PARTICLES = 10**3
N_LIST = [1000]
DENSITIES = [0.2, 0.4, 0.6, 0.8]
TEMPERATURES = [1.0]
EQUIL_STEPS = 10**5
MEASURE_STEPS = 10**6
DELTA_X = 0.1
DELTA_R = 0.1
ETA = 0.5
SAMPLE_STRIDE = 100
USE_PBC = False # Condiciones de contorno periodicas
USE_LJ = False # Usar potencial de Lennard-Jones en la dinámica molecular
TRAJECTORY_PARTICLE_INDEX = None # Índice de la partícula a rastrear en la dinámica molecular (None para elegir aleatoriamente)

BOOL_OPTIONS = [True, False]
TRUE_OPTION = [True]
FALSE_OPTION = [False]

# Para dinamica molecular
R_INT = 1.0
R_CUT = 2.5
R_SKIN = 0.5
DT = 0.001
TAU = 0.01

MAIN_PATH = Path(__file__)
OUTPUT_DIR = MAIN_PATH.parent.parent / "results"

def main():
    
    for temperature in TEMPERATURES:
        print(f"Simulando para temperatura={temperature}...")
        for density in DENSITIES:
            print(f"Simulando para densidad={density}...")
            for num_particles in N_LIST:
                for use_pbc in BOOL_OPTIONS:
                    for use_lj in BOOL_OPTIONS:
                        print(f"Simulando para N={num_particles} partículas, PBC={use_pbc}, LJ={use_lj}...")

                        # # Simulación monte carlo
                        # mc_output_file = OUTPUT_DIR / f"mc_simulation_N{num_particles}_rho{density}_T{temperature}_PBC{use_pbc}_LJ{use_lj}_Thermostat_True.npz"

                        # mc_simulation.run_mc_simulation(num_particles=num_particles,
                        #                             density=density,
                        #                             temperature=temperature,
                        #                             equil_steps=EQUIL_STEPS,
                        #                             measure_steps=MEASURE_STEPS,
                        #                             delta_x=DELTA_X,
                        #                             delta_r=DELTA_R,
                        #                             eta=ETA,
                        #                             output_file=mc_output_file,
                        #                             sample_stride=SAMPLE_STRIDE,
                        #                             use_pbc=use_pbc,
                        #                             use_lj=use_lj)
                        
                        # Simulación dinámica molecular
                        md_output_file = OUTPUT_DIR / f"md_simulation_N{num_particles}_rho{density}_T{temperature}_PBC{use_pbc}_LJ{use_lj}_Thermostat_True.npz"

                        trajectory_idx_for_case = TRAJECTORY_PARTICLE_INDEX
                        if trajectory_idx_for_case is not None and (trajectory_idx_for_case < 0 or trajectory_idx_for_case >= num_particles):
                            print(
                                f"  - trajectory_particle_index={trajectory_idx_for_case} fuera de rango para N={num_particles}; se usará la partícula rastreada por Observables."
                            )
                            trajectory_idx_for_case = None

                        md_simulation.run_md_simulation(num_particles=num_particles,
                                                    density=density,
                                                    temperature=temperature,
                                                    equil_steps=EQUIL_STEPS,
                                                    measure_steps=MEASURE_STEPS,
                                                    delta_x=DELTA_X,
                                                    delta_r=DELTA_R,
                                                    r_int=R_INT,
                                                    r_cut=R_CUT,
                                                    r_skin=R_SKIN,
                                                    dt=DT,
                                                    tau=TAU,
                                                    output_file=md_output_file,
                                                    sample_stride=SAMPLE_STRIDE,
                                                    use_pbc=use_pbc,
                                                    use_lj=use_lj,
                                                    trajectory_particle_index=trajectory_idx_for_case)

if __name__ == "__main__":
    main()
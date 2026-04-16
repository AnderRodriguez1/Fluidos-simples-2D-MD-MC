import md_simulation
import mc_simulation
from pathlib import Path

# Parámetros
NUM_PARTICLES = 10**3
N_LIST = [64, 100, 200, 300, 400, 500, 600, 800, 1000, 1500, 2000]
DENSITY = 0.8
TEMPERATURE = 1.0
EQUIL_STEPS = 10**5
MEASURE_STEPS = 10**6
DELTA_X = 0.1
DELTA_R = 0.1
ETA = 0.5
SAMPLE_STRIDE = 100
USE_PBC = False # Condiciones de contorno periodicas
USE_LJ = False # Usar potencial de Lennard-Jones en la dinámica molecular

# Para dinamica molecular
R_INT = 1.0
R_CUT = 2.5
R_SKIN = 0.5
DT = 0.001
TAU = 0.1

MAIN_PATH = Path(__file__)
OUTPUT_DIR = MAIN_PATH.parent.parent / "results"

def main():

    for num_particles in N_LIST:

        print(f"Simulando para N={num_particles} partículas...")

        # Simulación monte carlo
        mc_output_file = OUTPUT_DIR / f"mc_simulation_N{num_particles}_rho{DENSITY}_T{TEMPERATURE}_PBC{USE_PBC}_LJ{USE_LJ}.npz"

        mc_simulation.run_mc_simulation(num_particles=num_particles,
                                    density=DENSITY,
                                    temperature=TEMPERATURE,
                                    equil_steps=EQUIL_STEPS,
                                    measure_steps=MEASURE_STEPS,
                                    delta_x=DELTA_X,
                                    delta_r=DELTA_R,
                                    eta=ETA,
                                    output_file=mc_output_file,
                                    sample_stride=SAMPLE_STRIDE,
                                    use_pbc=USE_PBC,
                                    use_lj=USE_LJ)
        
        # Simulación dinámica molecular
        md_output_file = OUTPUT_DIR / f"md_simulation_N{num_particles}_rho{DENSITY}_T{TEMPERATURE}_PBC{USE_PBC}_LJ{USE_LJ}.npz"

        md_simulation.run_md_simulation(num_particles=num_particles,
                                    density=DENSITY,
                                    temperature=TEMPERATURE,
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
                                    use_pbc=USE_PBC,
                                    use_lj=USE_LJ)

if __name__ == "__main__":
    main()
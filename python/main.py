import md_simulation
import mc_simulation
from pathlib import Path

# Parámetros
NUM_PARTICLES = 10**3
DENSITY = 0.8
TEMPERATURE = 1.0
EQUIL_STEPS = 10**3
MEASURE_STEPS = 10**4
DELTA_X = 0.1
DELTA_R = 0.1
ETA = 0.5
SAMPLE_STRIDE = 100
USE_PBC = True # Condiciones de contorno periodicas

# Para dinamica molecular
R_INT = 1.0
R_CUT = 2.5
R_SKIN = 0.5
DT = 0.001
TAU = 0.1

MAIN_PATH = Path(__file__)
OUTPUT_DIR = MAIN_PATH.parent.parent / "results"

def main():
    # Simulación monte carlo
    mc_output_file = OUTPUT_DIR / f"mc_simulation_N{NUM_PARTICLES}_rho{DENSITY}_T{TEMPERATURE}_PBC{USE_PBC}.npz"

    mc_simulation.run_mc_simulation(num_particles=NUM_PARTICLES,
                                  density=DENSITY,
                                  temperature=TEMPERATURE,
                                  equil_steps=EQUIL_STEPS,
                                  measure_steps=MEASURE_STEPS,
                                  delta_x=DELTA_X,
                                  delta_r=DELTA_R,
                                  eta=ETA,
                                  output_file=mc_output_file,
                                  sample_stride=SAMPLE_STRIDE,
                                  use_pbc=USE_PBC)
    
    # Simulación dinámica molecular
    md_output_file = OUTPUT_DIR / f"md_simulation_N{NUM_PARTICLES}_rho{DENSITY}_T{TEMPERATURE}_PBC{USE_PBC}.npz"

    md_simulation.run_md_simulation(num_particles=NUM_PARTICLES,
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
                                  use_pbc=USE_PBC)

if __name__ == "__main__":
    main()
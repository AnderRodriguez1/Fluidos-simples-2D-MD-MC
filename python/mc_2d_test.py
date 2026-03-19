from mdmc import mdmc_core as mdmc
import matplotlib.pyplot as plt
import numpy as np

def test_system():
    system = mdmc.System(num_particles=25, density=0.5, temperature=1.0)
    mcsimulation = mdmc.MCSimulation(system, eta=0.1)

    for _ in range(10000):
        mcsimulation.mc_step()
        mcsimulation.adjust_eta()
        
    print(f"Acceptance rate: {mcsimulation.acceptance_rate:.2f}, Eta: {mcsimulation.eta:.4f}")
    
    for _ in range(1000):
        mcsimulation.mc_step()
    print(f"Tamaño del sistema: {system.side_length:.2f} x {system.side_length:.2f}")
    print(f"Minimo de x: {np.min(system.x)}, Maximo de x: {np.max(system.x)}")
    print(f"Minimo de y: {np.min(system.y)}, Maximo de y: {np.max(system.y)}")

    energy = system.total_energy()
    print(f"Energia total del sistema: {energy:.4f}")

if __name__ == "__main__":
    test_system()
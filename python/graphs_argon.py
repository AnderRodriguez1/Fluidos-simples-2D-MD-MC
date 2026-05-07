import numpy as np
import matplotlib.pyplot as plt
from scipy.special import j0  # Función de Bessel para 2
from pathlib import Path

ROOT_PATH = Path(__file__).parent.parent
RESULTS_DIR = ROOT_PATH / "results_argon_2"
MD_PATH = RESULTS_DIR / "md_simulation_N1000_rho0.75_T0.5_PBCTrue_LJTrue_Thermostat_True.npz"
MC_PATH = RESULTS_DIR / "mc_simulation_N1000_rho0.75_T0.5_PBCTrue_LJTrue_Thermostat_True.npz"

def compute_Sq_2d(q_array, r, g_r, density):
    """
    Calcula el Factor de Estructura S(q) en 2D a partir de g(r).
    """
    h_r = g_r - 1.0  # Función de correlación total
    
    # Truco de broadcasting: q_array se hace columna (N, 1) y r fila (1, M)
    # Así j0 evalúa todas las combinaciones de q y r en una matriz
    qr_matrix = q_array[:, None] * r[None, :]
    
    # El integrando en 2D: r * J0(q*r) * h(r)
    integrand = r * j0(qr_matrix) * h_r
    
    # Integramos usando la regla del trapecio a lo largo del eje r (axis=1)
    S_q = 1.0 + 2.0 * np.pi * density * np.trapezoid(integrand, x=r, axis=1)
    
    return S_q

def extract_g_r(file_path):
    """
    Extrae g(r) y r desde un archivo .npz generado por las simulaciones.
    Se asume que el archivo contiene arrays 'r' y 'g_r'.
    """
    data = np.load(file_path)
    r = data['r_values']
    g_r = data['g_r']
    temp = data['temperature']
    print(f"Temperatura: {temp}")
    return r, g_r

def plot_Sq(q_array, S_q_md, S_q_mc):
    """
    Grafica S(q) para ambas simulaciones.
    """
    sigma_argon = 3.40 # Angstroms

    # Convertir el eje X a unidades reales
    q_real = q_array / sigma_argon

    plt.figure(figsize=(10, 6))
    plt.plot(q_real, S_q_md, label='Dinámica Molecular', color='blue', lw=2)
    plt.plot(q_real, S_q_mc, label='Monte Carlo', color='orange', linestyle='--', lw=2)

    # Añadir la referencia experimental (ej. el líquido expandido del paper)
    plt.axvline(x=1.73, color='red', linestyle=':', label='Exp. Taub et al. (Líquido)')

    plt.xlabel(r'Momento transferido $Q \ (\AA^{-1})$', fontsize=14)
    plt.ylabel(r'Factor de Estructura $S(Q)$', fontsize=14)
    plt.title('Difracción de Neutrones Simulada (Argón 2D)', fontsize=18)
    plt.legend()
    plt.grid(True)
    plt.xlim(0, 6) # Enfocar en la zona interesante (q reales)
    plt.show()

def plot_g_r(r, g_r_md, g_r_mc):
    """
    Grafica g(r) para ambas simulaciones.
    """

    real_r = r * 3.40 # Convertir a Angstroms usando sigma del Argón

    plt.figure(figsize=(10, 6))
    plt.plot(real_r, g_r_md, label='Dinámica Molecular', color='blue', lw=2)
    plt.plot(real_r, g_r_mc, label='Monte Carlo', color='orange', linestyle='--', lw=2)

    plt.xlabel(r'Distancia $r \ (\AA)$', fontsize=14)
    plt.ylabel(r'Función de Correlación de Par $g(r)$', fontsize=14)
    plt.title('Función de Correlación de Par Simulada (Argón 2D)', fontsize=18)
    plt.legend()
    plt.grid(True)
    plt.xlim(0, 30)
    plt.show()

def main():
    # Extraer g(r) de ambos archivos
    r_md, g_r_md = extract_g_r(MD_PATH)
    r_mc, g_r_mc = extract_g_r(MC_PATH)
    
    # Definir un rango de q para calcular S(q)
    q_array = np.linspace(0.1, 20.0, 200)  # Ajustar según el rango de interés
    
    # Calcular S(q) para ambas simulaciones
    density = 0.75  # Densidad usada en las simulaciones
    S_q_md = compute_Sq_2d(q_array, r_md, g_r_md, density)
    S_q_mc = compute_Sq_2d(q_array, r_mc, g_r_mc, density)
    
    # Graficar los resultados
    plot_Sq(q_array, S_q_md, S_q_mc)
    plot_g_r(r_md, g_r_md, g_r_mc)
if __name__ == "__main__":
    main()

from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

# ===== RUTAS =====
REPO_ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = REPO_ROOT / "results"
OUT_DIR = RESULTS_DIR / "plots"

def load_case(path: Path):
    if not path.exists():
        raise FileNotFoundError(f"No existe el archivo: {path}")

    data = np.load(path, allow_pickle=True)
    return {
        "method": str(data["method"]),
        "N": int(data["num_particles"]),
        "rho": float(data["density"]),
        "r": np.array(data["r_values"], dtype=float),
        "g_r": np.array(data["g_r"], dtype=float),
        "u_int_mean": float(data["u_int_mean"]),
        "u_int_dispersion": float(data["u_int_dispersion"]),
        # Extraemos si es PBC o no mirando el nombre del archivo
        "pbc": "PBCTrue" in path.name,
        # Extraemos si es Lennard-Jones mirando el nombre del archivo (si existe esa convención)
        "use_lj": "LJTrue" in path.name
    }

def compute_energy_from_gr(r, g_r, density, use_lj=False):
    """Infiere la energia potencial con la integral de g(r) y la densidad"""
    valid_idx = r > 0
    r_valid = r[valid_idx]
    
    if use_lj:
        # V(r) = r^{-12} - r^{-6}. Al multiplicar por r, queda r^{-11} - r^{-5}
        v_r = (1.0 / (r_valid**11)) - (1.0 / (r_valid**5))
    else:
        # V(r) = r^{-6}. Al multiplicar por r, queda r^{-5}
        v_r = 1.0 / (r_valid**5)
        
    integrand = np.pi * density * g_r[valid_idx] * v_r
    return np.trapezoid(integrand, r_valid)

def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # Buscar todos los archivos de simulaciones MC y MD
    mc_files = list(RESULTS_DIR.glob("mc_simulation_N*.npz"))
    md_files = list(RESULTS_DIR.glob("md_simulation_N*.npz"))

    # Cargar y ordenar por N
    mc_cases = sorted([load_case(f) for f in mc_files], key=lambda c: c["N"])
    md_cases = sorted([load_case(f) for f in md_files], key=lambda c: c["N"])

    # Separar en listas PBC y No PBC
    mc_pbc = [c for c in mc_cases if c["pbc"]]
    mc_nopbc = [c for c in mc_cases if not c["pbc"]]
    
    md_pbc = [c for c in md_cases if c["pbc"]]
    md_nopbc = [c for c in md_cases if not c["pbc"]]

    print("--- Análisis de Energía y Validación Termodinámica ---")
    for case in mc_cases + md_cases:
        u_inferida = compute_energy_from_gr(case["r"], case["g_r"], case["rho"], case.get("use_lj", False))
        pbc_str = "PBC" if case["pbc"] else "Sin PBC"
        lj_str = "LJ" if case.get("use_lj", False) else "Repulsivo"
        print(f"[{case['method'].upper()} {pbc_str} {lj_str} N={case['N']}] Energía Simulada: {case['u_int_mean']:.5f} | Inferida g(r): {u_inferida:.5f}")

    print("\n--- Comparación Detallada de Energía para N=2000 ---")
    for case in mc_cases + md_cases:
        if case["N"] == 2000:
            u_inferida = compute_energy_from_gr(case["r"], case["g_r"], case["rho"], case.get("use_lj", False))
            pbc_str = "PBC" if case["pbc"] else "Sin PBC"
            lj_str = "LJ" if case.get("use_lj", False) else "Repulsivo"
            error_relativo = abs(case["u_int_mean"] - u_inferida) / abs(case["u_int_mean"]) * 100 if case["u_int_mean"] != 0 else 0
            print(f"[{case['method'].upper()} {pbc_str} {lj_str}]")
            print(f"  Energía media simulada : {case['u_int_mean']:.5f}")
            print(f"  Energía inferida g(r)  : {u_inferida:.5f}")
            print(f"  Error relativo         : {error_relativo:.2f}%\n")

    # 1) Convergencia de la Energía Media con N (Comparando PBC vs No PBC)
    plt.figure(figsize=(8, 5))
    if mc_pbc:
        plt.plot([c["N"] for c in mc_pbc], [c["u_int_mean"] for c in mc_pbc], 'o-', label="MC (con PBC)", color="purple")
    if mc_nopbc:
        plt.plot([c["N"] for c in mc_nopbc], [c["u_int_mean"] for c in mc_nopbc], 'o--', label="MC (sin PBC)", color="mediumorchid", markerfacecolor='none')
        
    if md_pbc:
        plt.plot([c["N"] for c in md_pbc], [c["u_int_mean"] for c in md_pbc], 's-', label="MD (con PBC)", color="orange")
    if md_nopbc:
        plt.plot([c["N"] for c in md_nopbc], [c["u_int_mean"] for c in md_nopbc], 's--', label="MD (sin PBC)", color="goldenrod", markerfacecolor='none')

    plt.xlabel("N")
    plt.ylabel(r"$\langle U \rangle / N$")
    plt.title("Convergencia de la Energía Potencial (PBC vs Abierto)")
    plt.grid(alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(OUT_DIR / "energy_convergence_pbc_vs_open.png", dpi=160)
    plt.close()

    # 2) Dispersión de Energía vs N 
    plt.figure(figsize=(8, 5))
    if mc_pbc:
        plt.plot([c["N"] for c in mc_pbc], [c["u_int_dispersion"]/c["N"] for c in mc_pbc], 'o-', label="MC (con PBC)", color="purple")
    if mc_nopbc:
        plt.plot([c["N"] for c in mc_nopbc], [c["u_int_dispersion"]/c["N"] for c in mc_nopbc], 'o--', label="MC (sin PBC)", color="mediumorchid", markerfacecolor='none')
        
    if md_pbc:
        plt.plot([c["N"] for c in md_pbc], [c["u_int_dispersion"]/c["N"] for c in md_pbc], 's-', label="MD (con PBC)", color="orange")
    if md_nopbc:
        plt.plot([c["N"] for c in md_nopbc], [c["u_int_dispersion"]/c["N"] for c in md_nopbc], 's--', label="MD (sin PBC)", color="goldenrod", markerfacecolor='none')

    plt.xlabel("N")
    plt.ylabel(r"Dispersión $\langle (\Delta U)^2 \rangle / N$")
    plt.title("Fluctuaciones de Energía vs Tamaño del Sistema")
    plt.grid(alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(OUT_DIR / "energy_dispersion_pbc_vs_open.png", dpi=160)
    plt.close()

    # 3) Superposición de las colas de g(r) para diferentes N en MC con PBC (para que se vea más limpio)
    if mc_pbc:
        plt.figure(figsize=(8, 5))
        # Seleccionamos algunos estratégicos si hay muchos (por ej el primero, el del medio y el último)
        elegidos = [mc_pbc[0], mc_pbc[len(mc_pbc)//2], mc_pbc[-1]]
        for case in elegidos:
            plt.plot(case["r"], case["g_r"], label=f"N={case['N']}")
        plt.xlabel("r")
        plt.ylabel("g(r)")
        plt.title("Dependencia de g(r) con N (MC con PBC)")
        plt.grid(alpha=0.3)
        plt.legend()
        plt.tight_layout()
        plt.savefig(OUT_DIR / "gr_dependent_N_pbc.png", dpi=160)
        plt.close()

    print(f"\n¡Gráficas guardadas en {OUT_DIR}!")

if __name__ == "__main__":
    main()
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
        # Extraemos si es Lennard-Jones mirando el nombre del archivo
        "use_lj": "LJTrue" in path.name,
        "temperatures": np.array(data["temperatures"], dtype=float) if "temperatures" in data.files else None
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

def get_style(method, pbc, use_lj):
    """Devuelve color y estilo de linea para cada combinacion"""
    if method.lower() == "md":
        color = "blue" if use_lj else "cyan"
        marker = "s"
    else:
        color = "red" if use_lj else "orange"
        marker = "o"

    linestyle = "-" if pbc else "--"
    fillstyle = "full" if pbc else "none"
    label = f"{method.upper()} | {'PBC' if pbc else 'No PBC'} | {'LJ' if use_lj else 'Rep'}"
    
    return {"color": color, "marker": marker, "linestyle": linestyle, "fillstyle": fillstyle, "label": label}

def extract_series(cases, method, pbc, use_lj):
    """Filtra y extrae N y el valor de interes"""
    filtered = sorted([c for c in cases if c["method"].lower() == method.lower() and c["pbc"] == pbc and c["use_lj"] == use_lj], key=lambda x: x["N"])
    return filtered

def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # Buscar todos los archivos de simulaciones MC y MD
    mc_files = list(RESULTS_DIR.glob("mc_simulation_N*.npz"))
    md_files = list(RESULTS_DIR.glob("md_simulation_N*.npz"))

    # Cargar y ordenar por N
    mc_cases = sorted([load_case(f) for f in mc_files], key=lambda c: c["N"])
    md_cases = sorted([load_case(f) for f in md_files], key=lambda c: c["N"])
    all_cases = mc_cases + md_cases

    if not all_cases:
        print("No se encontraron simulaciones `.npz` en la carpeta results.")
        return

    print("--- Análisis de Energía y Validación Termodinámica ---")
    for case in all_cases:
        u_inferida = compute_energy_from_gr(case["r"], case["g_r"], case["rho"], case["use_lj"])
        pbc_str = "PBC" if case["pbc"] else "Wall"
        lj_str = "LJ" if case["use_lj"] else "Rep"
        print(f"[{case['method'].upper()} {pbc_str} {lj_str} N={case['N']}] Simulada: {case['u_int_mean']:.5f} | Inferida g(r): {u_inferida:.5f}")

    methods = ["md", "mc"]
    pbcs = [True, False]
    ljs = [True, False]

    # Convergencia de energía por partícula vs N (Separada por LJ/Rep)
    for lj in ljs:
        plt.figure(figsize=(10, 6))
        for m in methods:
            for p in pbcs:
                series = extract_series(all_cases, m, p, lj)
                if series:
                    ns = [c["N"] for c in series]
                    energies = [c["u_int_mean"] for c in series]
                    style = get_style(m, p, lj)
                    plt.plot(ns, energies, color=style["color"], marker=style["marker"], 
                             linestyle=style["linestyle"], fillstyle=style["fillstyle"], label=style["label"])

        pot_title = "Lennard-Jones" if lj else "Repulsivo"
        plt.xlabel("Número de Partículas (N)")
        plt.ylabel(r"Energía Potencial Media por Partícula $\langle U \rangle / N$")
        plt.title(f"Convergencia de la Energía Potencial ({pot_title})")
        plt.grid(alpha=0.3)
        plt.legend(loc='best')
        plt.tight_layout()
        plt.savefig(OUT_DIR / f"1_convergencia_energia_{'LJ' if lj else 'Rep'}.png", dpi=160)

    # Fluctuaciones de energía potencial media vs N (Separada por LJ/Rep)
    plt.figure(figsize=(10, 6))
    for m in methods:
        for p in pbcs:
            for lj in ljs:
                series = extract_series(all_cases, m, p, lj)
                if series:
                    ns = [c["N"] for c in series]
                    fluctuations = [c["u_int_dispersion"]/c["N"] for c in series]
                    style = get_style(m, p, lj)
                    plt.plot(ns, fluctuations, color=style["color"], marker=style["marker"], 
                             linestyle=style["linestyle"], fillstyle=style["fillstyle"], label=style["label"])

    plt.xlabel("Número de Partículas (N)")
    plt.ylabel(r"Dispersión $\langle (\Delta U)^2 \rangle / N$")
    plt.title("Dispersión de la Energía Potencial Media por Partícula")
    plt.grid(alpha=0.3)
    plt.legend(loc='best')
    plt.tight_layout()
    plt.savefig(OUT_DIR / "2_fluctuaciones_energia.png", dpi=160)

    # g(r) para N=2000: Comparación MC vs MD (Separada por PBC y LJ/Rep)
    target_N = 2000
    for p in pbcs:
        for lj in ljs:
            md_case = next((c for c in md_cases if c["N"] == target_N and c["pbc"] == p and c["use_lj"] == lj), None)
            mc_case = next((c for c in mc_cases if c["N"] == target_N and c["pbc"] == p and c["use_lj"] == lj), None)

            if md_case and mc_case:
                plt.figure(figsize=(8, 5))
                plt.plot(mc_case["r"], mc_case["g_r"], label=f"MC", color="purple")
                plt.plot(md_case["r"], md_case["g_r"], '--', label=f"MD", color="orange")
                
                title_pbc = "PBC" if p else "No PBC"
                title_lj = "Lennard-Jones" if lj else "Repulsivo"
                plt.xlabel("Distancia Radial $r$")
                plt.ylabel("Función de Correlación de Par $g(r)$")
                plt.title(f"Comparación de Métodos, N={target_N}, {title_pbc}, {title_lj}")
                plt.grid(alpha=0.3)
                plt.legend()
                plt.tight_layout()
                plt.savefig(OUT_DIR / f"3_gr_MC_MD_PBC{p}_LJ{lj}.png", dpi=160)

    # Comparacion de g(r) entre MD con LJ vs MD sin LJ (Separada por PBC) para N=2000
    for p in pbcs:
        md_lj = next((c for c in md_cases if c["N"] == target_N and c["pbc"] == p and c["use_lj"]), None)
        md_rep = next((c for c in md_cases if c["N"] == target_N and c["pbc"] == p and not c["use_lj"]), None)

        if md_lj and md_rep:
            plt.figure(figsize=(8, 5))
            plt.plot(md_rep["r"], md_rep["g_r"], label=r"Repulsivo ($r^{-6}$)", color="gray", linewidth=2)
            plt.plot(md_lj["r"], md_lj["g_r"], label=r"Lennard-Jones ($r^{-12} - r^{-6}$)", color="blue", linewidth=2, alpha=0.8)
            
            title_pbc = "PBC" if p else "No PBC"
            plt.xlabel("Distancia Radial $r$")
            plt.ylabel("Función de Correlación de Par $g(r)$")
            plt.title(f"Diferencia entre Potenciales | N={target_N} | {title_pbc}")
            plt.grid(alpha=0.3)
            plt.legend()
            plt.tight_layout()
            plt.savefig(OUT_DIR / f"4_gr_Atraccion_MD_PBC{p}.png", dpi=160)

    # Integral termodinámica inferida desde g(r) vs N (Separada por LJ/Rep)
    for lj in ljs:
        plt.figure(figsize=(10, 6))
        for m in methods:
            for p in pbcs:
                series = extract_series(all_cases, m, p, lj)
                if series:
                    ns = [c["N"] for c in series]
                    energies_inf = [compute_energy_from_gr(c["r"], c["g_r"], c["rho"], lj) for c in series]
                    style = get_style(m, p, lj)
                    plt.plot(ns, energies_inf, color=style["color"], marker=style["marker"], 
                             linestyle=style["linestyle"], fillstyle=style["fillstyle"], label=style["label"])

        pot_title = "Lennard-Jones" if lj else "Repulsivo"
        plt.xlabel("Número de Partículas (N)")
        plt.ylabel(r"Energía Potencial Media Inferida desde $g(r)$")
        plt.title(f"Integral Termodinámica ({pot_title})")
        plt.grid(alpha=0.3)
        plt.legend(loc='best')
        plt.tight_layout()
        plt.savefig(OUT_DIR / f"5_integral_gr_vs_N_{'LJ' if lj else 'Rep'}.png", dpi=160)

    # Evolucion de la temperatura instantánea en MD (Separada por PBC y LJ/Rep) para N=2000
    for p in pbcs:
        for lj in ljs:
            series = extract_series(md_cases, p, lj)
            if series and any(c.get("temperatures") is not None for c in series):
                plt.figure(figsize=(10, 6))

                for case in series:
                    temps = case.get("temperatures")
                    if temps is not None:
                        plt.plot(np.arange(len(temps)), temps, label=f"N={case['N']}", marker='', linestyle='-', alpha=0.85)

                title_pbc = "PBC" if p else "Paredes Abiertas"
                pot_title = "Lennard-Jones" if lj else "Repulsivo"
                plt.xlabel("Muestra de Medición")
                plt.ylabel("Temperatura Instantánea $T$")
                plt.title(f"Evolución de la Temperatura en MD ({title_pbc} | {pot_title})")
                plt.grid(alpha=0.3)
                # La leyenda fuera de la gráfica
                plt.legend(bbox_to_anchor=(1.02, 1), loc='upper left', frameon=False)
                plt.tight_layout()
                plt.savefig(OUT_DIR / f"6_T_evolucion_MD_PBC{p}_LJ{lj}.png", dpi=160)

    print(f"\n¡Análisis completado! Revisa la carpeta {OUT_DIR} para ver los resultados.")
    
    # Mostrar gráficos en secuencia/pantalla al finalizar
    plt.show()

if __name__ == "__main__":
    main()
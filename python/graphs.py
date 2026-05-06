from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

# ===== RUTAS =====
REPO_ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = REPO_ROOT / "results_comparison_repulsive_LJ"
SPECIFIC_HEAT_DIR = REPO_ROOT / "results_for_specific_heat"
OUT_DIR = RESULTS_DIR / "plots"


def _optional_array(data, key):
    return np.array(data[key], dtype=float) if key in data.files else None


def _optional_scalar(data, key, cast):
    if key not in data.files:
        return None
    return cast(np.array(data[key]).item())


def _to_str_scalar(value):
    if isinstance(value, bytes):
        return value.decode("utf-8")
    return str(value)


def _infer_thermostat_from_filename(path: Path):
    name = path.name
    # Convenio del proyecto:
    # - si aparece "Thermostat_True" en el nombre -> caso CON termostato
    # - si NO aparece -> caso SIN termostato
    if "Thermostat_True" in name:
        return True
    if "Thermostat_False" in name:
        return False
    return False


def _matches_thermostat_filter(thermostat_value, thermostat_filter):
    if thermostat_filter == "all":
        return True
    if thermostat_filter == "true":
        return thermostat_value is True
    if thermostat_filter == "no":
        return thermostat_value is not True
    return True


def _apply_thermostat_filter(cases, thermostat_filter):
    return [c for c in cases if _matches_thermostat_filter(c.get("thermostat"), thermostat_filter)]


def _thermostat_tag(thermostat_filter):
    if thermostat_filter == "all":
        return ""
    return f"_thermostat_{thermostat_filter}"


def _format_density_for_filename(rho):
    rho_str = f"{float(rho):.6g}"
    return rho_str.replace("-", "m").replace(".", "p")


def _density_tag_from_cases(cases):
    if not cases:
        return ""
    rhos = sorted({float(c["rho"]) for c in cases})
    if len(rhos) == 1:
        return f"_rho{_format_density_for_filename(rhos[0])}"
    return "_rhoMixed"

def load_case(path: Path):
    if not path.exists():
        raise FileNotFoundError(f"No existe el archivo: {path}")

    data = np.load(path, allow_pickle=True)
    method_raw = np.array(data["method"]).item()
    method = _to_str_scalar(method_raw)
    pbc = _optional_scalar(data, "pbc", bool)
    use_lj = _optional_scalar(data, "lj", bool)
    thermostat = _optional_scalar(data, "thermostat", bool)
    if pbc is None:
        pbc = "PBCTrue" in path.name
    if use_lj is None:
        use_lj = "LJTrue" in path.name
    if thermostat is None:
        thermostat = _infer_thermostat_from_filename(path)

    return {
        "method": method,
        "N": int(data["num_particles"]),
        "rho": float(data["density"]),
        "temperature_target": float(data["temperature"]),
        "side_length": _optional_scalar(data, "side_length", float),
        "r": np.array(data["r_values"], dtype=float),
        "g_r": np.array(data["g_r"], dtype=float),
        "u_int_mean": float(data["u_int_mean"]),
        "u_int_dispersion": float(data["u_int_dispersion"]),
        "pbc": pbc,
        "use_lj": use_lj,
        "thermostat": thermostat,
        "temperatures": _optional_array(data, "temperatures"),
        "tracked_particle_index": _optional_scalar(data, "tracked_particle_index", int),
        "trajectory_particle_index": _optional_scalar(data, "trajectory_particle_index", int),
        "tracked_speed_history": _optional_array(data, "tracked_speed_history"),
        "all_speed_once": _optional_array(data, "all_speed_once"),
        "trajectory_x": _optional_array(data, "trajectory_x"),
        "trajectory_y": _optional_array(data, "trajectory_y"),
    }


def mb_speed_pdf_2d(v, temperature):
    if temperature is None or not np.isfinite(temperature) or temperature <= 0.0:
        return np.zeros_like(v)
    return (v / temperature) * np.exp(-(v * v) / (2.0 * temperature))


def estimate_temperature_from_speed(speed):
    if speed.size == 0:
        return np.nan
    return 0.5 * np.mean(speed * speed)


def sanitize_speed_samples(speed):
    speed = np.asarray(speed, dtype=float)
    valid = np.isfinite(speed) & (speed >= 0.0)
    return speed[valid]


def unwrap_trajectory(x, y, side_length, use_pbc):
    if (not use_pbc) or side_length is None or side_length <= 0.0:
        return x, y

    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if x.size <= 1:
        return x, y

    x_unwrap = np.empty_like(x)
    y_unwrap = np.empty_like(y)
    x_unwrap[0] = x[0]
    y_unwrap[0] = y[0]
    half_box = 0.5 * side_length

    for i in range(1, x.size):
        dx = x[i] - x[i - 1]
        dy = y[i] - y[i - 1]

        if dx > half_box:
            dx -= side_length
        elif dx < -half_box:
            dx += side_length

        if dy > half_box:
            dy -= side_length
        elif dy < -half_box:
            dy += side_length

        x_unwrap[i] = x_unwrap[i - 1] + dx
        y_unwrap[i] = y_unwrap[i - 1] + dy

    return x_unwrap, y_unwrap


def plot_speed_histogram(out_path, speed, bins, title, temperature_target):
    speed = sanitize_speed_samples(speed)
    if speed.size == 0:
        return False

    vmax = np.percentile(speed, 99.5)
    vmax = max(vmax, np.max(speed), 1e-6)
    hist_max = 1.05 * vmax
    v_grid = np.linspace(0.0, hist_max, 500)

    temp_est = estimate_temperature_from_speed(speed)

    plt.figure(figsize=(8, 5))
    plt.hist(speed, bins=bins, range=(0.0, hist_max), density=True, alpha=0.55, color="steelblue", edgecolor="black", label="Histograma")
    plt.plot(v_grid, mb_speed_pdf_2d(v_grid, temp_est), color="darkorange", linewidth=2.0, label=f"MB ajustada (T_est={temp_est:.3f})")
    if temperature_target is not None:
        plt.plot(v_grid, mb_speed_pdf_2d(v_grid, temperature_target), color="black", linestyle="--", linewidth=1.8, label=f"MB objetivo (T={temperature_target:.3f})")

    plt.xlabel("Rapidez v")
    plt.ylabel("Densidad de probabilidad")
    plt.title(title)
    plt.grid(alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(out_path, dpi=300)
    return True


def plot_trajectory(out_path, case):
    x = case.get("trajectory_x")
    y = case.get("trajectory_y")
    if x is None or y is None or x.size == 0 or y.size == 0:
        return False

    x_path, y_path = unwrap_trajectory(x, y, case.get("side_length"), case["pbc"])

    plt.figure(figsize=(7, 7))
    plt.plot(x_path, y_path, color="royalblue", linewidth=1.0, alpha=0.9)
    plt.scatter([x_path[0]], [y_path[0]], color="green", s=35, label="Inicio", zorder=3)
    plt.scatter([x_path[-1]], [y_path[-1]], color="red", s=35, label="Fin", zorder=3)
    plt.xlabel("x")
    plt.ylabel("y")
    plt.title(
        f"Trayectoria partícula idx={case.get('trajectory_particle_index')} | N={case['N']}"
        f" | {'PBC' if case['pbc'] else 'No PBC'} | {'LJ' if case['use_lj'] else 'Rep'}"
    )
    plt.grid(alpha=0.3)
    plt.axis("equal")
    plt.legend()
    plt.tight_layout()
    plt.savefig(out_path, dpi=300)
    return True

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


def validate_thermostat_filter(thermostat_filter):
    if thermostat_filter not in {"all", "true", "no"}:
        raise ValueError("THERMOSTAT_FILTER debe ser 'all', 'true' o 'no'.")


def discover_cases(thermostat_filter):
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    output_tag = _thermostat_tag(thermostat_filter)

    mc_files = list(RESULTS_DIR.glob("mc_simulation_N*.npz"))
    md_files = list(RESULTS_DIR.glob("md_simulation_N*.npz"))

    mc_cases = sorted([load_case(f) for f in mc_files], key=lambda c: c["N"])
    md_cases = sorted([load_case(f) for f in md_files], key=lambda c: c["N"])

    mc_cases = _apply_thermostat_filter(mc_cases, thermostat_filter)
    md_cases = _apply_thermostat_filter(md_cases, thermostat_filter)
    all_cases = mc_cases + md_cases

    return mc_cases, md_cases, all_cases, output_tag


def report_energy_validation(all_cases):
    print("--- Análisis de Energía y Validación Termodinámica ---")
    for case in all_cases:
        u_inferida = compute_energy_from_gr(case["r"], case["g_r"], case["rho"], case["use_lj"])
        pbc_str = "PBC" if case["pbc"] else "Wall"
        lj_str = "LJ" if case["use_lj"] else "Rep"
        print(f"[{case['method'].upper()} {pbc_str} {lj_str} N={case['N']}] Simulada: {case['u_int_mean']:.5f} | Inferida g(r): {u_inferida:.5f}")


def plot_energy_convergence(all_cases, output_tag):
    methods = ["md", "mc"]
    pbcs = [True, False]
    ljs = [True, False]
    rho_tag = _density_tag_from_cases(all_cases)

    for lj in ljs:
        plt.figure(figsize=(10, 6))
        for method in methods:
            for pbc in pbcs:
                series = extract_series(all_cases, method, pbc, lj)
                if series:
                    ns = [c["N"] for c in series]
                    energies = [c["u_int_mean"] for c in series]
                    style = get_style(method, pbc, lj)
                    plt.plot(
                        ns,
                        energies,
                        color=style["color"],
                        marker=style["marker"],
                        linestyle=style["linestyle"],
                        fillstyle=style["fillstyle"],
                        label=style["label"],
                    )

        pot_title = "Lennard-Jones" if lj else "Repulsivo"
        plt.xlabel("Número de Partículas (N)")
        plt.ylabel(r"Energía Potencial Media por Partícula $\langle U \rangle / N$")
        plt.title(f"Convergencia de la Energía Potencial ({pot_title})")
        plt.grid(alpha=0.3)
        plt.legend(loc="best")
        plt.tight_layout()
        plt.savefig(OUT_DIR / f"1_convergencia_energia_{'LJ' if lj else 'Rep'}{rho_tag}{output_tag}.png", dpi=300)


def plot_energy_fluctuations(all_cases, output_tag):
    methods = ["md", "mc"]
    pbcs = [True, False]
    ljs = [True, False]
    rho_tag = _density_tag_from_cases(all_cases)

    plt.figure(figsize=(10, 6))
    for method in methods:
        for pbc in pbcs:
            for lj in ljs:
                series = extract_series(all_cases, method, pbc, lj)
                if series:
                    ns = [c["N"] for c in series]
                    fluctuations = [c["u_int_dispersion"] / c["N"] for c in series]
                    style = get_style(method, pbc, lj)
                    plt.plot(
                        ns,
                        fluctuations,
                        color=style["color"],
                        marker=style["marker"],
                        linestyle=style["linestyle"],
                        fillstyle=style["fillstyle"],
                        label=style["label"],
                    )

    plt.xlabel("Número de Partículas (N)")
    plt.ylabel(r"Dispersión $\langle (\Delta U)^2 \rangle / N$")
    plt.title("Dispersión de la Energía Potencial Media por Partícula")
    plt.grid(alpha=0.3)
    plt.legend(loc="best")
    plt.tight_layout()
    plt.savefig(OUT_DIR / f"2_fluctuaciones_energia{rho_tag}{output_tag}.png", dpi=300)


def plot_gr_method_comparison(mc_cases, md_cases, all_cases, output_tag):
    pbcs = [True, False]
    ljs = [True, False]
    target_N = max(c["N"] for c in all_cases)
    rho_tag = _density_tag_from_cases(all_cases)

    for pbc in pbcs:
        for lj in ljs:
            md_case = next((c for c in md_cases if c["N"] == target_N and c["pbc"] == pbc and c["use_lj"] == lj), None)
            mc_case = next((c for c in mc_cases if c["N"] == target_N and c["pbc"] == pbc and c["use_lj"] == lj), None)

            if md_case and mc_case:
                plt.figure(figsize=(8, 5))
                plt.plot(mc_case["r"], mc_case["g_r"], label="MC", color="purple")
                plt.plot(md_case["r"], md_case["g_r"], "--", label="MD", color="orange")

                title_pbc = "PBC" if pbc else "No PBC"
                title_lj = "Lennard-Jones" if lj else "Repulsivo"
                plt.xlabel("Distancia Radial $r$")
                plt.ylabel("Función de Correlación de Par $g(r)$")
                plt.title(f"Comparación de Métodos, N={target_N}, {title_pbc}, {title_lj}")
                plt.grid(alpha=0.3)
                plt.legend()
                plt.tight_layout()
                plt.savefig(OUT_DIR / f"3_gr_MC_MD_PBC{pbc}_LJ{lj}{rho_tag}{output_tag}.png", dpi=300)


def plot_gr_potential_comparison(md_cases, all_cases, output_tag):
    pbcs = [True, False]
    target_N = max(c["N"] for c in all_cases)
    rho_tag = _density_tag_from_cases(all_cases)

    for pbc in pbcs:
        md_lj = next((c for c in md_cases if c["N"] == target_N and c["pbc"] == pbc and c["use_lj"]), None)
        md_rep = next((c for c in md_cases if c["N"] == target_N and c["pbc"] == pbc and not c["use_lj"]), None)

        if md_lj and md_rep:
            plt.figure(figsize=(8, 5))
            plt.plot(md_rep["r"], md_rep["g_r"], label=r"Repulsivo ($r^{-6}$)", color="gray", linewidth=2)
            plt.plot(md_lj["r"], md_lj["g_r"], label=r"Lennard-Jones ($r^{-12} - r^{-6}$)", color="blue", linewidth=2, alpha=0.8)

            title_pbc = "PBC" if pbc else "No PBC"
            plt.xlabel("Distancia Radial $r$")
            plt.ylabel("Función de Correlación de Par $g(r)$")
            plt.title(f"Diferencia entre Potenciales | N={target_N} | {title_pbc}")
            plt.grid(alpha=0.3)
            plt.legend()
            plt.tight_layout()
            plt.savefig(OUT_DIR / f"4_gr_Atraccion_MD_PBC{pbc}{rho_tag}{output_tag}.png", dpi=300)


def plot_energy_integral_vs_n(all_cases, output_tag):
    methods = ["md", "mc"]
    pbcs = [True, False]
    ljs = [True, False]
    rho_tag = _density_tag_from_cases(all_cases)

    for lj in ljs:
        plt.figure(figsize=(10, 6))
        for method in methods:
            for pbc in pbcs:
                series = extract_series(all_cases, method, pbc, lj)
                if series:
                    ns = [c["N"] for c in series]
                    energies_inf = [compute_energy_from_gr(c["r"], c["g_r"], c["rho"], lj) for c in series]
                    style = get_style(method, pbc, lj)
                    plt.plot(
                        ns,
                        energies_inf,
                        color=style["color"],
                        marker=style["marker"],
                        linestyle=style["linestyle"],
                        fillstyle=style["fillstyle"],
                        label=style["label"],
                    )

        pot_title = "Lennard-Jones" if lj else "Repulsivo"
        plt.xlabel("Número de Partículas (N)")
        plt.ylabel(r"Energía Potencial Media Inferida desde $g(r)$")
        plt.title(f"Integral Termodinámica ({pot_title})")
        plt.grid(alpha=0.3)
        plt.legend(loc="best")
        plt.tight_layout()
        plt.savefig(OUT_DIR / f"5_integral_gr_vs_N_{'LJ' if lj else 'Rep'}{rho_tag}{output_tag}.png", dpi=300)


def plot_md_temperature_evolution(md_cases, thermostat_filter, output_tag):
    if thermostat_filter == "true":
        print("Temperaturas omitidas: el filtro está en Thermostat_True.")
        return

    pbcs = [True, False]
    ljs = [True, False]
    md_cases_no_thermostat = [c for c in md_cases if c.get("thermostat") is not True]
    rho_tag = _density_tag_from_cases(md_cases_no_thermostat)

    for pbc in pbcs:
        for lj in ljs:
            series = extract_series(md_cases_no_thermostat, "md", pbc, lj)
            if series and any(c.get("temperatures") is not None for c in series):
                plt.figure(figsize=(10, 6))

                for case in series:
                    temps = case.get("temperatures")
                    if temps is not None:
                        plt.plot(np.arange(len(temps)), temps, label=f"N={case['N']}", marker="", linestyle="-", alpha=0.85)

                title_pbc = "PBC" if pbc else "Paredes Abiertas"
                pot_title = "Lennard-Jones" if lj else "Repulsivo"
                plt.xlabel("Muestra de Medición")
                plt.ylabel("Temperatura Instantánea $T$")
                plt.title(f"Evolución de la Temperatura en MD ({title_pbc} | {pot_title})")
                plt.grid(alpha=0.3)
                plt.legend(loc="best", frameon=True)
                plt.tight_layout()
                plt.savefig(OUT_DIR / f"6_T_evolucion_MD_PBC{pbc}_LJ{lj}{rho_tag}{output_tag}.png", dpi=300)


def plot_md_speed_and_trajectory(md_cases, output_tag):
    velocity_bins = 60
    for case in md_cases:
        suffix = (
            f"N{case['N']}_rho{_format_density_for_filename(case['rho'])}"
            f"_PBC{case['pbc']}_LJ{case['use_lj']}"
        )

        all_speed = case.get("all_speed_once")
        if all_speed is not None and all_speed.size > 0:
            title_all = (
                f"MD velocidades (medición única de todas las partículas) | N={case['N']}"
                f" | {'PBC' if case['pbc'] else 'No PBC'} | {'LJ' if case['use_lj'] else 'Rep'}"
            )
            plot_speed_histogram(
                OUT_DIR / f"7_velocidad_all_once_{suffix}{output_tag}.png",
                all_speed,
                velocity_bins,
                title_all,
                case.get("temperature_target"),
            )

        tracked_speed = case.get("tracked_speed_history")
        if tracked_speed is not None and tracked_speed.size > 0:
            tracked_idx = case.get("tracked_particle_index")
            title_tracked = (
                f"MD velocidad partícula individual (historial temporal) | idx={tracked_idx}"
                f" | N={case['N']} | {'PBC' if case['pbc'] else 'No PBC'}"
                f" | {'LJ' if case['use_lj'] else 'Rep'}"
            )
            plot_speed_histogram(
                OUT_DIR / f"8_velocidad_tracked_{suffix}{output_tag}.png",
                tracked_speed,
                velocity_bins,
                title_tracked,
                case.get("temperature_target"),
            )

        plot_trajectory(OUT_DIR / f"9_trayectoria_{suffix}{output_tag}.png", case)

def load_specific_heat_series(results_dir):
    """
    Lee todos los .npz en results_dir y extrae:
    - temperature
    - energy_mean
    - energy_dispersion

    Devuelve una lista de diccionarios ordenada por temperatura.
    """
    results_dir = Path(results_dir)
    if not results_dir.exists():
        raise FileNotFoundError(f"No existe el directorio: {results_dir}")

    extracted = []

    for npz_path in sorted(results_dir.glob("*.npz")):
        with np.load(npz_path, allow_pickle=True) as data:
            files = set(data.files)

            method = None
            if "method" in files:
                raw_method = np.array(data["method"]).item()
                method = raw_method.decode("utf-8") if isinstance(raw_method, bytes) else str(raw_method)

            if "temperature" not in files:
                continue

            temperature = float(np.array(data["temperature"]).item())

            number_particles = int(np.array(data["num_particles"]).item()) if "num_particles" in files else None

            # Energia promedio total: directa si existe; si no, fallback a U + K
            if method == "mc":
                energy_mean = float(np.array(data["total_energy_mean"]).item())
                energy_mean_source = "total_energy_mean"
                energy_dispersion = float(np.array(data["u_int_dispersion"]).item()) if "u_int_dispersion" in files else np.nan
                energy_dispersion_source = "u_int_dispersion"
                potential_energy_mean = np.nan
                kinetic_energy_mean = np.nan
            elif method == "md":
                potential_energy_mean = float(np.array(data["u_int_mean"]).item()) if "u_int_mean" in files else None
                kinetic_energy_mean = float(np.array(data["e_k_mean"]).item()) if "e_k_mean" in files else None
                energy_mean = float(np.array(data["e_total_mean"]).item()) if "e_total_mean" in files else None
                energy_mean_source = "e_mean"
                energy_dispersion = float(np.array(data["e_total_dispersion"]).item()) if "e_total_dispersion" in files else None
                energy_dispersion_source = "e_total_dispersion"


            extracted.append(
                {
                    "file": npz_path.name,
                    "method": method,
                    "temperature": temperature,
                    "number_particles": number_particles,
                    "energy_mean": energy_mean,
                    "potential_energy_mean": potential_energy_mean,
                    "kinetic_energy_mean": kinetic_energy_mean,
                    "energy_dispersion": energy_dispersion,
                    "energy_mean_source": energy_mean_source,
                    "energy_dispersion_source": energy_dispersion_source,
                }
            )

    extracted.sort(key=lambda row: (row["temperature"], row["file"]))
    return extracted

def calculate_specific_heat(extracted_data):
    # Agrupar por metodo
    data_mc = sorted([row for row in extracted_data if row["method"] == "mc"], key=lambda k: k["temperature"])
    data_md = sorted([row for row in extracted_data if row["method"] == "md"], key=lambda k: k["temperature"])

    processed_data = {"mc": [], "md": []}
    for row in data_mc:
        T = row["temperature"]
        dispersion_per_particle =  row["energy_dispersion"]
        cv_exceso = dispersion_per_particle**2 * row["number_particles"] / T**2
        cv_ideal = 1.0 
        cv_fluctuaciones = cv_ideal + cv_exceso
        processed_data["mc"].append({
            "temperature": T,
            "energy_mean": row["energy_mean"],
            "cv_fluctuaciones": cv_fluctuaciones,
        })

    if (len(processed_data["mc"]) >= 2):
        T_mc = [r["temperature"] for r in processed_data["mc"]]
        E_mc = [r["energy_mean"] for r in processed_data["mc"]]
        cv_gradient_mc = np.gradient(E_mc, T_mc)
        for i, row in enumerate(processed_data["mc"]):
            row["cv_gradient"] = cv_gradient_mc[i]

    for row in data_md:
        processed_data["md"].append({
            "temperature": row["temperature"],
            "energy_mean": row["energy_mean"],
            "energy_dispersion": row["energy_dispersion"],
        })
    
    if len(processed_data["md"]) >= 2:
        T_md = [r["temperature"] for r in processed_data["md"]]
        E_md = [r["energy_mean"] for r in processed_data["md"]]
        cv_gradient_md = np.gradient(E_md, T_md)
        for i, row in enumerate(processed_data["md"]):
            row["cv_gradient"] = cv_gradient_md[i]
    return processed_data

def plot_specific_heat(processed_data):
    # 1. Grafica: Energia Media vs Temperatura
    plt.figure(figsize=(9, 6))
    
    if processed_data["mc"]:
        T_mc = np.array([r["temperature"] for r in processed_data["mc"]])
        E_mc = np.array([r["energy_mean"] for r in processed_data["mc"]])
        plt.plot(T_mc, E_mc, "o-", color="purple", label="MC", markersize=6)
        
    if processed_data["md"]:
        T_md = np.array([r["temperature"] for r in processed_data["md"]])
        E_md = np.array([r["energy_mean"] for r in processed_data["md"]])
        plt.plot(T_md, E_md, "s-", color="orange", label="MD", markersize=6)

    plt.xlabel("Temperatura $T$")
    plt.ylabel(r"Energía Total Media por partícula $\langle E \rangle / N$")
    plt.title("Energía vs Temperatura")
    plt.grid(alpha=0.3)
    plt.legend()
    plt.tight_layout()

    # 2. Grafica: Calor Específico vs Temperatura
    plt.figure(figsize=(9, 6))
    
    if processed_data["mc"]:
        T_mc = [r["temperature"] for r in processed_data["mc"]]
        Cv_fluct = [r["cv_fluctuaciones"] for r in processed_data["mc"]]
        cv_grad = [r["cv_gradient"] for r in processed_data["mc"]]
        
        plt.plot(T_mc, Cv_fluct, "o-", color="blue", label="MC (por Dispersión)")
        plt.plot(T_mc, cv_grad, "o--", color="cyan", label="MC (por Gradiente)")

    if processed_data["md"]:
        T_md = [r["temperature"] for r in processed_data["md"]]
        if len(T_md) > 1:
            Cv_grad_md = [r.get("cv_gradient", 0) for r in processed_data["md"]]
            plt.plot(T_md, Cv_grad_md, "s--", color="red", label="MD (por Gradiente)")

    plt.xlabel("Temperatura $T$")
    plt.ylabel(r"Calor Específico por partícula $C_V / N$")
    plt.title("Calor Específico vs Temperatura")
    plt.grid(alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(OUT_DIR / "specific_heat_cv_vs_T.png", dpi=300)

def main():
    # Filtro de termostato para las graficas:
    # - "all": todos los archivos
    # - "true": casos CON termostato (por convenio: nombres CON "Thermostat_True")
    # - "no": casos SIN termostato (por convenio: nombres SIN ese sufijo)
    THERMOSTAT_FILTER = "all"
    thermostat_filter = THERMOSTAT_FILTER
    validate_thermostat_filter(thermostat_filter)
    mc_cases, md_cases, all_cases, output_tag = discover_cases(thermostat_filter)

    if not all_cases:
        print(f"No se encontraron simulaciones con thermostat_filter={thermostat_filter} en la carpeta results.")
        return

    print(
        f"Filtro thermostat={thermostat_filter} | "
        f"MC casos: {len(mc_cases)} | MD casos: {len(md_cases)}"
    )

    # report_energy_validation(all_cases)
    # plot_energy_convergence(all_cases, output_tag)
    # plot_energy_fluctuations(all_cases, output_tag)
    # plot_gr_method_comparison(mc_cases, md_cases, all_cases, output_tag)
    # plot_gr_potential_comparison(md_cases, all_cases, output_tag)
    # plot_energy_integral_vs_n(all_cases, output_tag)
    # plot_md_temperature_evolution(md_cases, thermostat_filter, output_tag)
    # plot_md_speed_and_trajectory(md_cases, output_tag)
    specific_heat_data = load_specific_heat_series(SPECIFIC_HEAT_DIR)
    processed_specific_heat = calculate_specific_heat(specific_heat_data)
    plot_specific_heat(processed_specific_heat)

    print(f"\n¡Análisis completado! Revisa la carpeta {OUT_DIR} para ver los resultados.")
    
    # Mostrar gráficos en secuencia/pantalla al finalizar
    plt.show()

if __name__ == "__main__":
    main()
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt


# ===== RUTAS (solo cambia estas) =====
REPO_ROOT = Path(__file__).resolve().parent.parent
MC_FILE = REPO_ROOT / "results" / "mc_simulation_N1000_rho0.8_T1.0_PBCTrue.npz"
MD_FILE = REPO_ROOT / "results" / "md_simulation_N1000_rho0.8_T1.0_PBCTrue.npz"
OUT_DIR = REPO_ROOT / "results" / "plots"


def load_case(path: Path):
    if not path.exists():
        raise FileNotFoundError(f"No existe el archivo: {path}")

    data = np.load(path, allow_pickle=True)

    x = np.array(data["x_values"], dtype=float)
    y = np.array(data["y_values"], dtype=float)
    r = np.array(data["r_values"], dtype=float)
    g_r = np.array(data["g_r"], dtype=float)
    density_flat = np.array(data["density_profile"], dtype=float)

    density_2d = density_flat.reshape(len(y), len(x))

    u_int_mean = float(data["u_int_mean"])
    u_int_dispersion = float(data["u_int_dispersion"])

    return {
        "method": str(data["method"]),
        "N": int(data["num_particles"]),
        "rho": float(data["density"]),
        "x": x,
        "y": y,
        "r": r,
        "g_r": g_r,
        "density_2d": density_2d,
        "u_int_mean": u_int_mean,
        "u_int_dispersion": u_int_dispersion,
    }


def extent(x: np.ndarray, y: np.ndarray):
    dx = (x[1] - x[0]) if len(x) > 1 else 1.0
    dy = (y[1] - y[0]) if len(y) > 1 else 1.0
    return [x[0] - 0.5 * dx, x[-1] + 0.5 * dx, y[0] - 0.5 * dy, y[-1] + 0.5 * dy]


def plot_density(case, out_path: Path):
    plt.figure(figsize=(6, 5))
    plt.imshow(
        case["density_2d"],
        origin="lower",
        extent=extent(case["x"], case["y"]),
        aspect="equal",
        cmap="viridis",
    )
    plt.colorbar(label="rho(x,y)")
    plt.xlabel("x")
    plt.ylabel("y")
    plt.title(f"Densidad 2D ({case['method'].upper()})")
    plt.tight_layout()
    plt.savefig(out_path, dpi=160)
    
def compute_energy_from_gr(r, g_r, density):
    """
    Infiere la energia potencial con la integral de g(r) y la densidad
    """
    valid_idx = r > 0
    r_valid = r[valid_idx]
    g_r_valid = g_r[valid_idx]

    integrand = np.pi * density * g_r_valid / (r_valid**5)

    u_int_inferida = np.trapezoid(integrand, r_valid)
    return u_int_inferida

def main():
    mc_case = load_case(MC_FILE)
    md_case = load_case(MD_FILE)

    OUT_DIR.mkdir(parents=True, exist_ok=True)

    print("Energía potencial media por partícula:")
    print(f"MC: {mc_case['u_int_mean']:.5f} ± {mc_case['u_int_dispersion']:.5f}")
    print(f"MD: {md_case['u_int_mean']:.5f} ± {md_case['u_int_dispersion']:.5f}")

    print("\nEnergía potencial inferida a partir de g(r):")
    u_int_mc_inferida = compute_energy_from_gr(mc_case["r"], mc_case["g_r"], mc_case["rho"])
    u_int_md_inferida = compute_energy_from_gr(md_case["r"], md_case["g_r"], md_case["rho"])
    print(f"MC: {u_int_mc_inferida:.5f}")
    print(f"MD: {u_int_md_inferida:.5f}")

    # 1) Comparación g(r)
    plt.figure(figsize=(7, 4))
    plt.plot(mc_case["r"], mc_case["g_r"], label=f"MC (N={mc_case['N']}, rho={mc_case['rho']})")
    plt.plot(md_case["r"], md_case["g_r"], label=f"MD (N={md_case['N']}, rho={md_case['rho']})")
    plt.xlabel("r")
    plt.ylabel("g(r)")
    plt.title("Comparacion MC vs MD de g(r)")
    plt.grid(alpha=0.25)
    plt.legend()
    plt.tight_layout()
    plt.savefig(OUT_DIR / "gr_mc_vs_md.png", dpi=160)
    

    # 2) Densidad 2D MC
    plot_density(mc_case, OUT_DIR / "density_mc.png")

    # 3) Densidad 2D MD
    plot_density(md_case, OUT_DIR / "density_md.png")

    

    print(f"Plots guardados en: {OUT_DIR}")


if __name__ == "__main__":
    main()
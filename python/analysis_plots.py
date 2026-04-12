from pathlib import Path
import argparse
import numpy as np
import matplotlib.pyplot as plt


def _load_case(path):
    data = np.load(path, allow_pickle=True)
    return {
        "method": str(data["method"]),
        "N": int(data["N"]),
        "rho": float(data["rho"]),
        "temperature": float(data["temperature"]),
        "x": np.array(data["x"], dtype=float),
        "density_profile": np.array(data["density_profile"], dtype=float),
        "r": np.array(data["r"], dtype=float),
        "g_r": np.array(data["g_r"], dtype=float),
        "mean_total_energy": float(data["mean_total_energy"]),
        "energy_dispersion": float(data["energy_dispersion"]),
    }


def _integrals(case):
    r = case["r"]
    g_r = case["g_r"]
    rho = case["rho"]

    if r.size < 2:
        return 0.0, 0.0

    integral_gr = float(np.trapezoid(g_r, r))
    integral_weighted = float(np.trapezoid(2.0 * np.pi * rho * r * g_r, r))
    return integral_gr, integral_weighted


def _build_parser():
    parser = argparse.ArgumentParser(
        description="Analisis de resultados MC/MD: convergencia con N, comparacion MC vs MD e integrales de g(r)."
    )
    parser.add_argument("--summary", type=str, default="results/campaign_summary.npz")
    parser.add_argument("--plots-dir", type=str, default="results/plots")
    parser.add_argument("--tag", type=str, default="campaign")
    return parser


def main():
    parser = _build_parser()
    args = parser.parse_args()

    summary = np.load(args.summary, allow_pickle=True)
    files = [Path(p) for p in summary["files"]]

    cases = [_load_case(path) for path in files]

    plots_dir = Path(args.plots_dir)
    plots_dir.mkdir(parents=True, exist_ok=True)
    
    gr_dir = plots_dir / "g_r"
    gr_dir.mkdir(parents=True, exist_ok=True)

    methods = sorted({case["method"] for case in cases})
    n_values = sorted({case["N"] for case in cases})

    by_method = {m: [] for m in methods}
    for case in cases:
        by_method[case["method"]].append(case)
    for method in methods:
        by_method[method].sort(key=lambda item: item["N"])

    # Plot g(r) individual loops
    for case in cases:
        plt.figure(figsize=(7, 4))
        plt.plot(case["r"], case["g_r"], color="purple" if case["method"]=="mc" else "orange")
        plt.xlabel("r")
        plt.ylabel("g(r)")
        plt.title(f"Func. de Correlacion de Par g(r) ({case['method'].upper()}, N={case['N']}, rho={case['rho']})")
        plt.grid(alpha=0.25)
        plt.tight_layout()
        out_ind = gr_dir / f"gr_{case['method']}_N{case['N']}.png"
        plt.savefig(out_ind, dpi=150)
        plt.close()

    # Plot 1: energia media total vs N (convergencia)
    plt.figure(figsize=(8, 5))
    for method, method_cases in by_method.items():
        plt.plot(
            [c["N"] for c in method_cases],
            [c["mean_total_energy"] for c in method_cases],
            marker="o",
            linestyle="",
            label=method.upper(),
        )
    plt.xlabel("N")
    plt.ylabel("<E_total>")
    plt.title("Convergencia de la energia media con N")
    plt.grid(alpha=0.25)
    plt.legend()
    out_energy = plots_dir / f"{args.tag}_energy_convergence.png"
    plt.tight_layout()
    plt.savefig(out_energy, dpi=160)
    plt.close()

    # Plot 2: dispersion de energia vs N
    plt.figure(figsize=(8, 5))
    for method, method_cases in by_method.items():
        plt.plot(
            [c["N"] for c in method_cases],
            [c["energy_dispersion"] for c in method_cases],
            marker="s",
            linestyle="",
            label=method.upper(),
        )
    plt.xlabel("N")
    plt.ylabel("sigma(E_total)")
    plt.title("Dispersion de energia frente a N")
    plt.grid(alpha=0.25)
    plt.legend()
    out_disp = plots_dir / f"{args.tag}_energy_dispersion.png"
    plt.tight_layout()
    plt.savefig(out_disp, dpi=160)
    plt.close()

    # Plot 3: comparacion MC vs MD en g(r) para el mayor N comun
    common_n = sorted(set(c["N"] for c in by_method.get("mc", [])) & set(c["N"] for c in by_method.get("md", [])))
    if common_n:
        n_ref = common_n[-1]
        case_mc = next(c for c in by_method["mc"] if c["N"] == n_ref)
        case_md = next(c for c in by_method["md"] if c["N"] == n_ref)

        plt.figure(figsize=(8, 5))
        plt.plot(case_mc["r"], case_mc["g_r"], label=f"MC, N={n_ref}")
        plt.plot(case_md["r"], case_md["g_r"], label=f"MD, N={n_ref}")
        plt.xlabel("r")
        plt.ylabel("g(r)")
        plt.title("Comparacion MC vs MD de g(r)")
        plt.grid(alpha=0.25)
        plt.legend()
        out_gr = plots_dir / f"{args.tag}_gr_mc_vs_md.png"
        plt.tight_layout()
        plt.savefig(out_gr, dpi=160)
        plt.close()

    # Plot 4: integral de g(r) frente a N
    plt.figure(figsize=(8, 5))
    for method, method_cases in by_method.items():
        integral_values = [_integrals(case)[0] for case in method_cases]
        plt.plot(
            [c["N"] for c in method_cases], 
            integral_values, 
            marker="^", 
            linestyle="", 
            label=f"{method.upper()}  integral g(r)"
        )
    plt.xlabel("N")
    plt.ylabel("Integral g(r)")
    plt.title("Integral de g(r) frente a N")
    plt.grid(alpha=0.25)
    plt.legend()
    out_int = plots_dir / f"{args.tag}_gr_integral_vs_N.png"
    plt.tight_layout()
    plt.savefig(out_int, dpi=160)
    plt.close()

    # Informe por consola con ambas integrales
    print("Resultados de integrales por caso:")
    for case in sorted(cases, key=lambda item: (item["method"], item["N"])):
        integral_gr, integral_weighted = _integrals(case)
        print(
            f"{case['method'].upper()} N={case['N']}: "
            f"Integral g(r)={integral_gr:.6f}, "
            f"Integral 2*pi*rho*r*g(r)={integral_weighted:.6f}"
        )

    print(f"Plots guardados en: {plots_dir}")


if __name__ == "__main__":
    main()

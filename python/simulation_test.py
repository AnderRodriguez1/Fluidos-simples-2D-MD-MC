# run_experiments.py
import sys
from pathlib import Path

sys.path.insert(0, "python")
import analysis_plots
import simulation


def call_simulation(args):
    sys.argv = ["simulation.py"] + args
    simulation.main()


def call_analysis(args):
    sys.argv = ["analysis_plots.py"] + args
    analysis_plots.main()


def main():
    results = Path("results")
    results.mkdir(exist_ok=True)
    out = results / "RESUMEN_DEFINITIVO.txt"
    out.write_text("=== RESUMEN TENDENCIAS TERMODINAMICAS ===\n\n", encoding="utf-8")

    n_list = "16,25,36,49,64,81,100,144,196,256"

    for rho in [0.3, 0.5, 0.7]:
        tag = f"DEFINITIVA_rho{rho}"
        outdir = results / f"rho_{rho}"
        npz_dir = outdir / "npz"
        plots_dir = outdir / "plots"
        (plots_dir / "g_r").mkdir(parents=True, exist_ok=True)
        npz_dir.mkdir(parents=True, exist_ok=True)

        with out.open("a", encoding="utf-8") as f:
            f.write(f"========== DENSIDAD: {rho} ==========\n")

        call_simulation(
            [
                "--methods",
                "mc,md",
                "--N-list",
                n_list,
                "--density",
                str(rho),
                "--equil-steps-mc",
                "3000",
                "--measure-steps-mc",
                "15000",
                "--equil-steps-md",
                "1000",
                "--measure-steps-md",
                "10000",
                "--sample-stride",
                "10",
                "--eta",
                "0.1",
                "--dt",
                "0.001",
                "--tau",
                "0.1",
                "--r-skin",
                "0.5",
                "--tag",
                tag,
                "--output-dir",
                str(npz_dir),
            ]
        )

        call_analysis(
            [
                "--summary",
                str(npz_dir / f"{tag}_summary.npz"),
                "--plots-dir",
                str(plots_dir),
                "--tag",
                tag,
            ]
        )

        with out.open("a", encoding="utf-8") as f:
            f.write("\n")

    print("Listo. Revisa results.")


if __name__ == "__main__":
    main()

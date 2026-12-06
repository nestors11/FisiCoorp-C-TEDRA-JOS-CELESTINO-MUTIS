"""Generate scientific figures and a validation report from saved results."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter
import numpy as np

from .experiment import OUTPUT, load


def analyze():
    report, data = load()
    folder = OUTPUT / "figures"
    folder.mkdir(exist_ok=True)
    labels = {"recta": "Recta", "parabola": "Parábola", "descenso": "Descenso pronunciado"}
    fig, axes = plt.subplots(1, 2, figsize=(9, 4), layout="constrained")
    for name, row in report["race"].items():
        axes[0].plot(*data[name].T, label=labels[name])
        valid = data["time"] <= row["time"]
        axes[1].plot(data["time"][valid], data[name+"_samples"][valid, 2], label=labels[name])
    axes[0].set(xlabel="x (m)", ylabel="Profundidad (m)", title="Guías ideales")
    axes[0].invert_yaxis()
    axes[0].set_aspect("equal")
    axes[1].set(xlabel="Tiempo físico (s)", ylabel="Rapidez (m/s)", title="Hasta la llegada")
    axes[1].legend()
    for axis in axes:
        axis.grid(alpha=.25)
    fig.savefig(folder / "carrera.png", dpi=175)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(9, 4), layout="constrained")
    axes[0].plot(*data["case0_cycloid"].T, label="Cicloide", linewidth=3)
    axes[0].plot(*data["case0_best_80"].T, "--", label="Polilínea de 80 tramos")
    axes[0].set(xlabel="x (m)", ylabel="Profundidad (m)")
    axes[0].invert_yaxis()
    axes[0].set_aspect("equal")
    axes[0].legend()
    for case in report["cases"]:
        rows = case["refinement"]
        axes[1].loglog([r["segments"] for r in rows],
                       [100*r["relative_error"] for r in rows], "o-",
                       label=f"X/Y = {case['X']/case['Y']:.3g}")
    axes[1].set(xlabel="Tramos", ylabel="Error relativo (%)", xticks=[12, 32, 80])
    axes[1].set_xticklabels(["12", "32", "80"])
    axes[1].xaxis.set_minor_formatter(NullFormatter())
    axes[1].grid(alpha=.25, which="both")
    axes[1].legend()
    fig.savefig(folder / "validacion.png", dpi=175)
    plt.close(fig)

    lines = [
        "# Validación del experimento",
        "",
        "## Carrera A=(0,0), B=(4,3) m",
        "",
        "| Pista | T (s) | L (m) | v final (m/s) |",
        "|---|---:|---:|---:|",
    ]
    for name, row in report["race"].items():
        lines.append(f"| {labels[name]} | {row['time']:.9f} | {row['length']:.8f} | {row['final_speed']:.8f} |")
    lines += [
        "",
        f"La recta difiere de la predicción cinemática en {abs(report['straight_analytic']-report['race']['recta']['time']):.2e} s.",
        f"La integración de la aceleración tangencial en el descenso quíntico da {report['quintic_ode']['time']:.10f} s y difiere en {report['quintic_ode']['error']:.2e} s.",
        "Se resuelve dx/dt=v/√(1+y′²), dv/dt=g y′/√(1+y′²) desde reposo y se detecta el evento x=X.",
        "",
        "| Pista | Cambio de T al refinar (s) | Cambio máximo de posición (m) | Cambio máximo de rapidez (m/s) | Error de interpolación temporal en puntos medios (m) | Residuo energético (J) |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for name, row in report["race"].items():
        lines.append(f"| {labels[name]} | {row['time_mesh_error']:.2e} | {row['position_mesh_error']:.2e} | {row['speed_mesh_error']:.2e} | {row['timeline_midpoint_error']:.2e} | {row['energy_residual']:.2e} |")
    lines += [
        "",
        "La comparación usa 4096 frente a 16384 tramos. El residuo energético es un chequeo de consistencia del modelo que impone conservación.",
        "",
        "## Comparación posterior con la cicloide",
        "",
        "| X/Y | Tramos | Mejor T (s) | T analítico (s) | Error (%) | RMSE en profundidad (m) | Iteraciones totales | Evaluaciones totales | Éxitos / intentos |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for case in report["cases"]:
        for row in case["refinement"]:
            runs = [r for r in case["runs"] if r["segments"] == row["segments"]]
            lines.append(f"| {case['X']/case['Y']:.4g} | {row['segments']} | {row['time']:.9f} | {case['analytic_time']:.9f} | {100*row['relative_error']:.6f} | {row['node_depth_rmse']:.3e} | {sum(r['iterations'] for r in runs)} | {sum(r['evaluations'] for r in runs)} | {sum(r['success'] for r in runs)} / {len(runs)} |")
    wide = data["case2_best_80"][:, 1].max()
    minimum_ratio = min(float(data[f"case{i}_{r['segments']}_{r['seed']}_curves"]
                              [r["best_iteration"], 1:-1, 1].min()) / case["Y"]
                        for i, case in enumerate(report["cases"]) for r in case["runs"])
    lines += [
        "",
        f"En X/Y=3 la polilínea de 80 tramos alcanza {wide:.4f} m de profundidad para una meta a 3 m.",
        "L-BFGS-B emplea derivadas analíticas, tres inicializaciones deterministas por malla y profundidades interiores entre 10⁻¹⁰Y y 4(X+Y).",
        f"La menor profundidad interior relativa al extremo, entre los mejores estados de las 27 corridas, es {minimum_ratio:.3e} de Y. El límite inferior queda inactivo en esos resultados.",
        "La razón de agrupación x/X=u³ refina el arranque. Los tiempos de cada iteración aceptada y los mejores candidatos están en el NPZ. Las evaluaciones de búsqueda de línea se cuentan en el JSON.",
        "El RMSE compara en los nodos con la profundidad de una cicloide tabulada en 2049 muestras y evaluada por interpolación lineal.",
        "El éxito del optimizador y la concordancia con la cicloide son evidencia numérica para estas mallas y geometrías.",
        "",
        "[Derivación de la braquistócrona, notas de cálculo de variaciones de UCL](https://www.homepages.ucl.ac.uk/~ucahmto/latex_html/chapter2_latex2html/node7.html)",
    ]
    (OUTPUT / "validacion.md").write_text("\n".join(lines)+"\n")

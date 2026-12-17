import json
import platform
from pathlib import Path
from statistics import median
from time import perf_counter
from typing import NamedTuple

import matplotlib.pyplot as plt
import numpy as np
import scipy
from scipy.linalg import LinAlgError, cho_factor, cho_solve
from scipy.linalg.lapack import dpocon
from scipy.spatial.distance import cdist


# TODO: replace with the function assigned by the instructor (and update F_TYPST, shown in the report).
# Now: the example from the RBF lecture, slide 28.
def f(p: np.ndarray) -> np.ndarray:
    x, y = p[:, 0], p[:, 1]
    return np.sin(np.pi * x) * np.sin(np.pi / 2 * y) * np.exp(-(x**2 + y**2) / 6)


F_TYPST = "sin(pi x) dot.op sin(pi / 2 y) dot.op e^(-(x^2 + y^2) / 6)"

SEED = 193328
Q = 200
TUNING_NS = [5, 9, 13, 17, 25]
TIMING_NS = TUNING_NS + [33, 49, 65, 81, 97, 113, 129, 145, 161, 177, 193, 225, 257]
BETA_H = [0.25, 0.5, 1.0, 2.0, 4.0]  # starting sweep of beta * h
PLOT_N = 17
TIME_BUDGET = 60.0  # s, for a single fit
CENTRE_TOL = 1e-8  # largest accepted error at the centres
TINY = 1e-30  # smaller entries of Phi are set to zero


class Model(NamedTuple):
    centres: np.ndarray
    weights: np.ndarray
    beta: float


# --- RBF interpolation ---------------------------------------------------------------------------


def grid(n: int) -> np.ndarray:
    t = np.arange(n) / (n - 1)
    x, y = np.meshgrid(t, t, indexing="ij")
    return np.column_stack([x.ravel(), y.ravel()])


def rbf_matrix(a: np.ndarray, b: np.ndarray, beta: float) -> np.ndarray:
    """exp(-(beta r)^2) for all pairs of points, computed in place to keep one K x K array."""
    phi = cdist(a, b, "sqeuclidean")
    phi *= -(beta**2)
    np.exp(phi, out=phi)
    # Products of tiny entries are subnormal numbers, which make the solver several times slower.
    phi[phi < TINY] = 0.0
    return phi


def fit(centres: np.ndarray, values: np.ndarray, beta: float) -> tuple[Model, str]:
    """Solve Phi a = F by Cholesky factorisation. Returns the model and a warning ('' if none)."""
    phi = rbf_matrix(centres, centres, beta)
    norm = phi.sum(axis=0).max()
    # Phi is symmetric, so phi.T is the same matrix in the column order LAPACK can overwrite.
    factor = cho_factor(phi.T, lower=True, overwrite_a=True, check_finite=False)
    rcond, _ = dpocon(factor[0], norm, uplo="L")
    weights = cho_solve(factor, values, check_finite=False)
    warning = "ill-conditioned" if rcond < np.finfo(float).eps else ""
    return Model(centres, weights, beta), warning


def evaluate(model: Model, points: np.ndarray) -> np.ndarray:
    return rbf_matrix(points, model.centres, model.beta) @ model.weights


def errors(model: Model, func, points: np.ndarray) -> tuple[float, float]:
    """RMS and maximum error of the model at the query points."""
    e = evaluate(model, points) - func(points)
    return float(np.sqrt(np.mean(e**2))), float(np.abs(e).max())


# --- Section 2: tuning of beta -------------------------------------------------------------------


def centre_error(model: Model, values: np.ndarray) -> float:
    return float(np.abs(evaluate(model, model.centres) - values).max())


def is_reliable(rms: float, centre: float) -> bool:
    """Finite results and values at the centres reproduced. Solver warnings are only recorded."""
    return bool(np.isfinite(rms) and np.isfinite(centre) and centre <= CENTRE_TOL)


def try_beta(n: int, beta_h: float, points: np.ndarray) -> dict:
    centres = grid(n)
    values = f(centres)
    row = {"n": n, "beta_h": beta_h, "beta": beta_h * (n - 1), "rms": None, "centre": None, "reliable": False}
    try:
        model, warning = fit(centres, values, row["beta"])
    except LinAlgError:
        return row | {"status": "Cholesky failed"}
    row["rms"], _ = errors(model, f, points)
    row["centre"] = centre_error(model, values)
    row["reliable"] = is_reliable(row["rms"], row["centre"])
    return row | {"status": warning or "ok"}


def best(rows: list[dict]) -> dict:
    return min((r for r in rows if r["reliable"]), key=lambda r: r["rms"])


def tune(n: int, points: np.ndarray) -> list[dict]:
    """Starting sweep, then a finer one between the neighbours of the best candidate."""
    rows = [try_beta(n, bh, points) for bh in BETA_H]
    centre = best(rows)["beta_h"]
    fine = np.geomspace(centre / 2, centre * 2, 17)
    return rows + [try_beta(n, float(bh), points) for bh in fine if bh not in BETA_H]


# --- Section 3: computation time -----------------------------------------------------------------


def available_memory() -> float:
    for line in Path("/proc/meminfo").read_text().splitlines():
        if line.startswith("MemAvailable"):
            return int(line.split()[1]) * 1024
    raise RuntimeError("MemAvailable not found")


def timed(func, *args):
    t0 = perf_counter()
    result = func(*args)
    return perf_counter() - t0, result


def benchmark(selected: dict[int, float], last_beta_h: float, test: np.ndarray) -> tuple[list[dict], dict]:
    rows = []
    fit(grid(9), f(grid(9)), 4.0)  # warm-up
    for n in TIMING_NS:
        k = n * n
        need = 8 * k**2 * 1.125  # matrix + boolean mask in rbf_matrix
        free = available_memory()
        if need > 0.9 * free:
            return rows, {"reason": "memory", "n": n, "need_gb": need / 1e9, "free_gb": free / 1e9}

        beta = selected.get(n, last_beta_h * (n - 1))
        centres = grid(n)
        values = f(centres)
        t, (model, warning) = timed(fit, centres, values, beta)
        times = [t]
        while len(times) < 5 and sum(times) < 20:
            times.append(timed(fit, centres, values, beta)[0])
        err_runs = [timed(errors, model, f, test) for _ in range(5)]
        rms, _ = err_runs[0][1]
        t_fit = median(times)
        centre = centre_error(model, values)
        rows.append({
            "n": n, "k": k, "beta": beta, "t_fit": t_fit, "reps": len(times),
            "t_err": median(t for t, _ in err_runs), "rms": rms, "centre": centre,
            "reliable": is_reliable(rms, centre), "status": warning or "ok",
        })
        print(f"N = {n:3d}  K = {k:6d}  beta = {beta:7.2f}  t_fit = {t_fit:.2e} s ({len(times)}x)  "
              f"t_err = {rows[-1]['t_err']:.2e} s  test RMS = {rms:.2e}  centres {centre:.0e}  {rows[-1]['status']}", flush=True)
        if t_fit > TIME_BUDGET:
            return rows, {"reason": "time", "n": n, "t": t_fit}
    return rows, {"reason": "end of list", "n": TIMING_NS[-1]}


def machine() -> dict:
    cpu = next((line.split(":", 1)[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
                if line.startswith("model name")), platform.processor())
    ram = next(int(line.split()[1]) * 1024 for line in Path("/proc/meminfo").read_text().splitlines()
               if line.startswith("MemTotal"))
    return {"cpu": cpu, "ram_gib": ram / 2**30, "python": platform.python_version(),
            "numpy": np.__version__, "scipy": scipy.__version__}


# --- Plots ---------------------------------------------------------------------------------------


def plot_surface(model: Model, n: int, path: Path) -> None:
    m = 201
    t = np.linspace(0, 1, m)
    z = evaluate(model, grid(m)).reshape(m, m)  # z[i, j] = s(x_i, y_j)
    fig, ax = plt.subplots(figsize=(6.5, 5.2))
    image = ax.contourf(t, t, z.T, levels=30, cmap="viridis")
    ax.plot(*model.centres.T, "r.", markersize=3, label="centres")
    ax.set(xlabel="x", ylabel="y", title=f"$s_\\beta(x, y)$, N = {n}, $\\beta$ = {model.beta:.2f}", aspect="equal")
    ax.legend(loc="lower right")
    fig.colorbar(image, label="$s_\\beta(x, y)$")
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def plot_tuning(sweeps: dict[int, list[dict]], path: Path) -> None:
    fig, ax = plt.subplots(figsize=(8, 4.5))
    for n, rows in sweeps.items():
        ok = sorted((r for r in rows if r["reliable"]), key=lambda r: r["beta_h"])
        line, = ax.loglog([r["beta_h"] for r in ok], [r["rms"] for r in ok], ".-", label=f"N = {n}")
        bad = [r for r in rows if not r["reliable"] and r["rms"] is not None]
        ax.loglog([r["beta_h"] for r in bad], [r["rms"] for r in bad], "x", color=line.get_color())
    ax.set(xlabel="$\\beta h$", ylabel="tuning RMS error")
    ax.legend()
    ax.grid(True, which="both", alpha=0.3)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def plot_timing(rows: list[dict], path: Path) -> None:
    k = np.array([r["k"] for r in rows], dtype=float)
    t_fit = np.array([r["t_fit"] for r in rows])
    t_err = np.array([r["t_err"] for r in rows])
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.loglog(k, t_fit, "o-", label="$t_{fit}$")
    ax.loglog(k, t_err, "s-", label="$t_{err}$")
    ax.loglog(k, t_fit[-1] * (k / k[-1]) ** 3, "--", color="gray", label="$\\sim K^3$")
    ax.loglog(k, t_err[-1] * (k / k[-1]), ":", color="gray", label="$\\sim K$")
    ax.axhline(TIME_BUDGET, color="r", linewidth=0.8, label="time budget")
    ax.set(xlabel="$K = N^2$", ylabel="time [s]", ylim=(t_err.min() / 3, None))
    ax.legend()
    ax.grid(True, which="both", alpha=0.3)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    folder = Path(__file__).parent
    rng = np.random.default_rng(SEED)
    tuning = rng.random((Q, 2))
    test = rng.random((Q, 2))

    sweeps, table = {}, []
    for n in TUNING_NS:
        sweeps[n] = tune(n, tuning)
        chosen = best(sweeps[n])
        model, _ = fit(grid(n), f(grid(n)), chosen["beta"])
        rms, e_max = errors(model, f, test)
        table.append(chosen | {"k": n * n, "test_rms": rms, "test_max": e_max})
        print(f"N = {n:2d}  beta = {chosen['beta']:.3f} (beta h = {chosen['beta_h']:.3f})  "
              f"tuning RMS = {chosen['rms']:.2e}  test RMS = {rms:.2e}  test max = {e_max:.2e}  "
              f"error at centres = {chosen['centre']:.1e}")
        if n == PLOT_N:
            plot_surface(model, n, folder / "surface.png")
    plot_tuning(sweeps, folder / "tuning.png")

    selected = {r["n"]: r["beta"] for r in table}
    timing, stop = benchmark(selected, table[-1]["beta_h"], test)
    print("stopped:", stop)
    plot_timing(timing, folder / "timing.png")

    results = {
        "function": F_TYPST, "seed": SEED, "q": Q, "budget": TIME_BUDGET, "centre_tol": CENTRE_TOL,
        "plot_n": PLOT_N, "machine": machine(), "tuning": table,
        "sweeps": [r for rows in sweeps.values() for r in rows], "timing": timing, "stop": stop,
    }
    (folder / "results.json").write_text(json.dumps(results, indent=1))


if __name__ == "__main__":
    main()

"""Tasks 2 and 3: choice of beta, test errors, computation time. Writes results.json for lab4.typ."""
import json
import platform
from collections.abc import Callable
from dataclasses import asdict, dataclass
from pathlib import Path
from statistics import median
from time import perf_counter
from typing import TypeVar

import matplotlib.pyplot as plt
import numpy as np
import scipy

from rbf import (X_MAX, Y_MAX, Model, Points, Vector, check, centre_error, errors, evaluate, f, fit, grid,
                 random_points, spacing)

SEED: int = 193328
Q: int = 200
TUNING_NS: list[int] = [5, 9, 13, 17, 25]
BETA_H: list[float] = [0.25, 0.5, 1.0, 2.0, 4.0]  # phi(h) = exp(-(beta h)^2), so beta h fits every N
PLOT_N: int = 17
TIME_BUDGET: float = 120.0  # s
CENTRE_TOL: float = 1e-8  # max |s(x_i) - F_i| of a reliable fit
FOLDER: Path = Path(__file__).parent

T = TypeVar("T")


@dataclass(frozen=True)
class Trial:
    """One fit while tuning beta, errors on the tuning set."""
    n: int
    beta_h: float
    beta: float
    rms: float | None
    centre: float | None
    reliable: bool
    status: str  # ok, inaccurate (centre error > CENTRE_TOL), solver failed


@dataclass(frozen=True)
class Selected:
    """Chosen beta for one N, with errors on the test set."""
    n: int
    k: int
    beta_h: float
    beta: float
    rms: float
    centre: float
    test_rms: float
    test_max: float


@dataclass(frozen=True)
class Timing:
    n: int
    k: int
    beta_h: float
    beta: float
    t_fit: float | None
    reps: int
    t_err: float | None
    rms: float | None
    status: str  # ok, too slow, no memory


@dataclass(frozen=True)
class Results:
    seed: int
    q: int
    budget: float
    centre_tol: float
    check: float
    plot_n: int
    cpu: str
    ram_gib: float
    software: str
    tuning: list[Selected]
    sweeps: list[Trial]
    timing: list[Timing]


# --- Task 2: choice of beta ----------------------------------------------------------------------


def try_beta(n: int, beta_h: float, points: Points) -> Trial:
    """Fit with beta = beta h / h. Reliable: finite errors and the data reproduced at the centres."""
    centres: Points = grid(n)
    values: Vector = f(centres)
    beta: float = beta_h / spacing(n)
    try:
        model: Model = fit(centres, values, beta)
    except np.linalg.LinAlgError:
        return Trial(n, beta_h, beta, None, None, False, "solver failed")
    rms, _ = errors(model, f, points)
    centre: float = centre_error(model, values)
    reliable: bool = bool(np.isfinite(rms) and centre <= CENTRE_TOL)
    return Trial(n, beta_h, beta, rms, centre, reliable, "ok" if reliable else "inaccurate")


def best(trials: list[Trial]) -> Trial:
    """Reliable trial with the lowest tuning RMS."""
    return min((t for t in trials if t.reliable and t.rms is not None), key=lambda t: t.rms or 0.0)


def tune(n: int, points: Points) -> list[Trial]:
    """Starting sweep, then 17 log-spaced values from half to twice the best one."""
    trials: list[Trial] = [try_beta(n, bh, points) for bh in BETA_H]
    b: float = best(trials).beta_h
    # The sweep steps by x2, so the optimum lies between the neighbours b/2 and 2b.
    # Log spacing because beta h acts as a factor; 17 points = steps of 4^(1/16) ~ 9%, with b in the middle.
    fine: list[float] = [float(bh) for bh in np.geomspace(b / 2, b * 2, 17) if bh not in BETA_H]
    return trials + [try_beta(n, bh, points) for bh in fine]


# --- Task 3: computation time --------------------------------------------------------------------


def meminfo(key: str) -> float:
    """Bytes from /proc/meminfo, e.g. MemTotal, MemAvailable."""
    line: str = next(l for l in Path("/proc/meminfo").read_text().splitlines() if l.startswith(key))
    return int(line.split()[1]) * 1024


def timed(func: Callable[..., T], *args: object) -> tuple[float, T]:
    """Elapsed time of one call, and its result."""
    t0: float = perf_counter()
    result: T = func(*args)
    return perf_counter() - t0, result


def measure(n: int, beta_h: float, test: Points) -> Timing:
    """One N. While the fit misses the centres, beta h is raised by sqrt(2)."""
    k: int = n * n
    if 16 * k**2 > 0.8 * meminfo("MemAvailable"):  # Phi + the copy np.linalg.solve factorises, 8 B each
        return Timing(n, k, beta_h, beta_h / spacing(n), None, 0, None, None, "no memory")
    centres: Points = grid(n)
    values: Vector = f(centres)
    while True:
        beta: float = beta_h / spacing(n)
        t, model = timed(fit, centres, values, beta)
        if centre_error(model, values) <= CENTRE_TOL:
            break
        beta_h *= np.sqrt(2)
    # t_fit: median of up to 5 runs, fewer when they add up to over 20 s
    times: list[float] = [t]
    while len(times) < 5 and sum(times) < 20:
        times.append(timed(fit, centres, values, beta)[0])
    # t_err: s and f at the Q test points, then E_RMS and E_max
    err_times: list[float] = [timed(errors, model, f, test)[0] for _ in range(5)]
    rms, _ = errors(model, f, test)
    t_fit: float = median(times)
    return Timing(n, k, beta_h, beta, t_fit, len(times), median(err_times), rms,
                  "ok" if t_fit <= TIME_BUDGET else "too slow")


def benchmark(beta_h: float, test: Points) -> list[Timing]:
    """N = 10, 20, 40, ... until a fit fails, then binary search between the last passing and the failing N."""
    fit(grid(9), f(grid(9)), 4.0)  # warm-up
    rows: list[Timing] = []

    def passes(n: int) -> bool:
        r: Timing = measure(n, rows[-1].beta_h if rows else beta_h, test)  # keep a raised beta h
        rows.append(r)
        print(r, flush=True)
        return r.status == "ok"

    # Double N until a fit fails. Then ok passes and fail does not: halve [ok, fail] until they are neighbours.
    ok: int = 0
    n: int = 10
    while passes(n):
        ok, n = n, 2 * n
    fail: int = n
    while fail - ok > 1:
        mid: int = (ok + fail) // 2
        if passes(mid):
            ok = mid
        else:
            fail = mid
    return rows


def software() -> str:
    return f"Python {platform.python_version()}, NumPy {np.__version__}, SciPy {scipy.__version__}"


def cpu_name() -> str:
    line: str = next(l for l in Path("/proc/cpuinfo").read_text().splitlines() if l.startswith("model name"))
    return line.split(":", 1)[1].split("@")[0].strip()


# --- Plots ---------------------------------------------------------------------------------------


def plot_surface(model: Model, n: int) -> None:
    x: Vector = np.linspace(0, X_MAX, 201)
    y: Vector = np.linspace(0, Y_MAX, 301)
    xx, yy = np.meshgrid(x, y)
    z = evaluate(model, np.column_stack([xx.ravel(), yy.ravel()])).reshape(xx.shape)
    fig, ax = plt.subplots(figsize=(5, 6))
    image = ax.contourf(x, y, z, levels=30, cmap="viridis")
    ax.plot(*model.centres.T, "r.", markersize=3, label="centres")
    ax.set(xlabel="x", ylabel="y", title=f"$s_\\beta(x, y)$, N = {n}, $\\beta$ = {model.beta:.2f}", aspect="equal")
    ax.legend(loc="lower right")
    fig.colorbar(image, label="$s_\\beta(x, y)$")
    fig.savefig(FOLDER / "surface.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def plot_timing(rows: list[Timing]) -> None:
    rows = sorted((r for r in rows if r.t_fit is not None), key=lambda r: r.n)
    k: Vector = np.array([r.k for r in rows], dtype=float)
    t_fit: Vector = np.array([r.t_fit for r in rows])
    t_err: Vector = np.array([r.t_err for r in rows])
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.loglog(k, t_fit, "o-", label="$t_{fit}$")
    ax.loglog(k, t_err, "s-", label="$t_{err}$")
    # reference slopes through the last point
    ax.loglog(k, t_fit[-1] * (k / k[-1]) ** 3, "--", color="gray", label="$\\sim K^3$")
    ax.loglog(k, t_err[-1] * (k / k[-1]), ":", color="gray", label="$\\sim K$")
    ax.axhline(TIME_BUDGET, color="r", linewidth=0.8, label="time budget")
    ax.set(xlabel="$K = N^2$", ylabel="time [s]", ylim=(t_err.min() / 3, None))
    ax.legend()
    ax.grid(True, which="both", alpha=0.3)
    fig.savefig(FOLDER / "timing.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    rng: np.random.Generator = np.random.default_rng(SEED)
    # two successive draws from one seeded generator
    tuning: Points = random_points(rng, Q)
    test: Points = random_points(rng, Q)

    sweeps: dict[int, list[Trial]] = {}
    table: list[Selected] = []
    for n in TUNING_NS:
        sweeps[n] = tune(n, tuning)
        chosen: Trial = best(sweeps[n])
        assert chosen.rms is not None and chosen.centre is not None  # reliable fits have both
        model: Model = fit(grid(n), f(grid(n)), chosen.beta)
        rms, e_max = errors(model, f, test)  # the test set is used only here, after beta is chosen
        table.append(Selected(n, n * n, chosen.beta_h, chosen.beta, chosen.rms, chosen.centre, rms, e_max))
        print(f"N = {n:2d}  beta = {chosen.beta:.3f} (beta h = {chosen.beta_h:.3f})  "
              f"tuning RMS = {chosen.rms:.1e}  test RMS = {rms:.1e}  test max = {e_max:.1e}")
        if n == PLOT_N:
            plot_surface(model, n)

    timing: list[Timing] = benchmark(table[-1].beta_h, test)
    plot_timing(timing)

    results = Results(SEED, Q, TIME_BUDGET, CENTRE_TOL, check(), PLOT_N, cpu_name(), meminfo("MemTotal") / 2**30,
                      software(), table, [t for trials in sweeps.values() for t in trials], timing)
    (FOLDER / "results.json").write_text(json.dumps(asdict(results), indent=1))


if __name__ == "__main__":
    main()

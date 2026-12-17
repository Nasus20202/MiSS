import json
import os
import platform
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import perf_counter

import matplotlib.pyplot as plt
import numpy as np


# TODO: replace F, LOW, HIGH, H, EXACT and *_TYPST (shown in the report) with the data given in class.
# Now: the example from the Monte Carlo lecture, slide 8.
# F takes an (n, d) array, one point per row. Hit and miss needs 0 <= F <= H on the domain.
def F(x: np.ndarray) -> np.ndarray:
    return np.exp(x[:, 0])


LOW = np.array([0.0])
HIGH = np.array([1.0])
H = np.e  # upper bound of F; the closer to max F, the smaller the error
EXACT = np.e - 1  # analytic value: [e^x]_0^1
INTEGRAL_TYPST = "integral_0^1 e^x dif x = [e^x]_0^1 = e - 1"
DOMAIN_TYPST = "Omega = [0, 1]"
H_TYPST = "h = max_Omega f = e"

NS = [10**k for k in range(4, 9)]
REPEATS = 20  # independent runs per N, used to average the error
CHUNK = 2**16  # small enough for the arrays to stay in the processor cache
SEED = 193328
WORKERS = os.cpu_count() or 1

VOLUME = float(np.prod(HIGH - LOW))


def sample(rng: np.random.Generator, n: int) -> np.ndarray:
    return LOW + (HIGH - LOW) * rng.random((n, len(LOW)))


def hits_part(rng: np.random.Generator, n: int) -> int:
    hits = 0
    for start in range(0, n, CHUNK):
        m = min(CHUNK, n - start)
        values = F(sample(rng, m))
        if values.min() < 0 or values.max() > H:
            raise ValueError("hit and miss needs 0 <= F <= H on the whole domain")
        hits += int(np.count_nonzero(H * rng.random(m) < values))
    return hits


def sum_part(rng: np.random.Generator, n: int) -> float:
    return sum(float(F(sample(rng, min(CHUNK, n - start))).sum()) for start in range(0, n, CHUNK))


def run_parallel(part, pool: ThreadPoolExecutor, rng: np.random.Generator, n: int):
    """Split n trials between threads, each with its own independent random stream."""
    sizes = [n // WORKERS + (i < n % WORKERS) for i in range(WORKERS)]
    return sum(pool.map(part, rng.spawn(WORKERS), sizes))


def hit_and_miss(pool: ThreadPoolExecutor, rng: np.random.Generator, n: int) -> float:
    return VOLUME * H * run_parallel(hits_part, pool, rng, n) / n


def mean_value(pool: ThreadPoolExecutor, rng: np.random.Generator, n: int) -> float:
    return VOLUME * run_parallel(sum_part, pool, rng, n) / n


def plot_convergence(rows: list[dict], path: Path) -> None:
    n = np.array([r["n"] for r in rows], dtype=float)
    fig, ax = plt.subplots(figsize=(8, 5))
    for key, label, color in (("hm", "hit and miss", "C0"), ("mv", "mean value", "C1")):
        rmse = np.array([r[key]["rmse"] for r in rows])
        for row in rows:
            ax.loglog([row["n"]] * REPEATS, row[key]["errors"], ".", color=color, alpha=0.25)
        ax.loglog(n, rmse, "o-", color=color, label=f"{label}: RMS error of {REPEATS} runs")
        ax.loglog(n, rmse[0] * np.sqrt(n[0] / n), "--", color=color, alpha=0.6, label=f"{label}: slope $N^{{-1/2}}$")
    ax.set(xlabel="N", ylabel="$|\\hat{V} - V|$", title="Monte Carlo integration error vs number of trials")
    ax.legend()
    ax.grid(True, which="both", alpha=0.3)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def cpu_name() -> str:
    info = Path("/proc/cpuinfo")
    lines = info.read_text().splitlines() if info.exists() else []
    return next((x.split(":", 1)[1].strip() for x in lines if x.startswith("model name")), platform.processor())


def main() -> None:
    folder = Path(__file__).parent
    rng = np.random.default_rng(SEED)
    rows = []
    with ThreadPoolExecutor(WORKERS) as pool:
        for n in NS:
            row = {"n": n}
            for key, method in (("hm", hit_and_miss), ("mv", mean_value)):
                t0 = perf_counter()
                values = np.array([method(pool, rng, n) for _ in range(REPEATS)])
                seconds = (perf_counter() - t0) / REPEATS
                errors = np.abs(values - EXACT)
                row[key] = {"value": float(values[0]), "errors": errors.tolist(),
                            "rmse": float(np.sqrt(np.mean(errors**2))), "time": seconds}
            rows.append(row)
            print(f"N = {n:>10d}  " + "  ".join(
                f"{k}: {row[k]['value']:.8f} RMS err {row[k]['rmse']:.2e} ({row[k]['time']:.3f} s)"
                for k in ("hm", "mv")), flush=True)

    # Theoretical error is sigma / sqrt(N); sigma of F estimated from a separate sample.
    sigma_f = VOLUME * float(F(sample(rng, 10**6)).std(ddof=1))
    sigma_hm = float(np.sqrt(EXACT * (VOLUME * H - EXACT)))

    plot_convergence(rows, folder / "convergence.png")
    (folder / "results.json").write_text(json.dumps({
        "integral": INTEGRAL_TYPST, "domain": DOMAIN_TYPST, "bound": H_TYPST, "exact": EXACT, "volume": VOLUME,
        "seed": SEED, "repeats": REPEATS, "workers": WORKERS, "cpu": cpu_name(),
        "sigma_hm": sigma_hm, "sigma_mv": sigma_f, "rows": rows}, indent=1))
    print(f"sigma: hit and miss {sigma_hm:.4f}, mean value {sigma_f:.4f}, ratio {sigma_hm / sigma_f:.2f}")


if __name__ == "__main__":
    main()

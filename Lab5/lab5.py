from pathlib import Path
from time import perf_counter

import numpy as np
import matplotlib.pyplot as plt

# Integral from the lecture example; replace F, LOW, HIGH, H and EXACT with the data given in class.
# EXACT: antiderivative evaluated at the bounds, int_0^1 e^x dx = [e^x]_0^1 = e - 1.
# For several variables integrate one variable at a time (Fubini), e.g. int int x*y dx dy = (int x dx)(int y dy).
# H: any upper bound of f on the domain (here max e^x = e); a tighter bound gives fewer misses.
F = lambda x: np.exp(x[:, 0])
LOW = np.array([0.0])
HIGH = np.array([1.0])
H = np.e
EXACT = np.e - 1

NS = [10**k for k in range(4, 9)]
CHUNK = 10**7
SEED = 193328

VOLUME = np.prod(HIGH - LOW)


def sample(rng: np.random.Generator, n: int) -> np.ndarray:
    return LOW + (HIGH - LOW) * rng.random((n, len(LOW)))


def chunks(n: int):
    while n > 0:
        m = min(n, CHUNK)
        yield m
        n -= m


def hit_and_miss(rng: np.random.Generator, n: int) -> float:
    hits = 0
    for m in chunks(n):
        hits += np.count_nonzero(H * rng.random(m) < F(sample(rng, m)))
    return VOLUME * H * hits / n


def mean_value(rng: np.random.Generator, n: int) -> tuple[float, float]:
    s = s2 = 0.0
    for m in chunks(n):
        f = F(sample(rng, m))
        s += f.sum()
        s2 += (f * f).sum()
    mean = s / n
    var = (s2 - n * mean**2) / (n - 1)
    return VOLUME * mean, VOLUME * np.sqrt(var / n)


def plot_convergence(ns, err_hm, err_mv, sigma_mv, path: Path) -> None:
    ns = np.array(ns, dtype=float)
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.loglog(ns, err_hm, "o-", label="hit and miss")
    ax.loglog(ns, err_mv, "s-", label="mean value")
    ax.loglog(ns, sigma_mv, "k:", label="mean value: estimated $\\sigma_c$")
    ax.loglog(ns, err_hm[0] * np.sqrt(ns[0] / ns), "--", color="gray", label="$\\sim N^{-1/2}$")
    ax.set_xlabel("N")
    ax.set_ylabel("$|\\hat{V} - V|$")
    ax.set_title("Monte Carlo integration error vs number of trials")
    ax.legend()
    ax.grid(True, which="both", alpha=0.3)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    folder = Path(__file__).parent
    rng = np.random.default_rng(SEED)
    print(f"exact V = {EXACT:.10f}")

    err_hm, err_mv, sigma_mv = [], [], []
    for n in NS:
        t0 = perf_counter()
        v_hm = hit_and_miss(rng, n)
        t_hm = perf_counter() - t0

        t0 = perf_counter()
        v_mv, s_mv = mean_value(rng, n)
        t_mv = perf_counter() - t0

        err_hm.append(abs(v_hm - EXACT))
        err_mv.append(abs(v_mv - EXACT))
        sigma_mv.append(s_mv)
        print(
            f"N = {n:>10d}  hit&miss: {v_hm:.8f} err {err_hm[-1]:.2e} ({t_hm:.2f} s)  "
            f"mean: {v_mv:.8f} err {err_mv[-1]:.2e} sigma {s_mv:.2e} ({t_mv:.2f} s)"
        )

    plot_convergence(NS, np.array(err_hm), np.array(err_mv), np.array(sigma_mv), folder / "convergence.png")


if __name__ == "__main__":
    main()

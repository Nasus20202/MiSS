import warnings
from pathlib import Path
from time import perf_counter

import numpy as np
import matplotlib.pyplot as plt
from scipy.io import loadmat
from scipy.linalg import LinAlgWarning, solve
from scipy.spatial.distance import cdist

warnings.filterwarnings("ignore", category=LinAlgWarning)

X_MIN, X_MAX = 0.0, 3.0
Y_MIN, Y_MAX = -3.0, 1.0
EPS_TARGET = 0.05
BETAS = np.logspace(-0.5, 1.5, 200)
GRID = 200

RBFS = {
    "gaussian": lambda r, b: np.exp(-((b * r) ** 2)),
    "multiquadric": lambda r, b: np.sqrt(1 + (b * r) ** 2),
    "inverse quadric": lambda r, b: 1 / (1 + (b * r) ** 2),
}


def load(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    d = loadmat(path)
    pts_a = np.column_stack([d["xt"].ravel(), d["yt"].ravel()])
    pts_b = np.column_stack([d["xv"].ravel(), d["yv"].ravel()])
    return pts_a, d["ft"].ravel(), pts_b, d["fv"].ravel()


def fit(phi, beta: float, r_aa: np.ndarray, f: np.ndarray) -> np.ndarray:
    return solve(phi(r_aa, beta), f, assume_a="sym")


def evaluate(phi, beta: float, r_qa: np.ndarray, a: np.ndarray) -> np.ndarray:
    return phi(r_qa, beta) @ a


def errors(f_ref: np.ndarray, f_hat: np.ndarray) -> tuple[float, float]:
    e = np.abs(f_ref - f_hat)
    return e.max(), e.mean()


def sweep(phi, r_aa, r_ba, ft, fv) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    e_max, e_mean, cond = [], [], []
    for beta in BETAS:
        a = fit(phi, beta, r_aa, ft)
        mx, mn = errors(fv, evaluate(phi, beta, r_ba, a))
        e_max.append(mx)
        e_mean.append(mn)
        cond.append(np.linalg.cond(phi(r_aa, beta)))
    return np.array(e_max), np.array(e_mean), np.array(cond)


def plot_sweep(results: dict, path: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    for name, (e_max, e_mean, cond) in results.items():
        line, = axes[0].loglog(BETAS, e_mean, label=f"{name}: $\\varepsilon_{{mean}}$")
        axes[0].loglog(BETAS, e_max, "--", color=line.get_color(), label=f"{name}: $\\varepsilon_{{max}}$")
        axes[1].loglog(BETAS, cond, label=name)
    axes[0].axhline(EPS_TARGET, color="k", linewidth=0.8, label="target $\\varepsilon_{mean}$")
    axes[0].set_xlabel("$\\beta$")
    axes[0].set_ylabel("error")
    axes[0].set_title("Error on validation set (B)")
    axes[0].legend(fontsize=8)
    axes[1].set_xlabel("$\\beta$")
    axes[1].set_ylabel("cond($\\Phi$)")
    axes[1].set_title("Condition number of $\\Phi$")
    axes[1].legend()
    for ax in axes:
        ax.grid(True, which="both", alpha=0.3)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def plot_surface(phi, beta: float, a: np.ndarray, pts_a: np.ndarray, ft: np.ndarray, title: str, path: Path) -> None:
    gx, gy = np.meshgrid(np.linspace(X_MIN, X_MAX, GRID), np.linspace(Y_MIN, Y_MAX, GRID))
    grid = np.column_stack([gx.ravel(), gy.ravel()])
    gz = evaluate(phi, beta, cdist(grid, pts_a), a).reshape(gx.shape)

    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(projection="3d")
    ax.plot_surface(gx, gy, gz, cmap="viridis", linewidth=0, antialiased=False, alpha=0.9)
    ax.scatter(pts_a[:, 0], pts_a[:, 1], ft, color="r", s=8, label="dataset A")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_zlabel("f(x, y)")
    ax.set_title(title)
    ax.legend()
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    folder = Path(__file__).parent
    pts_a, ft, pts_b, fv = load(folder / "dataset0.mat")
    print(f"K = {len(ft)} (dataset A), Q = {len(fv)} (dataset B)")

    r_aa = cdist(pts_a, pts_a)
    r_ba = cdist(pts_b, pts_a)

    results = {name: sweep(phi, r_aa, r_ba, ft, fv) for name, phi in RBFS.items()}
    plot_sweep(results, folder / "sweep.png")

    for name, phi in RBFS.items():
        e_max, e_mean, cond = results[name]
        i = np.argmin(e_mean)
        beta = BETAS[i]
        print(
            f"{name:16s} best beta = {beta:.4f}: eps_mean = {e_mean[i]:.4f}, "
            f"eps_max = {e_max[i]:.4f}, cond = {cond[i]:.2e}, "
            f"target {'OK' if e_mean[i] < EPS_TARGET else 'NOT met'}"
        )

        t0 = perf_counter()
        a = fit(phi, beta, cdist(pts_a, pts_a), ft)
        f_hat = evaluate(phi, beta, cdist(pts_b, pts_a), a)
        dt = perf_counter() - t0
        print(f"{'':16s} fit + evaluation time: {dt * 1e3:.2f} ms")

        slug = name.replace(" ", "_")
        plot_surface(
            phi, beta, a, pts_a, ft,
            f"RBF {name}, $\\beta = {beta:.3f}$, $\\varepsilon_{{mean}} = {errors(fv, f_hat)[1]:.4f}$",
            folder / f"surface_{slug}.png",
        )


if __name__ == "__main__":
    main()

"""Task 1: Gaussian RBF interpolation on a regular grid."""
from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray
from scipy.spatial.distance import cdist

type Points = NDArray[np.float64]  # one point (x, y) per row
type Vector = NDArray[np.float64]

# Set 1: D = [0, 2] x [0, 3]
X_MAX: float = 2.0
Y_MAX: float = 3.0


def f(p: Points) -> Vector:
    x: Vector = p[:, 0]
    y: Vector = p[:, 1]
    return np.sin(np.pi * x) * np.sin(2 * np.pi / 3 * y) * np.exp(-0.35 * x)


@dataclass(frozen=True)
class Model:
    centres: Points  # x_1 ... x_K
    weights: Vector  # a_1 ... a_K
    beta: float


def grid(n: int) -> Points:
    """N x N grid on D."""
    x, y = np.meshgrid(np.linspace(0, X_MAX, n), np.linspace(0, Y_MAX, n), indexing="ij")
    return np.column_stack([x.ravel(), y.ravel()])


def spacing(n: int) -> float:
    """Smaller grid step, h_x."""
    return X_MAX / (n - 1)


def random_points(rng: np.random.Generator, q: int) -> Points:
    """Uniform on D."""
    return rng.random((q, 2)) * [X_MAX, Y_MAX]


def rbf_matrix(a: Points, b: Points, beta: float) -> NDArray[np.float64]:
    """M_ij = exp(-(beta |a_i - b_j|)^2)."""
    return np.exp(-(beta**2) * cdist(a, b, "sqeuclidean"))


def fit(centres: Points, values: Vector, beta: float) -> Model:
    """Weights a from Phi a = F, Phi_ij = phi(|x_i - x_j|)."""
    phi: NDArray[np.float64] = rbf_matrix(centres, centres, beta)
    return Model(centres, np.linalg.solve(phi, values), beta)


def evaluate(model: Model, points: Points) -> Vector:
    """s(q_j) = sum_i a_i phi(|q_j - x_i|)."""
    # @ is matrix times vector: row j gives sum_i M_ji a_i, the sum above.
    return rbf_matrix(points, model.centres, model.beta) @ model.weights


def errors(model: Model, func: Callable[[Points], Vector], points: Points) -> tuple[float, float]:
    """E_RMS and E_max of e_j = s(q_j) - f(q_j)."""
    e: Vector = evaluate(model, points) - func(points)
    return float(np.sqrt(np.mean(e**2))), float(np.abs(e).max())


def centre_error(model: Model, values: Vector) -> float:
    """max |s(x_i) - F_i|."""
    return float(np.abs(evaluate(model, model.centres) - values).max())


def check(n: int = 5, beta_h: float = 1.0) -> float:
    """Task 1 check: max |s(x_i) - F_i| on a small grid."""
    centres: Points = grid(n)
    values: Vector = f(centres)
    model: Model = fit(centres, values, beta_h / spacing(n))
    return centre_error(model, values)


if __name__ == "__main__":
    print(f"N = 5, beta h = 1: max |s(x_i) - F_i| = {check():.1e}")

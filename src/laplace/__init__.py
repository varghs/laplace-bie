import numpy as np
import matplotlib.pyplot as plt

x0 = np.array([1.5, 1.0])
x = np.array([[0.2, 0.1], [-0.3, 0.2], [0.0, -0.35]])

def exact(points):
    return np.log(np.linalg.norm(points - x0, axis=1))

def kernel(targets, sources, normals):
    diff = targets[:, None, :] - sources[None, :, :]
    dist2 = np.sum(diff**2, axis=2)
    dot = np.sum(diff * normals[None, :, :], axis=2)
    with np.errstate(invalid="ignore"):
        return dot / (2 * np.pi * dist2)

def solve(N):
    t = 2 * np.pi*np.arange(N) / N
    r = 1 + 0.3 * np.cos(5*t)
    rp = -1.5 * np.sin(5*t)
    rpp = -7.5 * np.cos(5*t)

    m1 = np.column_stack((np.cos(t), np.sin(t)))
    m2 = np.column_stack((-np.sin(t), np.cos(t)))

    y = np.column_stack((r * np.cos(t), r * np.sin(t)))
    yp = rp[:, None] * m1 + r[:, None] * m2
    ypp = (rpp - r)[:, None] * m1 + 2 * rp[:, None] * m2

    speed = np.linalg.norm(yp, axis=1)
    w = 2*np.pi/N * speed
    n = np.column_stack((yp[:, 1], -yp[:, 0])) / speed[:, None]
    kappa = (yp[:, 0]*ypp[:, 1] - ypp[:, 0]*yp[:, 1]) / speed**3

    K = kernel(y, y, n)
    np.fill_diagonal(K, -kappa / (4 * np.pi))
    A = -0.5*np.eye(N) + K * w
    assert N < 100 or np.max(np.abs(A @ np.ones(N) + 1)) < 1e-6
    sigma = np.linalg.solve(A, exact(y))

    return y, n, w, sigma

def error_at(points, y, n, w, sigma):
    u = kernel(points, y, n) @ (sigma * w)

    return np.abs(u - exact(points))

def main() -> None:
    Ns = range(25, 251, 25)
    errors = [np.max(error_at(x, *solve(N))) for N in Ns]

    plt.semilogy(Ns, errors, "o-")
    plt.xlabel("Number of boundary points N")
    plt.ylabel("Max error at interior points")
    plt.title("Interior Dirichlet problem: convergence")
    plt.grid(True)
    plt.savefig("convergence.png", dpi=200)

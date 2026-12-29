from laplace import solve, error_at
import numpy as np
from matplotlib.path import Path
import matplotlib.pyplot as plt


def main() -> None:
    g = np.linspace(-1.35, 1.35, 300)
    X, Y = np.meshgrid(g, g)

    points = np.column_stack((X.ravel(), Y.ravel()))
    
    y, n, w, sigma = solve(200)
    inside = Path(y).contains_points(points)
    E = np.full(len(points), np.nan)
    E[inside] = np.log10(np.maximum(error_at(points[inside], y, n, w, sigma), 1e-16))
    plt.pcolormesh(X, Y, E.reshape(X.shape), vmin=-16, vmax=0)
    plt.colorbar(label="log10 error")
    plt.axis("equal")
    plt.title("Error before close evaluation, N = 200")
    plt.savefig("error_before.png", dpi=200)


if __name__ == "__main__":
    main()

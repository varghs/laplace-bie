# A 2D Laplace solver using boundary integral equations
This project solves the interior Dirichlet problem

$$
\left\{
\begin{alignedat}{2}
\Delta u &= 0 &\quad& \text{in } \Omega \\
u &= f &\quad& \text{on } \partial \Omega
\end{alignedat}
\right.
$$

on a star-shaped domain with boundary $r(t) = 1 + 0.3\cos 5t$.

![Convergence of the error with the number of boundary points](convergence.png)

The maximum error at three interior points falls exponentially, from about $7 \times 10^{-3}$ at $N = 25$ to round-off (below $10^{-15}$) at $N = 200$.

## Method
The solution is written as a double-layer potential with unknown density $\sigma$:

$$
u(x) = \int_{\partial\Omega} K(x, y)\sigma(y)ds_y, \qquad K(x, y) = \frac{1}{2\pi} \frac{(x-y) \cdot n(y)}{|x-y|^2}
$$

where $n$ is the outward unit normal. This $u$ is harmonic in $\Omega$ for any $\sigma$, so all that remains is to satisfy the boundary condition.

Letting $x$ approach the boundary from inside gives a second-kind integral equation:

$$
-\frac{1}{2}\sigma(x) + \int_{\partial\Omega} K(x, y)\sigma(y)ds_y = f(x), \qquad x \in \partial\Omega
$$

We approximate a solution with the Nystrom method, using the trapezoidal rule at $N$ points equally spaced in $t$. On the diagonal, $K$ is replaced by its limit $-\kappa/(4\pi)$, where $\kappa$ is the signed curvature. The linear system is solved directly.

## Running it
 
With [uv](https://docs.astral.sh/uv/) installed, run this from the project folder:
 
```bash
uv run laplace
```
 
This solves the problem for $N = 25, 50, \dots, 250$ and saves `convergence.png`.
 
## Verification
 
- **Exact solution.** We test with $f = u\rvert_{\partial\Omega}$ where $u(x) = \log|x - x_0|$, $x_0 = (1.5, 1)$ outside the domain. The unique solution is $u$ so we can compute the error of the solution directly.
- **Constant density.** For $\sigma = 1$, the double-layer potential tends to $-1$ at the boundary from inside, so the system matrix should satisfy $A\mathbf{1} \approx -\mathbf{1}$. This tests the normals, weights and curvature together.
 
## Limitations and next steps
 
- Accuracy degrades within a few point spacings of the boundary, where the trapezoidal rule cannot resolve the sharply peaked kernel. The next step is to map this error and apply the close-evaluation method of Barnett, Wu and Veerapaneni.
- The matrix is dense and solved directly, which limits $N$. GMRES with a fast multipole method would scale further.
 
## Reference
 
A. H. Barnett, B. Wu and S. Veerapaneni, "Spectrally accurate quadratures for evaluation of layer potentials close to the boundary for the 2D Stokes and Laplace equations," *SIAM J. Sci. Comput.* 37(4), 2015. [arXiv:1410.2187](https://arxiv.org/abs/1410.2187)

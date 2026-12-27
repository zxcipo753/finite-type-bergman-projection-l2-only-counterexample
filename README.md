# Finite-type domains with Bergman projection bounded only on $L^2$

[Peiwei Wu](https://orcid.org/0009-0008-3096-1669) and [Qian Peng](https://orcid.org/0009-0009-2486-2485)  
December 28, 2026 · [Correspondence with Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Exact finite checks](verify.py) · [Citation](CITATION.cff)

## Two domains in every dimension $n\ge 3$

Both domains are bounded and pseudoconvex with real-analytic boundary of maximum D'Angelo 1-type eight. Their ordinary Bergman projections, defined with Lebesgue volume, satisfy a strong $L^p$ estimate exactly at $p=2$.

**Theorem 1.** With $w\in\mathbb C^{n-2}$, the complete Reinhardt domain is

$$
\Omega=\{ |z_1|^8+|z_2|^8+|z_1z_2^2|^2+\lVert w\rVert^2<1\}.
$$

On the character of $m_N=z_2w_1^N$, the exact norm is $\lVert m_N\rVert_p\lVert m_N\rVert_q/\lVert m_N\rVert_2^2$, where $1/p+1/q=1$. For fixed $p\ne2$ it has order

$$
\frac{N^{|1/2-1/p|/8}}{1+\log N}.
$$

Section 3 gives an explicit lower constant. Each finite test has polynomial output. A convergent sum on distinct characters gives a single input for each $p\ne2$. Above 2 the ordinary projection of that input lies outside $L^p$. Below 2 the uniform estimate already fails on $L^2\cap L^p$, although every $L^2$ input projects into $L^2\subset L^p$. The single input then lies in $L^p\setminus L^2$ and its absolutely convergent interior kernel integral lies outside $L^p$. This distinction includes the strong endpoints.

**Theorem 7.** Write $\eta\in\mathbb C^{n-3}$ and $w\in\mathbb C$, and put $H=|z_1|^8+|z_2|^8+|z_1z_2^2|^2+\lVert\eta\rVert^2$. The domain

$$
D_*=\{(1+|z_1|^2+|z_2|^2+|z_1+z_2|^2)|w|^2+H<2\operatorname{Re}w\}
$$

has just one weakly pseudoconvex boundary point, the origin. Lemma 6 uses rotations on an interior comparison set and a holomorphic function on the entire domain. The proof gives a sufficient condition involving a supporting half-plane and two inclusions. A convex example at the end of the paper has the same weak locus and maximum type, with the full range.

## Scope

The examples answer the universal assertions in [Zeytuncu's survey, §5, Questions 2, 3 and 5](https://arxiv.org/pdf/2005.08311#page=9). The intersection of strong ranges over all smooth bounded pseudoconvex finite-type domains in each dimension $n\ge3$ is $\{2\}$. Classification for individual arbitrary finite-type domains remains open.

The proof is independent of any classification for intersections of monomial inequalities. In that separate polyhedral setting, the irrationality obstruction to a nontrivial interval requires an irrational extreme ray of the logarithmic recession cone. An arbitrary irrational direction does not suffice. For example, the positive orthant contains $(1,\sqrt2,1)$ although its extreme rays are the rational coordinate axes. When every extreme ray is rational, take the primitive integer generators $v$ and put $\kappa=\max(\{1\}\cup\{\sum_i v_i\})$. The divergent-monomial argument for the finite interior endpoints $2\kappa/(\kappa+1)$ and $2\kappa/(\kappa-1)$ concerns only $\kappa>1$. When $\kappa=1$ the open interval is $(1,\infty)$, and the strong endpoints require separate arguments. The paper proves the endpoint failures on its own two domains directly.

## Reproduction

From this directory, run the following commands with Tectonic and Python 3.8 or newer installed.

~~~sh
tectonic main.tex
OMP_NUM_THREADS=1 python3 -I -B verify.py
~~~

The script uses only the Python standard library. It reads no project files. Its assertions cover the following finite calculations.

| Part of the paper | Checks |
| --- | --- |
| Geometry | Mixed Levi entries, 1,000 order triples, nonconvex midpoint, change of phase, inner inclusion constant and a Jacobian minor |
| Lemma 4 and Proposition 5 | Two radial vertices, seven disjoint-box sums and 50 simplex integrals, including five with power zero |
| Theorem 1 | 550 rational exponents, eight more at distances down to $10^{-500}$ from 2, the endpoint exponent and four rational lower certificates for $n=3$, $p=4$, $N=2^b$ with $b=1024,2048,4096,8192$ |
| Lemma 6 and Theorem 7 | 100 finite Gram projections, Taylor coefficients of the normal factor and finite annular sums in dimensions 3 through 17 |

The proofs for all curves, all exponents and all scales, the kernel convergence and the Hilbert space compression are analytic. The script provides finite checks only.

To check the distributed files before rebuilding, run the following command. A new PDF build can have a different creation timestamp.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
~~~

## Lean 4 formalization (partial)

The companion archive `finite-type-bergman-l2-only-lean4-v101.tar.gz` provides a partial Lean 4 formalization of the core Lebesgue moment ratio estimate (`Bergman.ratio_estimate`) and rank-one dual test failure (`Bergman.rank_one_failure`) with zero custom axioms. Full geometric conclusions and localization remain proved analytically; see `LEAN_BUNDLE/SCOPE.md` inside the archive.

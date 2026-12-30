# Finite-type domains with Bergman projection bounded only on $L^2$

Peiwei Wu and Qian Peng

December 28, 2026 · [Correspondence with Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Current source](main.tex) · [Exact finite checks](verify.py) · [Citation](CITATION.cff)

**Edition note.** The source and metadata describe the 1.1.0 revision. The [archived PDF](main.pdf) is the unchanged 1.0.1 edition and predates the new results in Sections 4–6. The first-release date is unchanged.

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

has just one weakly pseudoconvex boundary point, the origin. Lemma 6 computes the compressed norm from the least squared norm needed to prescribe a Taylor coefficient. The interior inclusions may hold along a sequence. The new local version on bounded pseudoconvex domains requires a $C^1$ boundary point and uses Hörmander's estimate. Both explicit examples have direct proofs.

**Theorem 8.** Put $x=|1/2-1/p|(\log N)/8$. Uniformly for $1\le p\le\infty$, $R_p(N)$ has order $e^x/(1+x)$. Section 5 gives a relative asymptotic for $R_p(N)-1$ for every $p\ne2$, with explicit constants. Along sequences with $N\to\infty$ and $0<x\to0$, the excess is asymptotic to $x^2/6$.

**Corollary 9.** At every even maximum type from eight in dimension three and from six in higher dimensions, arbitrarily small smooth perturbations can reduce the full open range to $\{2\}$ while preserving the unique weak point, its type and Levi corank. Section 6 estimates the compressed norm uniformly in depth, exponent and perturbation size.

## Scope

The examples answer the universal assertion of Question 2, the finite-type part of Question 3 and Question 5 of [Zeytuncu's survey, Section 5](https://arxiv.org/pdf/2005.08311#page=9). Compactness of the $\bar\partial$-Neumann operator alone forces no additional strong exponent in Question 6. These conclusions do not classify arbitrary domains.

[The Bergman and Szegő projections on finite-type Reinhardt domains](https://github.com/zxcipo753/bergman-szego-dichotomy-finite-type-reinhardt-domains/releases/tag/v1.0.0) revisits both examples and the fixed-exponent volume calculation, extends compression to surface area and studies the Reinhardt range dichotomy. The present proofs are independent of those results.

## Reproduction

Run the following command with Python 3.8 or newer.

~~~sh
OMP_NUM_THREADS=1 python3 -I -B verify.py
~~~

The script uses only the Python standard library. It reads no project files. Its assertions cover the following finite calculations.

| Part of the paper | Checks |
| --- | --- |
| Geometry | Mixed Levi entries, 1,000 order triples, nonconvex midpoint, change of phase, inner inclusion constant and a Jacobian minor |
| Lemma 4 and Proposition 5 | Two radial vertices, seven disjoint-box sums and 50 simplex integrals, including five with power zero |
| Theorem 1 | 550 rational exponents, eight more at distances down to $10^{-500}$ from 2, the endpoint exponent and four rational lower certificates for $n=3$, $p=4$, $N=2^b$ with $b=1024,2048,4096,8192$ |
| Lemma 6 and Theorem 7 | 100 finite Gram projections with independent least-norm calculations, Taylor coefficients of the normal factor and finite annular sums in dimensions 3 through 17 |
| Sections 5 and 6 | Limiting variance, supremum critical points and 10,980 perturbation exponent cases |

The proofs for all curves, all exponents and all scales, the kernel convergence and the Hilbert space compression are analytic. The script provides finite checks only.

The manifest covers the files as supplied, including the archived PDF. To check the files and typeset the revised source separately with Tectonic, run the following commands.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
mkdir -p build
tectonic --outdir build main.tex
~~~

## Partial Lean 4 formalization

The [companion archive](finite-type-bergman-l2-only-lean4-v110.tar.gz) retains the verified Lean source, proof stream and historical check logs. Its scope document separates the fixed finite-exponent moment estimates and rank-one tests from the analytic identification with the Bergman projection. The strengthened localization, varying exponents and perturbation family are outside the formalization. Historical checks refer to the original inputs. The revised source, script and citation metadata are included in the manuscript subdirectory with separate fingerprints.

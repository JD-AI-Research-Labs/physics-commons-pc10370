# Poisson input in the sandpile group

Let $G$ be a wired square of side $L$ or the square torus of side $L$ with one chosen vertex designated as the sink. Take $L\ge3$. For a wired square allow the additional deletion of any $o(L^2)$ vertices, wiring them to the sink as well. Keep one edge to the sink for each lost neighbor, dropping sink loops. Let $n$ be the number of nonsink vertices, each of degree four. All assertions with $o(n)$ errors hold along **every** such sequence. The reduced Laplacian is $D$, with diagonal four and off-diagonal entries minus the edge multiplicities.

Every class in $\mathbb Z^n/D\mathbb Z^n$ has a unique recurrent representative, a stable vector with entries in $\{0,1,2,3\}$. See [Levine, Lemmas 8–9](https://arxiv.org/pdf/1402.3283#page=9), deleting the fixed sink coordinate. Let $U$ be uniform on these classes and $P$ the class of independent Poisson entries of common mean $r\ge2.05$. We show
$$
     \limsup \frac1n\log\mathbb E_U[(dP/dU)^2]<0.00711.              \tag{1}
$$
This allows transfer of events with exponentially small uniform probability, including the two tails in [the tree argument](trees.md). We use the harmonic-modulo-one coordinates familiar from [Hough, Jerison and Levine](https://arxiv.org/abs/1703.00827). We do not need a mixing estimate.

## 1. A shifted Gaussian bound

The characters are indexed by $x\in D^{-1}\mathbb Z^n/\mathbb Z^n$, acting on a vector $b$ by $\exp(2\pi i x\cdot b)$. Parseval and the Poisson formula give
$$
              \mathbb E_U[(dP/dU)^2]
       = \sum_x\prod_j\exp[-2r(1-\cos(2\pi x_j))].                 \tag{2}
$$
Put
$$
 A=63.4,\qquad h=0.311,\qquad w=0.00143,\qquad
                 f(v)=\sum_{l\in\mathbb Z} e^{-A(v-l)^2}.
$$
The following pointwise majorization holds for every real $v$,
$$
 e^{-4.10(1-\cos(2\pi v))}
             \le f(v)+w f(v-h)+w f(v+h).                           \tag{3}
$$

For verification take $0\le v\le1/2$ by symmetry. Up to $1/4$ use $1-\cos x\ge x^2/2-x^4/24$, giving the bound by $e^{-Av^2}$ alone. For the rest the function on the left decreases. On each interval $[i/8000,(i+1)/8000]$, use its value at the left endpoint and on the right retain just the Gaussians centered at $0,h,1-h$, each at its smaller endpoint value. The rational check in [verify.py](verify.py), function **gaussian**, bounds the necessary $w$ by $0.001416$.

Expand the shifts in the product in (2). For any fixed choice of shifts $s$ the summation over characters and all periods gives exactly
$$
            \sum_{v\in D^{-1}\mathbb Z^n}e^{-A\|v-s\|^2}.
$$
This is maximal at $s=0$, since its Fourier series on the lattice torus has nonnegative coefficients by the Gaussian transform (equivalently integrate the translates over one fundamental cell). Consequently
$$
        \mathbb E_U[(dP/dU)^2]
         \le(1+2w)^n \sum_{m\in\mathbb Z^n} e^{-A\|D^{-1}m\|^2}.   \tag{4}
$$

## 2. Successive Gaussian summation

Order the vertices lexicographically in square coordinates, using an arbitrary fixed cut for the torus. Let $p_j$ be the distance in $\mathbb R^n$ of row $j$ of $D$ from the span of earlier rows. These numbers are positive by invertibility, and $p_j\le\sqrt{20}$. Orthogonalizing rows gives $D=BQ$ with $Q$ orthogonal and $B$ lower triangular with diagonal $p_j$. Therefore the squared norm in (4) is $\|B^{-1}m\|^2$. Sum over $m_n$ first. The last coordinate of $B^{-1}m$ has the form $(m_n-u)/p_n$, where $u$ depends only on the earlier integers. As before a shifted Gaussian sum is at most the unshifted one. Iterating gives the bound
$$
       \sum_{m\in\mathbb Z^n} e^{-A\|D^{-1}m\|^2}
                      \le\prod_{j=1}^n\theta(p_j),\qquad
       \theta(p)=\sum_{l\in\mathbb Z}e^{-A l^2/p^2}.              \tag{5}
$$

Write $F(t)=4-2\cos t_1-2\cos t_2$ with normalized measure $d\omega$ on the two-dimensional frequency torus, and set
$$
                   \tau=\exp\int \log F\,d\omega .
$$
For each $\epsilon>0$ all but $o(n)$ of the $p_j$ are at most $\tau+\epsilon$. We give the approximation details, since a determinant bound alone would control only their geometric mean.

For $\delta>0$ put $l=\log(F+\delta)$, a real smooth even function with real absolutely summable Fourier coefficients. With $H$ the lattice points strictly preceding zero in lexicographic order, set
$$
     g(t)=\exp\left(-2\sum_{k\in H}\widehat l(k)e^{ik\cdot t}\right).
$$
Then $(F+\delta)|g|=\exp(\widehat l(0))$. The Fourier series of $g$ is absolutely convergent with real coefficients, constant one and all remaining frequencies in $H$. This follows by the exponential series, since $H+H\subset H$. By integrability of the logarithmic singularity, $\exp(\widehat l(0))\to\tau$ as $\delta\downarrow0$. Choose $\delta$ small and then a finite truncation $g_0$ retaining the constant term so $\|F g_0\|_{L^2(d\omega)}\le\tau+\epsilon$.

In the interior this norm is precisely the Euclidean norm of row $j$ plus a fixed linear combination of earlier rows, by the Fourier isometry on the lattice. The finite support and its neighbors fit in these coordinates at all vertices outside fixed-width boundary and cut strips and fixed-radius neighborhoods of the deleted sites. These exceptions have size $o(n)$. This proves the claimed pivot bound.

## 3. Constants and tree entropy

Integrating one coordinate gives
$$
     \log\tau=\frac1{2\pi}\int_{-\pi}^\pi
                   \operatorname{arcosh}(2-\cos t)\,dt
            =\frac4\pi \sum_{j\ge0}\frac{(-1)^j}{(2j+1)^2}.      \tag{6}
$$
Indeed $2(\cosh u-\cos v)=e^u|1-e^{-u+iv}|^2$, whose logarithm averages to $u$ for $u>0$ by the power series. Next use $\operatorname{arcosh}(2-\cos t)=2\operatorname{arsinh}(|\sin(t/2)|)$. The power series for $\operatorname{arsinh}$ integrated against the odd powers of sine on $[0,\pi/2]$ gives (6) by elementary integration by parts. The integrated absolute terms sum to a finite number.

We also use
$$
                         \log\det D=n\log\tau+o(n).                \tag{7}
$$
For the upper bound apply the pivot estimate to the product $\prod_j p_j$. For the full wired square the eigenvalues are $F(\pi i/(L+1),\pi j/(L+1))$, $1\le i,j\le L$. For the torus take $F(2\pi i/L,2\pi j/L)$, $0\le i,j<L$, omit zero and divide the product by $L^2$ by the matrix-tree theorem. The logarithmic averages converge by Riemann sums, since near zero dyadic annuli of radius $s$ in frequency space contribute at most $C s^2(1+|\log s|)$ down to scale $1/L$, with the omitted zero skipped. Finally deleting $m$ sites in the wired square takes a principal submatrix. The original determinant is at most $4^m$ times the new one by the Schur complement and Hadamard inequality. This proves (7).

The rational checks give $3.209<\tau<3.210$, using (6). From (4)–(5) and the pivot estimate the limsup in (1) is bounded by
$$
 \log\big((1+2w)\theta(3.210)\big)
      \le\log\left((1+2w)\left(1+\frac{2z}{1-z^3}\right)\right)
             <0.00711,\qquad z=\exp(-A/3.210^2).
$$
Here positive squares have successive differences at least three. See **tree_and_theta** in [the certificate](verify.py).

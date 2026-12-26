# Local toppling counts outside the interval

Use the [model and estimates (14)–(15)](README.md). Write $B_h(x)$ for a square of radius $h$ in the maximum norm, centered at a vertex $x$, and $X$ for the initial independent Poisson field. Write $u$ for the number of topplings and $S$ for the stable heights. Set $u=0$ outside a killed host. All constants $c,C$ below are positive and may change between estimates.

* For $r\le r_-$, in any finite killed host in $\mathbb Z^2$ or on the infinite lattice,
$$
                  \Pr\{u(x)\ge m\}\le C e^{-cm} .                   \tag{16}
$$
  The same bound holds on a square torus for the event that the configuration stabilizes and $u(x)\ge m$, uniformly in the torus size.
* For $r\ge r_+$, in a square of side $L$ with boundary loss,
$$
    \Pr\{\min_{x\ {\rm in\ central\ half}} u(x)<c L^2\}
                                              \le C e^{-cL^2}.    \tag{17}
$$

We prove both at the endpoints. Increasing the initial heights can only increase the counts, allowing infinity for nonstabilization. For the torus we use comparison with possible failure up to order $L^2$, and a separate argument for larger counts in §4.

## 1. Killed potentials

On $B_h(x)$ let $G_h(y)$ be the row at $x$ of the inverse killed Laplacian. This is one fourth the expected number of visits to $y$ before exit by simple random walk from $x$. If $\sigma$ is its exit time and $Y$ the walk, then
$$
 u(x)=\mathbb E_x u(Y_\sigma)+\sum_y G_h(y)(X(y)-S(y)),\qquad
 T_h=\sum_yG_h(y)=\tfrac14\mathbb E_x\sigma\asymp h^2 .             \tag{18}
$$
Here expectations in the identity average only the walk. It follows by telescoping the change of $u$ along the walk. It applies also with the walk stopped earlier at a host boundary and the corresponding Green function. The exit-time bounds, including an upper bound $C h^2$ for all starts, follow by stopping squared displacement minus elapsed time.

We record the bound
$$
                 G_h(y)\le C\bigg(1+\log\frac{h+1}{1+|y-x|_\infty}\bigg).       \tag{19}
$$
For details take continuous time with rate four, so the killed heat kernel integrates to $G_h$. The unrestricted kernel at time $t$ is at most $C/(1+t)$ by Fourier inversion of $\exp(-t F)$ with [symbol $F$](class.md) bounded below by a constant times squared frequency in the centered frequency square. Each coordinate has tails at distance $s$ bounded by $C\exp(-cs/\sqrt{1+t})$, by the exponential moment at parameter $1/\sqrt{1+t}$, since $2t(\cosh(1/\sqrt{1+t})-1)$ is bounded. Split time in halves. One displacement must cover at least half the distance, and the other kernel is bounded by $C/(1+t)$. This gives the product of those bounds up to constants. After time $h^2$, bound the first half's survival by $C\exp(-ct/h^2)$ by iterating Markov's inequality at a large multiple of $h^2$. The second half's kernel is at most $C/h^2$. Integrating, splitting also at time $|y-x|_\infty^2$, yields (19).

Consequently $\sum_y G_h(y)^2 e^{cG_h(y)}\le C h^2$ for sufficiently small $c$, by dyadic annuli. For any fixed $\eta>0$ the exponential moment of the centered weighted Poisson sum at small real $\theta$ is at most $\exp(C_r \theta^2 h^2)$ by Taylor expansion of $\exp(\theta G_h(y))$. Hence
$$
    \Pr\left\{\left|\sum_y G_h(y)(X(y)-r)\right|>\eta T_h\right\}
                                               \le C e^{-c h^2}.  \tag{20}
$$

We also need the elementary interior estimate for a discrete harmonic function on $B_h$ with absolute boundary values at most $K$ on the immediate external neighbors. Its differences across an edge in the middle half are bounded by $C K/h$. To see this, treat one boundary face at a time by linearity. Use coordinates $1,\ldots,m-1$ with $m=2h+2$, with the face at normal coordinate $m$. Expand the face data in the sine basis $\sin(\pi k j/m)$, $1\le k<m$, whose coefficients have absolute values at most $2K$ by orthogonality. At normal coordinate $s$ the harmonic extension of that mode is the same sine times
$$
      \frac{\sinh(\alpha_k s)}{\sinh(\alpha_k m)},\qquad
               \cosh(\alpha_k)=2-\cos(\pi k/m).
$$
This solves the harmonic equation and the boundary conditions directly. As $\alpha_k\asymp k/m$, differences of the extended mode on either kind of interior edge are bounded by $C(k/m)e^{-ck}$ in the middle half. Sum over $k$ and the four faces.

One consequence is that $G_h$ can be replaced to arbitrary accuracy in $\ell^1$ on scale $h^2$ by constants on a grid of squares of side $\lfloor\kappa h\rfloor$. Use averages on the whole tiles and set the replacement zero in a leftover boundary strip. First discard tiles meeting the central or boundary regions of width $\gamma h$, of total Green mass at most $C(\gamma+\gamma^2(1+|\log\gamma|))h^2$ by (19) for $\kappa<\gamma/4$. Elsewhere $G_h$ is harmonic off the pole and bounded in a neighborhood of radius $\gamma h/2$ by a constant depending on $\gamma$. The interior estimate gives oscillation at most $C_\gamma\kappa$ per tile. Choose $\gamma$ and then $\kappa$ small and take $h$ sufficiently large.

## 2. Local comparison for the final field

In a square tile $Q$ of side $\lfloor\kappa h\rfloor$ the vector $S|_Q$ lies in the class of $X|_Q$ plus all imports into $Q$. Suppose the toppling counts on the immediate exterior neighbors are at most $h^{10}$. There are at most $(1+h^{10})^{C h}$ possible import profiles since each incoming edge carries its exterior endpoint's count. Apply (14) separately for each fixed profile and take a union bound, without conditioning the inputs on the profile. For each fixed $\kappa>0$ there are only a bounded number of tiles to test inside $B_h(x)$.

If every site of the square has toppled, then on each whole tile $S|_Q$ is recurrent by the last-toppling argument in [§1](README.md). In general, its sum is at most the recurrent mass by (15). Use these two facts at $r_-$ and $r_+$ respectively. Replace $G_h$ by the nonnegative tile averages to accuracy $o_\kappa(1)h^2$ as above. Since $0\le S\le3$, for any fixed $\eta>0$ we obtain, except with probability $C e^{-ch^2}$, the implications
$$
 \begin{aligned}
 r=r_-,\quad \min_{B_h(x)} u\ge1
        &\ \Longrightarrow\ \sum_y G_h(y) S(y)\ge (2.05004-\eta)T_h,\\
 r=r_+  &\ \Longrightarrow\ \sum_y G_h(y) S(y)\le (2.1995+\eta)T_h .
 \end{aligned}                                                      \tag{21}
$$
Both require the square to be in the host, stabilization there as part of the full host stabilization, and $u\le h^{10}$ on the square and its immediate neighbors. With $\eta=10^{-6}$, (20) and (21) bound the sum of $G_h(X-S)$ above by $-c_0h^2$ in the first case and below by $c_0h^2$ in the second for a fixed $c_0>0$.

For (17) take $h=\lfloor L/5\rfloor$. Except with probability $C e^{-cL^2}$ the total input is at most $C L^2$ at $r_+$. On this event $u\le C L^2\log(2L)$ everywhere by (18)–(19) or by stopping on the host boundary inside a larger centered square and dropping $S$. This suffices for (21). Apply (18) at every central site, using nonnegative boundary values and the second sign above. The union over at most $L^2$ sites preserves the exponential estimate.

## 3. Low density in killed hosts

Fix a small constant $a>0$, then another $\epsilon>0$. Suppose $u(x)\ge m$ for large $m$. Find $y$ with $U=u(y)\ge m$, $h=\lfloor a\sqrt U\rfloor$ and
$$
        \max_{B_{h+2}(y)} u\le(1+\epsilon)U,\qquad
                         |y-x|_\infty\le C_{a,\epsilon}\sqrt U.    \tag{22}
$$
Start at $x$ and if the first condition fails, move to a violating site. Counts grow geometrically until the procedure stops in the finite host, giving the distance bound.

For fixed $y,U$, extend the input by independent copies beyond the host. By (20), except on a set of probability $C e^{-cU}$ its $G_h$-weighted mass is at most $C h^2$. If an irregular host has thin missing pieces one may simply enlarge it to a containing square before this argument, by monotonicity. Thus assume a square host. If $B_{\lfloor h/2\rfloor}(y)$ is not contained in it, the walk from $y$ hits the exterior at or before exit from $B_h(y)$ with probability at least $1/4$, by considering the exit face in the direction of a missing side. Applying (18) on the clipped domain and dropping $S$ gives
$$
                       U\le\tfrac34(1+\epsilon)U+C h^2 ,
$$
impossible for small $a$ and $\epsilon\le1/10$.

Now take the harmonic extension $W$ of $u$ from just outside $B_{\lfloor h/2\rfloor}(y)$. It is bounded above by $(1+\epsilon)U$ and $W(y)\ge U-C h^2$ by (18) and the mass bound for the larger square. By the interior estimate, for fixed small $b>0$, $W\ge U/2$ on $B_{\lfloor b h\rfloor}(y)$. Throughout that region $u\ge W-C h^2$ by (18), the uniform exit-time bound and $S\le3$. Thus every site there has toppled if $a$ was chosen small enough. These choices of $a,b$ work uniformly for $\epsilon\le1/10$.

Use $\ell=\lfloor b h\rfloor$ in (20)–(21). The polynomial count condition follows from (22) since $\ell\asymp\sqrt U$. Outside another event of probability $C e^{-cU}$, (18) implies
$$
                          U\le(1+\epsilon)U-c_0\ell^2 .
$$
Choose $\epsilon$ sufficiently small after $a,b$ to make this impossible. There are $O_{a,\epsilon}(U)$ candidate centers at each integer $U$. Summing the probabilities over $U\ge m$ proves (16). Exhaustion proves the same estimate in infinite volume.

## 4. Low density on a torus

Write $N=L^2$. For a stabilized torus $\min u=0$ by least action, since subtracting one everywhere leaves final heights unchanged. For the rate-four walk on the torus use the kernel
$$
 H(z)=C_*+\int_0^\infty \left(p_t(0,z)-1/N\right)dt .
$$
For an absolute $C_*$ large enough, uniformly in $L$,
$$
 0\le H(z)\le C\bigg(1+\log\frac{L}{1+|z|_\infty}\bigg),
                   \qquad\sum_z H(z)= C_*N,                       \tag{23}
$$
where distance is periodic. Indeed for $t\le L^2$ periodize the unrestricted bound from §1. The sum over all images has the same bound up to constants, since images at index distance $j\ge2$ are at distance at least $jL/2$, and the nearest image gives a lower bound on every distance. For $t\ge L^2$ Fourier expansion, omitting the constant, bounds the absolute difference by
$$
  N^{-1}\sum_{k\in\mathbb Z^2\setminus\{0\}}
         e^{-ct |k|^2/L^2}\le C N^{-1}e^{-c' t/L^2}.
$$
Integrate as for (19), using just $-1/N$ for the early lower bound.

Convolution gives $u-\bar u=H*(X-S)$ by the heat equation and conservation, where $\bar u$ is the spatial average. Testing at a minimum gives $\bar u\le3C_*N$. Deterministically $\sum X=\sum S\le3N$ when stable, so $\max u\le C N\log(2L)$. For any $r\le r_-$ and small fixed $\theta>0$, (23) and the annulus sum as in §1 give $\mathbb E\exp(\theta(H*X)(x))\le\exp(C N)$. This proves (16) on the stabilization event whenever $m\ge C_1N$ for a sufficiently large constant $C_1$.

It remains to consider $m\le C_1N$ at $r_-$. For lower $r$ the probability of nonstabilization at $r_-$ under monotone coupling costs only $Ce^{-cN}$ by [§2](README.md). If $\max u\ge N$, take an actual maximum $y$ and use $h=\lfloor aL\rfloor$ with small $a$, so the square and its neighbors embed. Repeat the harmonic extension step of §3 with $U=\max u\ge N$ and $h^2\le a^2U$. The count condition for (21) at radius $\ell=\lfloor b h\rfloor$ now follows from the deterministic bound $C N\log(2L)$. Hence $U\le U-c_0\ell^2$ except on an event of probability $Ce^{-cN}$ for each center, and summation over the $N$ possible centers suffices. If $\max u<N$, the search (22) always uses embedded squares, and §3 applies with periodic distances, without any host boundary. This completes the proof.

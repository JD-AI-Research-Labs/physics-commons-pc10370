# A one-square test and a necessary interval for a discrepancy

Use the notation of the [two thresholds](README.md) and [toppling estimates](activity.md). Throughout this note $0\le r\le 3$ and $Q_n(x)=x+([-n,n]^2\cap\mathbb Z^2)$, with the square centered at $x$. Take the wired square $Q_n(0)$ with input $X$ of independent Poisson variables of mean $r$. Write $\sigma(X)$ for its **vector** of recurrent heights, off the sink, in the class of $X$. Set
$$
     W_n=D_n^{-1}(X-\sigma(X)),\qquad
     b_n(r)=\frac{\mathbb E_r W_n(0)}{T_n}
       =r-\frac{\sum_z G_n(z)\mathbb E_r \sigma(X)(z)}{T_n}.         \tag{24}
$$
Here $D_n$ is the reduced Laplacian, $G_n$ its inverse row at zero as in (18), and $T_n=\sum G_n\asymp n^2$. The field $W_n$ is integer-valued by the definition of the class. Negative values are allowed. Its exterior values are zero.

**Criterion.** If $\liminf_n b_n(r)<0$, both the infinite threshold and the liminf of the torus thresholds are at least $r$. If $\limsup_n b_n(r)>0$, both the infinite threshold and the limsup of the torus thresholds are at most $r$. In fact, a strict negative sign on a subsequence gives the exponential stabilization bounds at all lower means, and a strict positive sign bounded away from zero gives the exponential failure bounds at all higher means in this range. Here and below a strict sign on a subsequence means bounded away from zero.

Consequently, a failure of the identity asked for in PC-10370 requires a nonempty open interval of means on which $b_n(r)\to0$. More precisely, between the smallest and largest of
$$
   \zeta_c(\mathbb Z^2),\quad
   \liminf_L\mathbb E M_L/L^2,\quad \limsup_L\mathbb E M_L/L^2,
$$
the mean Green-weighted recurrent density in (24) must converge to the **input density**, locally uniformly in $r$. The local uniform error is $O((\log n)/n)$ and the entire signed field and ordinary toppling counts are then at most of order $n\log n$ in absolute value with high probability throughout the square, as shown in §5. Thus it suffices to exclude a whole interval of vanishing mean drift. Neither existence of a drift limit at every $r$ nor control of arbitrary boundary inputs is part of this sufficient condition. We have not excluded such an interval.

## 1. Comparison and a variance integral

Call heights allowed on a finite set if every nonempty subset has a vertex with height at least its degree within that subset. We use the sandpile comparison by touching a function from one side, related to [Bou-Rabee, §3](https://arxiv.org/pdf/1909.07849#page=7). Here are all the details needed. If $X-D f$ is allowed and $X-D g$ is at most three on a square, with $f,g$ integer, then
$$
             f-g\le\max_{\partial Q}(f-g)\quad\text{in }Q          \tag{25}
$$
using immediate external boundary values in the Laplacian. Otherwise take the set of interior maxima of the difference. At each such point $D(f-g)$ is at least the number of neighbors outside this set, contradicting allowedness. This proves uniqueness of the solution with recurrent terminal vector and fixed boundary values. It also shows that $W_n$ is the smallest integer function with zero boundary values and $X-D_n W_n\le3$. In particular $W_n$ is monotone in $X$.

One extra grain at any $i$ increases $W_n(0)$ by at most $2n+1$. Indeed add $2n+1-|z_1-i_1|$ to $W_n(z)$ on $Q_n$ and keep the boundary zero. This nonnegative tent on the square has $D_n$ at least $\mathbf1_{\{i\}}$, as even its natural continuation to the immediate boundary is nonnegative. Apply (25). We obtain
$$
            \int_0^3\operatorname{Var}_r(W_n(0)/n^2)\,dr\le C/n .  \tag{26}
$$
To verify this put $F=W_n(0)$, $\Delta_i F(X)=F(X+\mathbf1_i)-F(X)$. Differentiation of Poisson probabilities gives $(d/dr)\mathbb E_r F=\sum_i\mathbb E_r\Delta_i F$. The differences are bounded and $F$ has at most linear growth at fixed $n$. The product Poisson variance bound gives
$$
      \operatorname{Var}_r F\le r\sum_i\mathbb E_r (\Delta_i F)^2
                  \le r(2n+1)\frac d{dr}\mathbb E_r F .
$$
For the first inequality replace each Poisson variable by a sum of $k$ Bernoulli variables of parameter $r/k$. Tensorize variance by conditioning on independent bits, giving a factor $(r/k)(1-r/k)$ per squared change. Send $k$ to infinity, using bounded differences and bounded fourth moments at fixed $n$. Finally $|\mathbb E_r F|\le3 T_n$ by (24). Integration proves (26).

## 2. A test at just one size

Choose any $0<\delta\le1$ and **one** $n\ge8/\delta$. The two tests and their respective anomalous events are
$$
 \begin{array}{ll}
  \text{low}&\Pr_r\{W_n(0)\ge-\delta n^2\}\le 2^{-100}\delta^4,\\
  \text{high}&\Pr_r\{W_n(0)\le \delta n^2\}\le 2^{-100}\delta^4.
 \end{array}                                                       \tag{27}
$$
If the low test holds, then for every sufficiently large $L$
$$
                \Pr_r\{W_L(0)\ge-c L^2\}\le C e^{-cL^2} .          \tag{28}
$$
If the high test holds, the analogous bound is
$$
                \Pr_r\{W_L(0)\le c L^2\}\le C e^{-cL^2} .           \tag{29}
$$
Constants may depend on the chosen test. Each test is defined in one finite box. The tails of the finitely many input counts outside any fixed truncation can be charged in full for an upper bound.

### Controlling large input counts

Write $Q=Q_L(0)$, $m=L+1$, $A=\delta/64$. To avoid a squared Poisson variable in an exponential deviation estimate, first topple legally wherever the count exceeds a fixed large integer $H$. This terminates by finite-domain stabilization. Let $v$ be these counts, $Y=X-D_L v$ the resulting input, and $F$ the fired set. Then
$$
    W_L(X)=v+W_L(Y),\quad
    v(0)\le\sum_z G_L(z) X(z)\mathbf1_{\{X(z)>H-3\}},\quad
    |F|\le\frac4H\sum_z X(z)\mathbf1_{\{X(z)>H/2\}} .              \tag{30}
$$
The first identity is class invariance. On $F$ a last toppling leaves at least $H-3$ and off $F$ we have $Y\ge X$. Also $X(F)\ge Y(F)\ge(H-3)|F|$ since no grains entered $F$. This gives the two bounds for $H\ge12$.

Choose $H$ large depending on $n,\delta$. Except with probability $C e^{-cL^2}$ we have
$$
    v(0)<A m^2/8,\qquad
    5(2n+1)^2(H+4)^2|F|<\frac{A^2}{256}|Q|.                       \tag{31}
$$
Indeed the Poisson tail means tend to zero faster than any power of $H$. Apply ordinary exponential concentration to the second sum. For the first, with $Z=X\mathbf1_{\{X>H-3\}}$ at a single site, $\log\mathbb E e^{tZ}\le t\mathbb E Z+C t^2 e^t$ for all $t\ge0$. This follows by Taylor expansion and $Z\le X$ for $t\le1$, and the ordinary Poisson formula for $t>1$. Use $t=\theta G_L(z)$ and $\sum_z G_L(z)^2 e^{\theta G_L(z)}\le C L^2$ for small $\theta>0$ as in (19)–(20). This proves (31).

### Counting contacts

Set $w=W_L(Y)$ for the low test and $w=-W_L(Y)$ for the high test, with boundary zero. In either case it suffices to exclude $w(0)\ge-A m^2/4$, by (30)–(31). Every slope $\xi$ in the square $[-A m/8,A m/8]^2$ then gives an interior maximum of
$$
                       w(z)-A|z|_2^2-\xi\cdot z ,
$$
since the boundary values of this expression are at most $-3A m^2/4$. Call the possible maximizers contacts. At one contact $x$ the slopes lie in a rectangle, by comparison with the four neighbors. Its side length for coordinate $j$ is
$$
   2w(x)-w(x+e_j)-w(x-e_j)+2A .
$$
The sum of the two lengths is $D_L w(x)+4A\le Y(x)+4$ since $D_L W_L(Y)=Y-\sigma(Y)$. Thus the total slope area forces
$$
              \sum_{x\ {\rm contact}}(Y(x)+4)^2
                  \ge A^2m^2/16 \ge A^2 |Q|/64.                  \tag{32}
$$

For a contact whose translated $Q_n(x)$ lies in $Q$, subtract the supporting affine function rounded to integer slope. More precisely round $2Ax+\xi$ in each coordinate to a nearest integer, obtaining $p$. On the outer boundary of $Q_n(x)$ we have
$$
          w(z)-w(x)-p\cdot(z-x)
              \le 2A(n+1)^2+(n+1)\le\delta n^2.
$$
The affine term has zero Laplacian there in the sense required for the interior comparison. In the low case, apply (25) to $W_L(Y)$ minus its value at $x$ and this affine term, and the zero-boundary recurrent solution in the small square. Restrictions of recurrent vectors are allowed. The small-square value at $x$ must be at least $-\delta n^2$. In the high case use (25) with the small-square solution first and $W_L(Y)$ minus its value at $x$ **plus** the affine term second. The small-square value must be at most $\delta n^2$. Thus each such contact is anomalous in the sense of (27) evaluated on $Y$.

Contacts whose squares are not contained in $Q$ contribute at most $O(n L)(H+4)^2$ to (32), less than $A^2|Q|/256$ for large $L$. Squares meeting any site where $X$ and $Y$ differ have centers numbering at most $5(2n+1)^2|F|$, so contribute less than $A^2|Q|/256$ by (31). The remaining contribution is bounded by the sum over interior square centers of
$$
   (X(x)+4)^2\mathbf1_{\{X(x)\le H\}}
                       \mathbf1_{\{\text{anomaly for }X\text{ in }Q_n(x)\}} .
$$
Its mean per center is at most $2^{10}\cdot 2^{-50}\delta^2$ by Cauchy–Schwarz, (27) and $\mathbb E_r(X+4)^4\le 2^{20}$ for $r\le3$. These variables are bounded for fixed $H$, and independent within each residue class modulo $2n+1$ in both coordinates. By exponential concentration in each class this sum is at most $A^2|Q|/256$ except with probability $Ce^{-cL^2}$. This contradicts (32) and proves (28)–(29).

## 3. Consequences for stabilization

Under the high test, ordinary stabilization in $Q_L$ has counts at least $W_L$ by (25). This gives a quadratic lower bound at the center except with probability $Ce^{-cL^2}$. Applying it to embedded squares proves (17) throughout the central half of a killed box. It also proves nonstabilization on the torus of side $L$ except with probability $Ce^{-cL^2}$, by testing embedded squares of radius $\lfloor L/4\rfloor$ at every vertex. Stabilization on the torus requires a zero count somewhere. On the infinite lattice the increasing counts diverge almost surely.

Under the low test, a nonstabilizable torus admits a legal sequence firing every vertex at least once. Indeed one can continue forever, and unbounded firings at any site force unbounded firings at every neighbor by bounded total mass. Stop after every vertex has fired. The heights left are allowed on every embedded square by the last-toppling argument, even though they may be unstable. At a maximum $x$ of the firing counts $u$ take the square of radius $\lfloor L/4\rfloor$ about $x$. Apply (25) to $u-u(x)$ and the zero-boundary recurrent solution. The latter is nonnegative at $x$. By (28) and a union bound this has probability at most $C e^{-cL^2}$.

For the low test we also obtain (16) and hence stabilization almost surely on the lattice. Use [the peak argument in §§3–4 of the activity estimates](activity.md). Through the construction of a peak (22) with $u(y)=U$ and of a whole toppled square about it of radius $\ell\asymp\sqrt U$, the argument uses only (18)–(20), nonnegativity and $S\le3$. In the square apply (25) to $u$ and the local recurrent solution. By (28), except with probability $Ce^{-cU}$ for fixed $y,U$, this gives
$$
                   U\le (1+\epsilon)U-c\ell^2 .
$$
The constant $c$ comes from (28). Choose $\epsilon$ small as in that proof. The summation and exhaustion are unchanged. Likewise on the torus at a global maximum above $L^2$ use $\ell\asymp L$ and (28) directly, and for the remaining very large tail use the Green estimate (23). All statements here are at the tested mean with independent Poisson inputs.

## 4. From one-sided means to the criterion

Suppose $\liminf_n b_n(r)<0$ and fix $r'<r$. Along a subsequence $\mathbb E W_n(0)/n^2\le-2\delta$ at $r$ for some $0<\delta\le1$. This inequality persists on $[r',r]$ by monotonicity. By (26) at some mean in this interval the variance of $W_n(0)/n^2$ is at most $C/(n(r-r'))$. For sufficiently large $n$ on the subsequence Chebyshev gives the low test (27) there and thus at $r'$. The same argument for a positive limsup proves the high test at any $r'>r$ in range.

The preceding section and [the Poisson comparison in §2](README.md) give the bounds on both threshold notions. At $r=0,3$ the respective trivial threshold bounds cover a missing one-sided interval. Finally, at any $r$ strictly between the extreme thresholds, a negative liminf or a positive limsup contradicts those bounds. The resulting convergence to zero is locally uniform by monotonicity in $r$ and comparison at the endpoints of compact subintervals.

## 5. Quantitative obstruction to a discrepancy

Let $I$ be the open interval between the extreme thresholds in §4 and suppose $I$ is nonempty. Both tests (27) must fail at every $r\in I$, even if the point of observation $0$ in the small square is replaced by **any fixed $x\in Q_n(0)$**. Indeed in §2 translate the small square so that $x$ lands on the contact. The boundary displacement in maximum norm is now at most $2n+2$, and the error bound becomes
$$
             2A(2n+2)^2+(2n+2)\le\delta n^2
$$
for $n\ge8/\delta$. The strip of discarded contacts has width at most $2n+2$. The counts of possible centers affected by a changed site and the independence within residue classes are unchanged. The conclusions (28)–(29) still refer to the center of the large square. A successful test would therefore contradict the choice of $I$.

Here is a useful tilt inequality, with $F=W_n(x)$ for any such $x$ and $B=2n+1$.
$$
            \log\mathbb E_r e^{tF}\le t\,\mathbb E_{r\exp(Bt)}F
                         \qquad(t\in\mathbb R).                     \tag{33}
$$
In fact, for $t>0$ the measure tilted by $e^{tF}$ relative to the original Poisson law has a decreasing density with respect to the product Poisson law of mean $r\exp(Bt)$. This density is proportional to $\exp(t(F-B\sum X))$ and the tent argument of §1 bounds all increments by $B$. Therefore the expectation of the increasing $F$ under the tilt is at most that under the new product law, by nonpositive covariance between increasing and decreasing functions of independent coordinates. This covariance sign follows by conditioning one coordinate at a time and using independent copies in one dimension. For $t<0$ the comparison reverses. Integrate the derivative of the log moment from zero to $t$, using monotonicity of the shifted expectation. Exponential moments are finite by the bounded increments. This proves (33).

On any compact subinterval $J\subset I$ choose $a>0$ so that $r e^{\pm 2a}\in I$ for every $r\in J$. Test at $\delta=8/n$ for $n\ge8$. Failure of the high test at $r e^a$ gives
$$
   \Pr_{r e^a}(F\le8n)>2^{-100}(8/n)^4 .
$$
By (33) at $t=-a/B$ the same probability is at most $\exp((a/B)(8n-\mathbb E_r F))$. Failure of the low test at $r e^{-a}$ gives the other sign. Thus uniformly in $x$ and $r\in J$,
$$
                     |\mathbb E_r W_n(x)|\le C_J n\log n .          \tag{34}
$$
Apply (34) also on the enlarged compact interval of means between $r e^{-a}$ and $r e^a$ for $r\in J$. Exponential Markov with $t=\pm a/B$ in (33) and a union bound over $x$ now give for every $K>0$
$$
    \Pr_r\{\|W_n\|_\infty+\|u_n\|_\infty>C_{J,K}\, n\log n\}
                              \le n^{-K},                          \tag{35}
$$
where $u_n$ denotes ordinary stabilization with boundary loss. Indeed $W_n+\|W_n\|_\infty$ in the square, with zero boundary, is a nonnegative stabilizing upper bound for $u_n$ by least action.

There is also a volume-exponential form at fixed quadratic scale. For any $\epsilon>0$,
$$
    \Pr_r\{\|W_L\|_\infty+\|u_L\|_\infty>\epsilon L^2\}
                       \le C_{J,\epsilon}e^{-c_{J,\epsilon}L^2}.    \tag{36}
$$
It suffices to rule out a maximum of $W_L$ or $-W_L$ above $\epsilon L^2/3$. Use (30) with $H$ large enough that $\|v\|_\infty\le\epsilon L^2/12$ outside an exceptional event as in (36). The proof of (31) works simultaneously at all sites by dominating the inverse row there by that of a centered square of radius $2L+2$, extending inputs independently, and taking a union bound.

Thus a maximum of $w=W_L(Y)$ or $w=-W_L(Y)$ above $\epsilon L^2/4$ would remain. Repeat (32) with $w(z)+A|z|^2-\xi\cdot z$ and $A=\delta/64$ for a fixed sufficiently small $\delta>0$ depending on $\epsilon$. All the same slopes have interior maxima, since the boundary values are at most $(2+1/4)A(L+1)^2$ while at a maximizer of $w$ the value exceeds $\epsilon L^2/4-A(L+1)^2/4$. The sum of the rectangle side lengths is now $D_L w-4A$, still bounded above by $Y+4$. Rounding the slope $\xi-2Ax$ at a contact gives the boundary error
$$
                  -A(n+1)^2+(n+1)\le-A n^2/2
$$
for a sufficiently large fixed small-square radius $n$. Thus in an unchanged square about a contact the local recurrent value for $X$ is at least $A n^2/2$ for the positive maximum case, or at most $-A n^2/2$ for the negative one. By (35), choose $n$ so that either event has probability at most $2^{-100}\delta^4$, uniformly on $J$. Then choose $H$ as in (31) with the additional maximum requirement on $v$. The same three contribution bounds following (32) give (36). The implications (34)–(36) are conditional on being in the possible discrepancy interval, and make no claim at an endpoint.

## 6. An avalanche test for the possible interval

Write $J=[a,b]\subset I$ and $N=|Q_n|=(2n+1)^2$. Sample $X$ at mean $r$, start at the recurrent representative $\sigma(X)$ and add **one** grain at an independent uniform vertex of $Q_n$. Let $A_n(r)$ be the expected total number of topplings and $J_n(r)$ the expected number of grains lost at the boundary, with expectations also over $X$. Then
$$
     \int_a^b A_n(r)\,dr\le C_J n\log n,\qquad
     \int_a^b J_n(r)\,dr\le C_J\sqrt{\frac{\log n}{n}} .
                                                                    \tag{37}
$$
Under the uniform law on recurrent representatives the corresponding single-addition means are of order $n^2$ and exactly one, respectively. Indeed addition acts as translation on the classes and preserves that law. Conservation gives mean loss one and mean counts by applying the inverse Laplacian to the uniform insertion vector. The exit-time bounds in (18), applied also in embedded central squares, give the order of the total.

For (37), at a source $i$ the toppling vector is $\Delta_i W_n$ in the notation of §1, since stabilization of a recurrent configuration after addition is again recurrent. To see the latter, in a subset containing toppled vertices, use the earliest last toppling among them if all vertices in the subset toppled. Otherwise use allowedness among the untoppled vertices in the subset and count the additional grains from each toppled neighbor. The new class identifies the terminal vector. Thus by Poisson differentiation
$$
      N A_n(r)=\frac{d}{dr}\sum_x\mathbb E_r W_n(x),\qquad
      N J_n(r)=\frac{d}{dr}\sum_x\mathbb E_r (D_n W_n)(x).
$$
Integrate and use (34) for the first bound. For the second, put $m(x)=\mathbb E_b W_n(x)-\mathbb E_a W_n(x)$. We have $\|m\|_\infty\le C_J n\log n$ and $\|D_n m\|_\infty\le6$ by the definition of $W_n$. Use a cutoff equal to one except within distance $h=\lceil\sqrt{n\log n}\rceil$ of the boundary, equal to zero at the boundary, and with second differences bounded by $C/h^2$. For instance take the product of the four face factors $\psi(d/h)$ where $d$ is the distance to the external face and $\psi$ is a fixed smooth function equal to zero on $(-\infty,0]$ and one on $[1,\infty)$. The discrepancy between the total and cutoff-weighted sum of $D_n m$ is $O(nh)$. Move $D_n$ to the cutoff by symmetry. Its absolute sum is $O(n/h)$, proving (37).

In particular for almost every $r\in I$ along $n=2^k$ the bounds $A_n(r)=O_r(n(\log n)^3)$ and $J_n(r)=O_r(n^{-1/2}(\log n)^{5/2})$ hold, by summability of the exceptional measures from (37) and a countable compact exhaustion. The mean bounds in (37) concern integration over densities. We do not infer them pointwise for every $r$ from this calculation.

## 7. Both outcomes on the torus

There is a pointwise consequence throughout each compact $J\subset I$. If $p_L(r)$ denotes the **failure** probability under independent Poisson inputs on the square torus of side $L$, then
$$
    \min\{p_L(r),1-p_L(r)\}
                \ge \exp\big(-C_J L^{3/2}\sqrt{\log L}\big)
                         \quad(r\in J,\ L\text{ sufficiently large}).          \tag{38}
$$
Thus neither outcome can have a volume-exponential upper bound, whichever threshold is larger.

First consider a wired square $Q_n$. With probability at least $1/2$, for all large $n$ and uniformly in $r\in J$, both $W_n$ and the ordinary counts $u_n$ have absolute values at most
$$
                K=C_J\sqrt{n\log n}
$$
on the sites immediately inside its four sides. Here is a proof. By (35) both suprema on the full square are at most $C_J n\log n$ with probability tending to one. Put $h=\lceil\sqrt{n\log n}\rceil$. At any of the indicated vertices $x$ use (18) for the walk stopped on leaving $Q_h(x)\cap Q_n$. Its expected lifetime is $O(h)$ by stopping the lazy normal coordinate on exiting a one-dimensional interval, starting one step from its endpoint. The chance of reaching the exterior of $Q_h(x)$ before killing is $O(1/h)$ by stopping squared displacement minus elapsed time. The boundary contribution is thus at most $C_J n\log n/h$. The inverse row has sum $O(h)$ and entries bounded by an absolute constant, since expected visits to $x$ are at most four by the chance of immediate exit on each visit, and the Green function is symmetric. Because both Laplacians are bounded in absolute value by $X+3$, the potential term is bounded by $C h$ except with probability $C e^{-c h}$ by the Poisson exponential moment at bounded weights of total $O(h)$. A union bound over the boundary proves the claim.

Embed an odd square $Q_n$ in the torus, with the other $B=L-2n-1$ coordinates along each axis making a band. Choose $B$ of order $\sqrt{L\log L}$, adjusting parity and the constant so that $B>4K+10$ and $n\asymp L$. The exterior of the square is the union of the two bands. For a coordinate in a band let $d\in\{1,\ldots,B\}$ be its index from one end. Work on the event of the preceding boundary estimate.

* With the exterior empty, set $m=\lceil K\rceil+1$ and use the proposed counts $u_n+m^2$ in $Q_n$. Outside take
$$
      v=\big(m+1-\max_j \min(d_j,B+1-d_j)\big)_+^2 ,
$$
  where the maximum uses coordinates in their bands. The immediate exterior has value $m^2$, so the square's new terminal heights are unchanged. Outside, $D v\ge-2$. Indeed at a point use the minimizing one-coordinate profile of the squared positive parts. Neighbors have at most its continued values. At a first row next to the square, the continuation into the square is $(m+1)^2$, at least the prescribed count there. The second differences of the profile in the band are at most two, including where it becomes zero. This supplies a nonnegative integer stabilizing bound on the torus.
* If every exterior input is at least five, assume for contradiction that there are stabilizing counts $u$, and put $a_0=\min_{\rm exterior}u$. By (25) we have $u-a_0\ge W_n$ in $Q_n$, so just inside the boundary $u-a_0\ge-K$. On each entire band $D u\ge2$ by stability. Compare with the function $d(B+1-d)-K$, whose Laplacian is two in the band and which equals $-K$ on the two external rows at $d=0,B+1$. The other coordinate is periodic. On those rows $u-a_0\ge-K$ by the inner bound or by being exterior to $Q_n$. The minimum principle gives $u-a_0\ge B-K>0$ throughout the band. Together the bands contradict the exterior minimum.

The forced exterior conditions are independent of the inner square and each costs at most an exponential in $O(L B)$ in reciprocal probability, since $J$ is compact inside $(0,3)$. This proves (38).

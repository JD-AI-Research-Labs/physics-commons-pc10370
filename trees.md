# Two large-deviation estimates for recurrent heights

Use the graphs, $n,D,U,\tau$ of [the class estimate](class.md). For a class let $R$ be the sum of its recurrent heights **off the sink**. We show
$$
 \begin{split}
 \limsup n^{-1}\log U(R\le 2.05004 n)&<-0.00714,\\
 \limsup n^{-1}\log U(R\ge 2.1995 n)&<-0.00715.
 \end{split}                                                       \tag{8}
$$
Under $U$ the recurrent configuration is uniform. Our starting identity is the theorem of Merino López in [Levine and Peres, Theorem 6](https://lionellevine.github.io/looping.pdf#page=10). Write $b=|E|-\deg(s)$ for the number of edges not meeting the sink $s$, and let $\mathcal R$ be the recurrent vectors. Then
$$
 \sum_{\sigma\in\mathcal R} y^{|\sigma|}
     =y^b T_G(1,y)
     =y^b\sum_{H\ {\rm connected\ spanning}}(y-1)^{|E(H)|-n}.      \tag{9}
$$
Here parallel edges are distinguished. In (8) we have $b=2n+o(n)$ since the sink degree is $o(n)$.

Fix any total edge order. For a spanning tree $\mathcal T$ let $A(\mathcal T)$ count edges outside the tree whose endpoints are joined in it by edges all **larger** than that edge. The final sum in (9) is $\sum_\mathcal T y^{A(\mathcal T)}$. Indeed choose the tree of $H$ greedily from largest to smallest. All extra edges must be among those counted by $A$, and any subset of them can be used without changing that tree. Thus $R$ has the law of $b+A$ for a uniform spanning tree.

## 1. Local tree probabilities

Orient edges arbitrarily and let $B$ be the incidence matrix with sink column deleted and an edge per row. Then $B^\top B=D$. For any edge set $S$, the probability of inclusion in the uniform tree is the principal minor on $S$ of the projection
$$
                            K=B D^{-1}B^\top.
$$
This follows by expanding $\det(B^\top(I+Z)B)/\det D$ for diagonal $Z$ by Cauchy–Binet and also as $\det(I+ZK)$, comparing square-free coefficients. Consequently the tree has negative association by [Lyons, Theorem 6.5](https://arxiv.org/pdf/math/0204325#page=20). In particular nonnegative decreasing functions of disjoint edge sets have product expectation at most the product of their expectations, by induction.

For oriented edges $e=(u,v),f=(x,y)$ the entry is
$$
             K(e,f)=\tfrac12\big(R(u,y)+R(v,x)-R(u,x)-R(v,y)\big), \tag{10}
$$
where in this section $R(i,j)$ for two vertices means their effective resistance at unit conductances, by polarization of the inverse Laplacian. In any fixed patch with growing distance from the sink and cuts, these resistances converge to the translation-invariant lattice values
$$
                 r(i,j)=\int\frac{2(1-\cos(it_1+jt_2))}{F(t)}
                                                            d\omega(t) \tag{11}
$$
at displacement $(i,j)$, with $F,d\omega$ as in (6).

To justify this limit, resistance between two points is the supremum of squared potential difference divided by the sum of squared edge differences. Compactly supported potentials in the patch give a lower bound. Restricting to large free boxes gives an upper bound, since this drops energy. The latter suprema decrease to the supremum over finite-energy lattice functions. Indeed fix values zero and one at the two points, minimize energy, and extract a diagonal limit using the bounds in $[0,1]$ by clipping. The energies stay bounded by using a single-site trial function. Compactly supported trials suffice also on the lattice. Clip to $[0,1]$ and multiply by a cutoff equal to one up to radius $l$, zero beyond $l^2$, and affine in log radius between them. The cutoff energy is $O(1/\log l)$ by summing $O((s\log l)^{-2})$ per edge at radius $s$. This approximates the original gradient in energy norm. For compact trials the Fourier isometry and Cauchy–Schwarz give (11) as an upper bound. Approximate the optimizing Fourier function with denominator $F+\epsilon$ and numerator the transform of the point-mass difference by trigonometric polynomials, then send $\epsilon$ to zero. The integral is finite by cancellation at zero. This proves (11), with convergence uniform over all patches admitting the same growing box.

For the finite checks one needs only displacements in $[-3,3]^2$. The values obey the reflection and coordinate symmetries, $r(0,0)=0$, $r(1,0)=1/2$, and the discrete harmonic equation off zero. These follow from (11). The diagonal values are
$$
               r(j,j)=\frac{2}{\pi}\sum_{l=1}^j(2l-1)^{-1}
                    \quad(j\ge1).
$$
Indeed substitute $t_1=s+v$, $t_2=s-v$, which preserves normalized torus averages. The average over $v$ of $(1-\cos s\cos v)^{-1}$ is $1/|\sin s|$ by the tangent half-angle substitution. This gives
$r(j,j)=(2\pi)^{-1}\int_0^\pi(1-\cos(2js))/\sin s\,ds$.
Take consecutive differences. To extend off the diagonal first use harmonicity at $(j,j)$ and symmetry for $r(j+1,j)$. Then use harmonicity at $(n-1,m)$ to compute $r(n,m)$ for $n>m+1$ from earlier values.

## 2. A lower bound on tree activity

Order horizontal edges before vertical edges. Within the horizontal edges use increasing height, breaking ties by increasing horizontal coordinate of the left endpoint. Complete the order arbitrarily at cuts and sink edges while keeping this order in the interior.

Use a square patch of three by three cells, with vertices $\{0,1,2,3\}^2$. Its test edges have left endpoints $(i,j)$ with $0\le i,j\le2$, and are horizontal. For each of these nine edges count one success if its endpoints are connected by tree edges in the patch that are larger in the above order, with **all horizontal edges on the bottom row omitted**. In a tree this already implies absence of the test edge. Let $J$ count the successes. It is an increasing function of the indicated tree edges, by taking connectivity as the definition on general edge sets. For $z=0.58$ let $M$ be the limiting $\mathbb E z^J$ in an interior patch. The certificate gives
$$
               \frac{9\cdot 0.05004\log z-\log M}{12}>0.00714.    \tag{12}
$$

For details of the computation expand $\prod_e(1+(z-1)\mathbf1_{\{\text{success at }e\}})$. Each indicator equals the sum over allowed simple paths of the indicator of their inclusion, since a tree has at most one such path. The expansion keeps the union of the chosen paths, discards cycles and combines identical edge sets. The limiting expectation is obtained by multiplying each coefficient by its determinant from (10)–(11). This gives 1865 stored forest supports and $M<0.717991$. See **activities** in [verify.py](verify.py). The error bound there also verifies (12).

For each shift $l=0,1,2,3$, use patches whose lower left corners have coordinates $(4i+l,3j)$ for integers $i,j$, keeping those a growing distance from all cuts, walls and deletions. The distance may grow sufficiently slowly that each shift retains $n/12+o(n)$ patches, since a fixed-width exclusion costs $o(n)$ for every fixed width. Within one shift the functions $J$ have disjoint edge supports. In particular vertically adjacent patches share no used horizontal edge because the upper patch omits its bottom row. Write $J_l$ for the sum in this shift. Each horizontal test edge is considered at most three times in all, so $\sum_l J_l\le 3 A$. Since $0<z<1$, Hölder and negative association give
$$
          \mathbb E z^{3A/4}
            \le\prod_l(\mathbb E z^{J_l})^{1/4}
            \le\exp\{(n/12)\log M+o(n)\}.
$$
Markov's inequality at $A\le 0.05004 n+o(n)$ now proves the first line of (8).

## 3. The upper tail by wired strips

A stable vector is recurrent if on every nonempty subset of nonsink vertices there is a vertex whose height is at least its degree **within that subset**. This is the burning test, equivalently successively removing vertices meeting the inequality, as in [Levine, Definition 1 and §2](https://arxiv.org/pdf/1402.3283). In particular restriction of a recurrent configuration to any subregion is recurrent with the missing neighbors wired. We bound the generating function from above by ignoring consistency between strips.

Use $y=8/5$. For a wired rectangle of width $w=6$ and length $l$ let $Z_l=\sum_{\sigma\in\mathcal R} y^{|\sigma|}$. In (9) we have $b=(2w-1)l-w$. A row transfer gives
$$
 \limsup_{l\to\infty}\frac{\log Z_l}{wl}
       \le P,\qquad
              2.1995\log y+\log(3.209)-P>0.00715 .               \tag{13}
$$

Here is the transfer, with exact finite inequalities in **upper_tail** in [verify.py](verify.py). Keep the connectivity partition of the current frontier of $w$ vertices and the sink. Label the sink component zero and other components by first appearance. Start with all slots zero representing the missing bottom neighbors. Insert a row left to right, replacing slot $j$ by the new vertex. At insertion consider its bonds to the old slot and to the preceding vertex in the new row, using a sink bond at the left wall. Also include its sink bond at the right wall if applicable. These bonds are distinct even for equal component labels. For each subset of $k$ included bonds merge their components and the new vertex, giving weight $(y-1)^{k-1}$. Reject a choice if the old slot is the last frontier representative of a nonsink component and that component is not joined to the new vertex. Such a component would remain disconnected forever. At completion the only remaining bonds are to the top sink, contributing a bounded factor at most $y^w$ after summing, even if the final connectivity condition is relaxed. Thus the product of the vertex weights accounts for the exponent $|E(H)|-wl$ in (9).

Let $B$ now denote the nonnegative operator advancing a vector of weights by one row. The code multiplies each vertex transfer by $75$, giving integer weights $125,75,45,27$ for $k=0,1,2,3$. From the starting vector iterate 22 rows to obtain a vector $v$. Check that the next support is identical and let $c$ be the largest coordinate ratio there, dividing out $75^w$ for the extra row and rounding upwards. Thus $Bv\le c v$ and all subsequent rows are bounded by iteration. The number of occupied states is 429. Use
$$
                 P=(\log c)/w+(2-1/w)\log y
$$
in (13). Only the upper bound is needed, with no eigenvalue approximation.

For each fixed $l$ tile the bulk with these rectangles, discarding those crossing a wall, cut or deleted point. There are $o(n)$ remaining sites with generating sum bounded by $1+y+y^2+y^3$ per site. The restriction property gives normalized log generating sum at most $\log Z_l/(wl)+o(1)$. Send $l$ to infinity. The number of classes has log $n\log\tau+o(n)$ by (7), with $\tau>3.209$. Thus exponential Markov and (13) prove the second line of (8).

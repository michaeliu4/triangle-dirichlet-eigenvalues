# Tilted broad sector and the seven-fourths determination theorem

Regional result with substantive exact-arithmetic assistance. The spectral estimate treats one continuous tilted sector. Combined with the existing global radial, inner, trans-seam and tall results, it gives a sufficient condition against **arbitrary** partners. This is not a determination theorem for all triangles.

## 1. Geometry of the cutoff

Use the polar cometric chart $(\rho,\psi)$ with $\psi$ increasing from the broad to the tall wall, $\theta=\pi/3-\psi$, and write
$$
 r_b=\rho\cos\psi,\quad w_b=3\tan^2\psi,\qquad
 r_t=\rho\cos\theta,\quad w_t=3\tan^2\theta,\qquad
 R=\lambda_2/\lambda_1,\quad S=\lambda_3/\lambda_1.
$$
The new broad estimate uses $r=r_b,\ w=w_b$ in
$$
 \boxed{\quad .66\le s\le.78,\qquad 0\le w\le1.2,\qquad r=s-.10w.\quad}     \tag{1}
$$
Throughout (1) the first three levels are simple and
$$
 (\log R)_s<-.299,\qquad
 \det D_{s,w}(\log R,\log S)<-.005,\qquad
 R(.78,w)<7/4.                                                             \tag{2}
$$
In the last expression the first argument denotes $s$, **not** $r$. The determinant has the same sign in $(\rho,\psi)$ on the open angular chamber. There is no assertion that $w\mapsto R(.78,w)$ is monotone.

**Determination theorem.** Every Euclidean triangle with $R\ge7/4$ is determined up to congruence by its first three Dirichlet eigenvalues.

Here is the precise assembly, subject to the standing radial, disk, sector, trans-seam, tall-cluster and tilted-tall results. Take the following outer cutoffs:
$$
 \begin{array}{c|c}
 \text{angles}&\text{cutoff}\\\hline
 w_b\le1.2 & r_b=.78-.10 w_b\\
 w_b\ge1.2,\quad w_t\ge 2/3 & r_b=.66\\
 w_t<2/3 & r_t=.78-.09w_t .
 \end{array}                                                               \tag{3}
$$
The first and second rows meet at the same radius. At $w_t=2/3$ the broad cutoff is larger since
$.72(1+\sqrt{2/3})/2<.66$; both one-sided cutoffs suffice. The split in the trans-seam note is $u=2/3$, so the old broad coverage extends to $w_b=((3-\sqrt{2/3})/(1+\sqrt{2/3}))^2>1.2$. Its cutoff is $r_b=.66$ throughout this side, overlapping the lower edge $.66-.10w_b$ of (1) on every ray of the first row. On the tall side the earlier coverage through $r_t=.70$ meets the tilted tall sector there; that sector extends to $.78-.09w_t$ on every such ray. The inner disk, both inner sectors and the two outward continuations thus cover **every radius** up to (3) on every ray, with negative angular determinant on open angles as in the trans-seam connected-boundary lemma. At the tall wall only continuity of $S$ is needed, including the possible switch of the third level.

The boundary ratio is strictly less than $7/4$ everywhere. Use (2) in row one. In row two start from $R<7/4$ at $r_b=.66,\ w_b=1.2$, then apply the decreasing angular order at fixed broad radius in the trans-seam slab, since $t_b=\sqrt{w_b/3}$ increases. Row three has $R<1.74$ by the tilted tall result. By the strict radial decrease of $R$ all the way to collapse, **no** triangle outside the cutoff can have $R\ge7/4$.

For each $7/4\le R_*<7/3$ the fixed-$R_*$ graph reaches every angle and lies strictly inside the respective cutoffs. At a jump of (3) it lies inside both one-sided limits. On the open chamber,
$$
 \frac{dS}{d\psi}\bigg|_{R_*}=
 \frac{\det D_{\rho,\psi}(R,S)}{R_\rho}>0 .
$$
The graph is continuous by strict radial order and local regularity, extending to both walls by continuity and uniqueness. Thus $S$ increases strictly along the entire graph. The value $R=7/3$ occurs only at the center, and the common first eigenvalue fixes scale. This proves the theorem, without relying on connected boundary sublevels for any $R_*<7/4$.

## 2. A five-vertex fourth-tone barrier

Use the same units and equilateral basis as in the broad continuation. The fixed triangle is $|x|<y<1$,
$$
 A=H-rV+\sigma U=
 k\left(-(1-r)\partial_{xx}-(1+r)\partial_{yy}/3+
              2\sigma\,\partial_{xy}/\sqrt3\right),\quad
 k=\frac9{4\pi^2},\qquad
 \sigma=r\sqrt{w/3},\quad A_0=H-rV .
$$
The $(r,\sigma)$ range of (1) lies in the pentagon with vertices
$$
 (.54,0),\quad(.54,.343),\quad(.67,.426),\quad(.78,.20),\quad(.78,0).
$$
Indeed $\sigma\le r\sqrt{.4}$ on the first upper edge; on the second use $\sigma\le r\sqrt{(.78-r)/.30}$. The latter function is concave and its tangent at $.714$ has values below $.426,.20$ respectively at $.67,.78$ by $.46904<\sqrt{.22}<.46905$. This also contains the whole zero-shear interval needed below.

As in §2 of the broad continuation, take one set $L$ of three dyadic columns on the equilateral modes through energy 200, proposed by the lowest three retained eigenvectors at $(r,\sigma)=(.69,.29)$ rounded to denominator $2^{36}$. At the five vertices the exact Schur test gives
$$
 A+100LL^*>11-5r-1.6\sigma .
$$
Specifically for $W=-rV+\sigma U$, $\tau=(1+\lfloor10^4\sqrt{r^2+\sigma^2}\rfloor)/10^4$, $P$ the retained projection and $Q=I-P$, use $C=P(\tau H+W)P$, $K=C+PWQWP/((1-\tau)200-11+5r+1.6\sigma)$. The denominator is positive. By square completion from $\tau H+W>0$, the Schur complement is bounded below by
$$
 (1-\tau)H_P-11+5r+1.6\sigma+100LL^*+X^*C+CX-X^*KX
$$
for any $X$. The test uses a dyadic $X$ and checks positive definiteness by exact diagonal dominance after congruence. By affinity and restriction to $\ker L^*$,
$$
 \lambda_4>11-5r-1.6\sigma\ \ge\ \ell:=11-5r-.517r(.8+w).                 \tag{4}
$$
The last inequality uses the tangent majorant for $\sqrt w$ at $.8$. On the wall use the stronger $\lambda_4(A_0)>11-5r$.

The same vertices and the linear form representation give, for the coefficient matrix $M$ of $A$,
$$
 M\ge I/32,\qquad
 k(1+r-\sigma^2/(1-r))/3>1/14,\qquad A\ge .65^2 A_0,\qquad
 \|A_0^{-1/2}U A_0^{-1/2}\|<1.6 .
$$
Indeed the second inequality is equivalently positivity after subtracting $(\partial_y)^*\partial_y/14$, and the last bound uses $1/\sqrt{1-r^2}$. Throughout (1), $\rho\le(.78-.10 w)\sqrt{1+w/3}\le.72\sqrt{1.2}<.789$ by differentiation. Hence $\|A^{-1/2}A_s A^{-1/2}\|\le\sqrt{1.4}/(1-.789)<5.62$.

## 3. Two inverse norms and their joint transfer

For a polynomial $B$ use
$$
 D(B)=\sqrt{14}\|\mathcal P_y B\|,\qquad \Gamma(B)=32\|\mathcal T(B)\|_{L^2(\mathrm{Frob})}.
$$
Here $\mathcal P_y$ is the mean-free vertical primitive of the broad flux wall proof, so $D(B)$ bounds both $\|A^{-1/2}B\|$ and $\|A_0^{-1/2}B\|$. The symmetric tensor $\mathcal T(B)$ is a fixed linear choice with double divergence $B$ and with $\nu^T\mathcal T(B)\nu=0$ on each side. It gives $\|A^{-1} B\|\le\Gamma(B)$: integrate twice against a zero-trace $v\in H^2$ (the only remaining boundary term vanishes by the normal-normal condition), then use
$$
 \|D^2v\|\le32\|M^{1/2}D^2vM^{1/2}\|\le32\|Av\|
$$
by the affine Miranda–Talenti inequality on a convex triangle. Section 6 gives the polynomial construction. Both norms are parity-orthogonal.

For any trial pair $(u,a)$ put $B=(A-a)u,\ g=\langle B,u\rangle,\ n_0=|\|u\|^2-1|$. Suppose the target level $\lambda$ is simple and aligned with the normalized exact vector $\phi$, and every other level $\mu$ obeys $\mu/|\mu-a|\le C$. Write
$$
 \delta=D(B),\qquad \gamma=\Gamma(B),\qquad
 E=\|\phi-u\|,\quad\eta=\|A^{1/2}(\phi-u)\|,\quad d=|\lambda-a|.
$$
Whenever $1-n_0-C^2\gamma^2>.99$ and $\lambda<8$, the following sharper joint bounds hold:
$$
 \begin{aligned}
 \xi&=.51(n_0+C^2\gamma^2),\qquad E^2\le C^2\gamma^2+\xi^2,\\
 \eta^2&\le\delta^2+a(C^2+C)\gamma^2+8\xi^2,\\
 d&\le1.011\left(|g|+\delta^2+a C\gamma^2\right).
 \end{aligned}                                                           \tag{5}
$$
Indeed write $c_\mu=\mu/(\mu-a)$, $b_\mu$ the corresponding residual coefficient. The squared mass off the target is bounded by $C^2\sum |b_\mu|^2/\mu^2$. Its energy and its signed contribution to $g$ use the exact partial fractions
$$
 \frac{\mu}{(\mu-a)^2}=\frac1\mu+\frac{a(c_\mu^2+c_\mu)}{\mu^2},
 \qquad
 \frac1{\mu-a}=\frac1\mu+\frac{a c_\mu}{\mu^2}.
$$
The coefficient along the target has square above $.99$ and differs from 1 by at most $\xi$, proving (5). This keeps the spectral gap multiplier on the more strongly smoothed inverse norm only.

## 4. Uniform residuals and spectral isolation

The trials are $u=p+\sigma q$ with primary parity even, odd, even on levels 1,2,3 respectively, $q$ of opposite parity, and $B=P_0+\sigma Q_0$ with the same convention. Thus
$$
 P_0=(A_0-a)p+\sigma^2 Uq,\qquad Q_0=(A_0-a)q+Up .
$$
The following strict bounds are by the tensor polynomial tests. Rows show the three norms (value, $s$ derivative, $w$ derivative), with ordinary $L^2$ for $p,q$, $D$ for residuals. For $\Gamma$ only the value is used.
$$
\begin{array}{c|ccc}
 &1&2&3\\\hline
 p &(1.01,.842,.149)&(1.01,1.67,.29)&(1.01,4.02,.263)\\
 q &(.81,2.02,.12)&(1.45,3.98,.203)&(1.11,9.2,.415)\\
 P_0 &(.0036,.0392,.00567)&(.00082,.0123,.00353)&(.00519,.0372,.01184)\\
 Q_0 &(.00862,.113,.01245)&(.00712,.0664,.0121)&(.01314,.125,.0293)\\
 \Gamma(P_0)&.000181&.000042&.000258\\
 \Gamma(Q_0)&.0004&.000354&.000607\\
 |g|&(2\cdot10^{-9},4\cdot10^{-7},2\cdot10^{-9})&
 (4\cdot10^{-9},9\cdot10^{-7},8\cdot10^{-9})&
 (1.41\cdot10^{-6},.00036,.0000054)\\
 n_0&6\cdot10^{-9}&2\cdot10^{-8}&.000016\\
 |a|&(-,2.21,.10)&(-,7.33,.28)&(-,12.11,.37)
\end{array}
$$
Also
$$
 \begin{gathered}
 2.44<a_1<2.67,\quad4.20<a_2<5.01,\quad5.96<a_3<7.12,\\
 a_2-a_1>1.76,\qquad a_3-a_2>1.67,\qquad 14a_3<13\ell .
 \end{gathered}                                                          \tag{6}
$$
Use $\delta^2\le D(P_0)^2+.426^2D(Q_0)^2$ and the same rule for $\gamma$, so $\delta<.00764$ and $\gamma<.000366$. Each interval $a_i\pm.03$ must contain spectrum by the dual residual bound (otherwise $\delta^2\ge .03^2\|u\|^2/(a_i+.03)$). The intervals are disjoint and below (4), hence identify simple levels. At $w=0$ each target's parity is likewise identified. By (6) with $.03$ losses on the pointwise trial gaps and by (4), the three nontarget multipliers $C$ in (5) may be taken as $2.6,4.1,14$.

For the opposite parity of $A_0$ the multipliers $\mu/|\mu-\lambda|$ at the current **true** $\lambda$ may be taken as $C_o=3,7,21$ respectively. Indeed on the whole wall $.54\le r\le.78$ combine the earlier broad continuation up to $.66$ and (6) at $w=0$ thereafter: the first wall level is below $2.83$, the second is between $4.17$ and $5.64$, and the third exceeds $5.93$. The tight low-level comparisons are $4.17/(4.17-2.70)$, $5.93/(5.93-5.04)$ and $5.64/(5.93-5.64)$ respectively. For the third target and higher wall levels use $\lambda_3<13(11-5r)/14$ by (6) and (4), since the loss $.03$ is smaller than $13\cdot.517r(.8+w)/14$.

Write $\eta_0=\|A_0^{1/2}(\phi-u)\|\le \eta/.65$ and $O=\|A_0^{1/2}(\phi-u)_-\|/\sigma$ for the opposite component. Applying the preceding comparison to the opposite residual equation as in the broad continuation gives
$$
 O\le C_o(1.6\eta_0+.65 d\|q\|+D(Q_0)).
$$
Here $1/\sqrt{\lambda_1(A_0)}<.65$ follows from the same wall brackets.

## 5. Derivative comparison and the edge

Use the exact paired identity for either derivative,
$$
 (\lambda-a)'=g'-2(\lambda-a)\langle\phi,u'\rangle
       +2\langle\phi-u,B'\rangle+\langle\phi-u,(A'-a')(\phi-u)\rangle .
$$
Write $P,Q,p,q$ in estimates for the norms in §4 and use subscripts for the corresponding derivative norms. We have $\sigma_s=\sqrt{w/3}<.633$ and
$$
 A_w=-.1 A_s+\frac{r^2}{6\sigma}U,\qquad
 \sigma_w=-.1\sigma_s+\frac{r^2}{6\sigma},\qquad r^2/3<.203 .
$$
The singular term pairs only against the opposite component, whose full eigenfunction mass divided by $\sigma$ is bounded by $q+.65 O$. Thus
$$
 \begin{aligned}
 |(\lambda-a)_s|\le{}&
 |g_s|+2d(p_s+.633q+.426 q_s)+2\eta(P_s+.633Q+.426 Q_s)+5.62\eta^2+|a_s|E^2,\\
 |(\lambda-a)_w|\le{}&
 |g_w|+2d(p_w+.064q+.426 q_w)+2\eta(P_w+.064Q+.426 Q_w)+.562\eta^2+|a_w|E^2\\
 &+.203[d q(q+.65O)+OQ+1.6\eta_0 O].
 \end{aligned}
$$
These are bounds for $\sigma>0$ extending by even analyticity to $w=0$.

Let $X_i=(\log a_i)_s,\ Z_i=(\log a_i)_w$. The exact comparisons give
$$
\begin{gathered}
 |X_i|<2,\quad |Z_i|<.2,\quad |X_i-X_j|<1.3,\quad |Z_i-Z_j|<.3,\\
 (X_2-X_1)(Z_3-Z_1)-(X_3-X_1)(Z_2-Z_1)<-.010,\qquad X_1-X_2>.30,\\
 7a_1-4a_2>.10 \quad\text{on }s=.78 .
\end{gathered}
$$
Substituting §4 into (5) and the two derivative estimates gives
$$
 \begin{array}{c|ccccc}
 i&d&|(\lambda-a)_s|&|(\lambda-a)_w|&|(\log\lambda)_s-X_i|&|(\log\lambda)_w-Z_i|\\\hline
 1&.000028&.00127&.00045&.0006&.00022\\
 2&.000011&.00049&.00045&.0002&.00013\\
 3&.000074&.00658&.01292&.0013&.0024
 \end{array}
$$
The last two entries use the corresponding derivative error plus $2d$ or $.2d$, divided by the lower level in (6) minus $.03$. The determinant loss by expansion with leading column $1$ is below $.3\cdot.0021+1.303\cdot.00275<.005$. The edge inequality survives with margin over $.099$. This proves (2).

## 6. Tensor construction and exact replay

The replay triangle_broad_tilted.py uses the broad continuation's normalized Jacobi bubbles through degree $N=16$, the same vertical primitive Gram, integer balls of scale $2^{390}$, and the same Schur and Bernstein rules. The trial degrees are 8 in $s=.72+.06x$ and 9 in $w=.60+.60v$, proposed by Chebyshev roots with parity projection and central reflection-frame alignment at $r=.72,\sigma=0$, rounded to denominator $2^{42}$. As before there is no interpolation accuracy assumption. Bernstein derivative differences are scaled by degree divided by $.12$ or $1.2$; on the outer edge only the last $s$ control row is used. Strict inequalities are integer comparisons with assertions enabled, preferably OPENBLAS_NUM_THREADS=1. The 100-term Machin enclosures remain sufficient at this scale.

For $\Gamma$ begin with a monomial $x^i y^j$ of the residual, $i+j\le N+3$, and set the sole nonzero entry of $\mathcal T_0$ to
$$
 (\mathcal T_0)_{11}
 =\frac{x^{i+2}y^j-x^{p}y^{i+j+2-p}}{(i+1)(i+2)},\qquad p=i\bmod2 .
$$
Then double divergence gives the monomial; the $11$ entry vanishes on $x=\pm y$, and the normal-normal component on $y=1$ is automatically zero. Subtract any combination of the following tensors made from tangent vector fields $(a,b)$:
$$
 C_{11}=\partial_y a,\quad C_{22}=-\partial_x b,\quad 2C_{12}=\partial_y b-\partial_x a.
$$
Their double divergence vanishes, and $\nu^T C\nu$ is the tangential derivative of $(a,b)\cdot\nu$ up to sign, hence zero. Use fields $(y^2-x^2,0)$ times the homogeneous factors $y^i 2^i P_i^{(0,0)}(x/y)$ through degree $i=N+4$, and fields $(1-y)(x,y),(1-y)(y,x)$ times
$$
 y^i 2^i P_i^{(0,0)}(x/y)P_j^{(0,2i+1)}(2y-1),\qquad i+j\le N+4.
$$
Each field is tangent on every wall. Separate parity so the diagonal entries match the monomial parity and the mixed entries have the other parity. The tensor inner product uses the two diagonals plus twice the off-diagonal. The Gram of the corrected tensors $\mathcal T_0-t C$ is recomputed as $F-Tt^*-tT^*+tJt^*$ from the raw tensor, cross and correction Grams $F,T,J$; no accuracy of $t$ is assumed. For reproducibility the proposal is the center of $T E$, with $E$ generated from a floating inverse of $J$ rounded at $2^{-105}$ and four fixed-point Newton refinements. For the monomial integral with total $x$ exponent $h$ and total degree $d$, use $2/((h+1)(d+2))$ for even $h$, zero otherwise. The least common multiple of $1,\ldots,2N+13$ covers each individual factor; its powers 6,4,2 serve the three raw Grams. This verifies the linear tensor witness for the full polynomial residual, not only its retained projection.

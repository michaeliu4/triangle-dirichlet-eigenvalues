# The broad arm to eight-fifths: resolving the singular apex

Regional proof using substantial exact arithmetic. This is one continuous two-parameter sector, not a shape scan. Combined with the directly verified tall arm and the previous radial results as in the eight-fifths assembly, it yields determination against arbitrary partners in a spectral band. It does not prove the full inverse problem. The two companion replays are triangle_duffy_broad_schur.py and triangle_duffy_broad.py.

## 1. Geometry and the fourth-tone barrier

Use the broad chart on $|x|<y<1$. Put $k=9/(4\pi^2)$ and let
$$
 A=H-rV+\sigma U
   =k[-(1-r)\partial_{xx}-(1+r)\partial_{yy}/3+
                      2\sigma\,\partial_{xy}/\sqrt3],\qquad A_0=H-rV.
$$
The script for the Duffy test incorporates the minus sign into its variable V. For the broad angle $\psi$ and the trace-normalized cometric radius $\rho$, $r=\rho\cos\psi$, $\sigma=\rho\sin\psi$. We prove on the sector
$$
 \boxed{\ .77\le s\le.89,\quad 0\le w=3\tan^2\psi\le1.47,\quad
 f=1-.16w+.027w^2,\quad r=sf,\quad \sigma=r\sqrt{w/3}\ }              \tag{1}
$$
that levels 1,2,3 are simple and
$$
 \det D_{s,w}(\log R,\log S)<-.006,\qquad
 R(.89,w)<8/5,\qquad R=\lambda_2/\lambda_1,\quad S=\lambda_3/\lambda_1.   \tag{2}
$$
The determinant has the same sign in $(\rho,\psi)$ on open angles, as $s_\rho>0$ and $w_\psi>0$ there. The advantage of the quadratic correction $f$ is to follow a nearly circular arc by polynomial coordinates, reducing the conditioning loss at corners of the parameter range.

We first bound
$$
                       \lambda_4>\ell:=16.45-12.5s.                  \tag{3}
$$
Set $u=\sqrt{w/3}\in[0,.7]$. The three entries $(s,r,\sigma)$ are affine in $s$ and of degree at most five in $u$. Use degree-eight Bernstein controls on $[0,.7]$ for each of the two endpoints in $s$; the convex hull of these 18 triples contains (1). For a polynomial $\sum a_i u^i$ the controls are $\sum_i a_i(.7)^i{j\choose i}/{8\choose i}$, $0\le j\le8$.

At each control apply the same equilateral Schur test as in the tilted broad proof. The fixed rank-three penalty $100LL^*$ uses dyadic columns proposed by the first three retained modes of $H-.76V+.24U$, retaining all equilateral energies through 200. To specify the test, write $P$ for this retention, $Q=I-P$, $W=-rV+\sigma U$ and $\alpha=(1+\lfloor10^5\sqrt{r^2+\sigma^2}\rfloor)/10^5$. With
$$
 C=P(\alpha H+W)P,\qquad K=C+\frac{PWQWP}{200(1-\alpha)-\ell},
$$
verify strict positive definiteness of
$$
 (1-\alpha)H_P-\ell+100LL^* + X^*C+CX-X^*K X
$$
for a proposed dyadic $X$. Indeed $\alpha H+W\ge0$ and $200(1-\alpha)>\ell$, so testing that nonnegative form on $Xv$ and the discarded component and completing the discarded square proves $A+100LL^*>\ell$. Positive definiteness is checked by exact diagonal dominance after congruence, using the preceding equilateral trigonometric Gram and the full omitted residual $PWQWP$. In particular the latter uses the minus sign on the mixed $V,U$ terms. Affinity and restriction to $\ker L^*$ give (3).

Also by checks on this hull,
$$
 .633<r\le.89,\quad \sigma<.514,\quad \rho<.9,\qquad
 \frac{\sigma}{\sqrt{1-r^2}}<.76,\qquad
 A,\ A_0\ \ge\ \int (v_x^2/80+v_y^2/30) .                         \tag{4}
$$
The last notation means a form bound for every $v$; the test uses $k>.227$. Consequently $\|v\|_{A_0}\le2.05\|v\|_A$, $\|A_0^{-1/2} U A_0^{-1/2}\|<2.20$ and $\|A^{-1/2}A_s A^{-1/2}\|\le \rho/[s(1-\rho)]<10.2$: for the last bound use $\rho/s<.9/.89$ by taking the same angle at $s=.89$. Further,
$$
 A_w=\frac{s f'}{f} A_s+\frac{r^2}{6\sigma}U,\quad
 \sigma_w=\frac{s f'}{f}\sigma_s+\frac{r^2}{6\sigma},\qquad
 |s f'/f|\le.143,\quad |\sigma_s|\le.7,\quad r^2/3<.265 .          \tag{5}
$$
Here $-.16 f\le f'\le0$. These formulas are used at positive shear and then continued by reflection.

## 2. A corner-resolving form core

At the obtuse apex, polynomial functions of $x,y$ are poorly adapted to the first angular power. Use
$$
 v=x/y,\qquad z=\sqrt y,\qquad dx\,dy=dv\,2z^3dz=:d\mu ,
$$
and take the normalized trial functions $y A_i(v)B_j(z)$ proportional to
$$
 y(1-v^2)P_i^{(2,2)}(v)\,(1-z)P_j^{(2,7)}(2z-1),
 \qquad 0\le i\le19,\quad0\le j\le20,\quad i+j\le26 .
$$
They are in $H^1_0$ with bounded first derivatives on the open reference triangle. The mass basis is orthogonal: the radial weight for $B_j$ is $2z^7 dz$. Second derivatives need not be square integrable, so a form residual is essential. Let $E=(z/2)\partial_z$. For $u=y A(v)B(z)$ the **scaled** residual expressions are polynomials:
$$
\begin{aligned}
 y(-u_{xx})&=-A''B,\\
 y(-u_{yy})&=-v^2 A''B+(2v A'-A)EB-A E^2B,\\
 y u_{xy}&=A'EB-v A''B,\qquad y u=z^4 A B .
\end{aligned}                                                          \tag{6}
$$
Projecting these against the normalized products $A_i B_j$ in $d\mu$ gives the weak trial matrices, since the $y$ factor belongs to the test function. Equivalently use (6) away from the apex and pass by density. For the residual calculation retain all polynomial coefficients of (6), with degrees through $(21,25)$ in $v,z$ respectively, in the $d\mu$-orthonormal product basis of Legendre and shifted Jacobi $(0,3)$ polynomials.

### An explicit form-dual norm

For a functional with scaled density $F=y(A-a)u$, represent $F/y=\operatorname{div}(G_1,G_2)$ with polynomial fluxes in $v,z$ of respective bidegrees $(22,25)$ and $(21,25)$. This is equivalent to
$$
                    F=\partial_v G_1+(E-v\partial_v)G_2 .
$$
There is always a right inverse by integration in $v$. For compactly supported tests the integration by parts is exact, so by (4) and density
$$
 \|(A-a)u\|_{A^{-1}}^2,\ \|(A-a)u\|_{A_0^{-1}}^2
 \ \le\ \min_G\int (80 G_1^2+30 G_2^2)\,d\mu=F^*L^{-1}F.           \tag{7}
$$
In the last expression $F$ denotes the coefficient vector. With matrices acting on **row** coefficient vectors, let $X$ represent $\partial_v$ from degree 22 to 21, $C$ represent $v\partial_v$ through 21, and let $E$ also denote the above radial matrix. Then in orthonormal coordinates
$$
 L=\frac{X^*X\otimes I}{80}+
 \frac{C^*C\otimes I+I\otimes E^*E-C\otimes E^*-C^*\otimes E}{30}.
$$
This is the standard least-norm right-inverse formula, and $L$ is positive definite by surjectivity. It is block diagonal by angular parity. The code uses a symmetric dyadic $Q$ in each block with $\|LQ-I\|_\infty<.001$ in maximum absolute row sum. Thus every eigenvalue of $L^{1/2} Q L^{1/2}$ exceeds $.999$ by similarity, and
$$
     L^{-1}\le (1000/999)Q .
$$
Denote the resulting upper norm by $D(F)$, or $D$ of the unscaled functional when unambiguous. Opposite parities are orthogonal. Neither an exact inversion nor an $H^2$ estimate of the trial functions is assumed.

## 3. Whole-sector polynomial tests

In each row $i=1,2,3$ take $u_i=p_i+\sigma q_i$ where $p_i$ has parity even, odd, even respectively, and $q_i$ has opposite parity. Scalar trial levels $a_i$ and both vector components are polynomials in $(s,w)$. Write, suppressing the index,
$$
 B=(A-a)u=P+\sigma Q,\qquad
 P=(A_0-a)p+\sigma^2 U q,\qquad Q=(A_0-a)q+Up,
$$
and $g=\langle B,u\rangle,\ n_0=|\|u\|^2-1|$. The residual pairings use form duality. The replay gives these strict controls; triples denote value, $s$ derivative and $w$ derivative. Use mass norm for $p,q$ and (7)'s upper norm for $P,Q$.
$$
\begin{array}{c|ccc}
 &1&2&3\\\hline
 p&(1.01,1.66,.36)&(1.01,3.46,.62)&(1.01,5.11,.69)\\
 q&(1.09,5.21,.44)&(1.80,9.22,.67)&(1.74,11.23,.94)\\
 P&(.000128,.0058,.00214)&(.000037,.0020,.00047)&(.000315,.0141,.007)\\
 Q&(.00050,.022,.0075)&(.00046,.0263,.0032)&(.00214,.0857,.021)\\
 |g|&(1.2\,10^{-8},3.7\,10^{-6},1.5\,10^{-7})&
 (2.1\,10^{-8},8\,10^{-6},2.4\,10^{-7})&(4.5\,10^{-8},.000014,8.1\,10^{-7})\\
 n_0&6.1\,10^{-8}&2\,10^{-7}&3.4\,10^{-7}\\
 (|a_s|,|a_w|)&(3.10,.094)&(8.96,.186)&(15.72,.220)
\end{array}                                                           \tag{8}
$$
Also
$$
\begin{gathered}
 2.17<a_1<2.51,\quad3.39<a_2<4.38,\quad4.67<a_3<6.22,\\
 a_2-a_1>1.22,\quad a_3-a_2>1.19,\quad 12a_3<11\ell .                 \tag{9}
\end{gathered}
$$
Write $X_i=(\log a_i)_s,\ Z_i=(\log a_i)_w$. Further exact checks give
$$
\begin{gathered}
 |X_i|<3.4,\quad |Z_i|<.10,\quad
 |X_i-X_j|<2.1,\quad |Z_i-Z_j|<.10,\quad X_1-X_2>.30,\\
 (X_2-X_1)(Z_3-Z_1)-(X_3-X_1)(Z_2-Z_1)<-.010,\qquad
 8a_1-5a_2>.25\quad(s=.89).
\end{gathered}                                                         \tag{10}
$$

## 4. Scalar alignment and two regimes for the divided opposite part

In the estimates below write $p,q,P,Q$ and their derivatives also for the bounds in (8). Put $\delta(b)=(P^2+b^2Q^2)^{1/2}$, an upper bound on both residual dual norms when $\sigma\le b$. The largest $\delta(.514)$ is below $.00115$. Each window $a_i\pm.01$ contains spectrum, since otherwise the squared dual norm is at least $.01^2(1-n_0)/(a_i+.01)$. The windows are disjoint and below (3), proving simplicity and identifying the indices.

Let $\phi$ be the aligned normalized target, $e=\phi-u$, $\eta=\|e\|_A,\ d=|\lambda-a|$. In the three rows, respectively, take $C=3.2,5.3,12$ for the nontarget maximum of $\mu/|\mu-a|$, by (3) and (9). Then
$$
 \xi(b)=.51(n_0+(.69 C\delta(b))^2),\quad
 \eta\le E(b):=\sqrt{C^2\delta(b)^2+6.3\,\xi(b)^2},\quad
 d\le 1.011(|g|+C\delta(b)^2).                                     \tag{11}
$$
Indeed the nontarget energy is at most $C^2\delta(b)^2$ by spectral expansion, and the mass is bounded using $\lambda_1>2.16$ so $1/\sqrt{\lambda_1}<.69$. The target mass is above $.99$; its aligned coefficient differs from one by at most $\xi(b)$. Its signed contribution to $g$ gives the last bound upon using $\sum_{\mu\ne\lambda}|B_\mu|^2/|\mu-a|\le C\delta(b)^2$.

For the apparent singularity in (5) we need
$$
 O=\|e_{\rm opp}\|_{A_0}/\sigma .
$$
For $\sigma\ge.12$ use $O\le 2.05 E(.514)/.12$. For $\sigma\le.12$, $w<.108$, $0\le s-r<.0154$ and
$$
 .99 A(s,0)\le A_0(r)\le1.145 A(s,0),\qquad
 \|v\|_{A_0}\le1.17\|v\|_A .
$$
These follow by coefficient comparison, using $\sigma/\sqrt{1-r^2}<.264$. Every nontarget wall index at radius $r$ therefore has $\mu/|\mu-\lambda|\le25$: for row 1 use $\mu\ge.99\cdot3.38$ and $\lambda<2.52$; for row 2 use $\mu\le1.145\cdot2.52$ or $\mu\ge.99\cdot4.66$, with $3.38<\lambda<4.39$. For row 3 the upper levels satisfy $\mu>.99\ell$ while $\lambda<11\ell/12+.01$. The second wall eigenvalue is at most
$$
 1.145(a_2(s,w)+.186\cdot.108+.01)<a_3(s,w)-.50
$$
by the pointwise gap in (9). The corresponding wall target itself has assigned parity at $s$ by the parity of $u$ and nonzero overlap. To use the opposite resolvent at $r$ we must keep this parity when moving the wall from $s$ to $r$: for every intermediate radius the same relative comparison holds, and consecutive bounding intervals of the first three wall levels are disjoint. For the last gap to the fourth one may instead use the earlier tilted broad result on the part below $.77$, which has simple levels through radius $.78$, and (9) on $[.77,.89]$. Thus the opposite parity omits the wall target throughout. The lower bound on $\lambda_1(A_0)$ also gives $1/\sqrt{\lambda_1(A_0)}<.69$ in this small-shear regime.

Taking the opposite component of $(A-\lambda)e=(\lambda-a)u-B$ and applying the wall resolvent now gives a joint upper bound
$$
 O_*=\max\big\{ 2.05 E(.514)/.12,\ 
      25(2.20\cdot1.17 E(.12)+.69d q+Q)\big\}.                     \tag{12}
$$
Also $\|e_{\rm opp}\|/\sigma\le.69 O_*$, using the ordinary $A$-norm bound in the large-shear regime. The split is useful because no wall spectral separation is required at large shear.

## 5. Paired derivative and error transfer

The scalar paired identity of the tall-sector argument holds in form duality:
$$
 (\lambda-a)'=g'-2(\lambda-a)\langle\phi,u'\rangle+
     2\langle e,B'\rangle+\langle e,(A'-a')e\rangle .
$$
It follows by expanding $\lambda'=\langle\phi,A'\phi\rangle$, using $B'=(A'-a')u+(A-a)u'$ and $(A-a)e=(\lambda-a)\phi-B$. Set $E=E(.514)$ and take $d$ from (11) at $.514$. With (4), (5), and (12),
$$
\begin{aligned}
 |(\lambda-a)_s|&\le |g_s|+2d(p_s+.7q+.514q_s)
   +2E(P_s+.7Q+.514 Q_s)+10.2E^2+|a_s|(.69E)^2,\\
 |(\lambda-a)_w|&\le |g_w|+2d(p_w+.101q+.514q_w)
   +2E(P_w+.101 Q+.514 Q_w)+1.46E^2+|a_w|(.69E)^2\\
 &\quad+.265\,[d q(q+.69O_*)+O_* Q+2.20\,O_*\cdot2.05 E].
\end{aligned}                                                         \tag{13}
$$
Indeed the singular parts of $u_w,B_w$ have the opposite parity and $U$ exchanges the two parities, giving the factor two in the cross energy. These comparisons extend to $w=0$ by simple-eigenvalue analyticity and reflection.

Substitution of (8) gives the following upward bounds, the last two columns being errors in $X_i,Z_i$ when replacing the trial levels by the exact ones. For those columns add $3.4d,.10d$ respectively to (13) and divide by the true eigenvalue lower bounds $2.16,3.38,4.66$.
$$
\begin{array}{c|ccccc}
 i&E&d&O_*&|\Delta X|&|\Delta Z|\\\hline
 1&.000920&.00000028&.042&.000024&.000031\\
 2&.001270&.00000034&.035&.000024&.000020\\
 3&.01374&.000016&.369&.00117&.00153
\end{array}
$$
Thus the two ratio-row errors are bounded by $(.000048,.000051)$ and $(.001194,.001561)$ respectively. In (10) the determinant loses less than
$$
 .10(.000048+.001194)+2.1(.000051+.001561)
       +.000048\cdot.001561+.000051\cdot.001194<.004 .
$$
The outer-edge inequality loses less than $.001$. This proves (2).

## 6. Reproducibility

Run both files with Python, NumPy and assertions enabled, preferably OPENBLAS_NUM_THREADS=1. The same integer Ball rules and equilateral core proof as the preceding broad certificate apply. For the Duffy file use scale $2^{195}$. The one-dimensional Gram matrices use integer moments with a common denominator $d$: $2/(i+j+1)$ on even angular sums, zero on odd, and $2/(i+j+4)$ radially. Unnormalized basis norms squared are stored as $a/d,b/d$. A pairing with integer moment numerator $h$ therefore uses center
$$
 \left\lfloor h\left\lfloor 2^{195}d/\sqrt{ab}\right\rfloor/d\right\rfloor
$$
at that scale, with integer radius $1+\lceil |h|/d\rceil$. The normalized products are obtained by tensoring. Wrong-parity blocks of transformed vectors are omitted identically by reflection. The source and destination conventions of (6) are distinguished in the code by the full polynomial output versus projection onto the trial products.

The trial proposal has bidegree $(9,9)$ in $X=(s-.83)/.06$, $Y=(w-.735)/.735$, using tensor Chebyshev interpolation of candidate Ritz columns with divided opposite part and rounding to dyadics of denominator $2^{52}$. None of the sampled signs or orderings is assumed. The proof converts the power arrays to tensor Bernstein controls on the entire square. As before the conversion entry for $X^k$ is $\sum_i(-1)^{k-i}{j\choose i}{n-j\choose k-i}/{n\choose k}$ in degree $n$. Derivatives use adjacent control differences times the degree divided by the parameter width. Vector norm bounds by convexity are checked at these controls using the fixed Gram, and scalar inequalities are tested after clearing positive denominators. Floating-point operations only propose the columns and congruences or print diagnostics.

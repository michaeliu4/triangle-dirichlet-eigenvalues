# Direct orientation ledger on the entire inner disk

This is a shorter way to use the regional certificates in the global assembly. It needs neither the old spectral-level cutoffs nor the signs on their outer boundary arcs. It does use the exact spectral estimates in the cited notes, including their auxiliary barriers. The equilateral compression calculation in §4 can replace older helper lemmas.

## 1. Convention and result

Let $R=\lambda_2/\lambda_1$, $S=\lambda_3/\lambda_1$, and let $\theta$ be the trace-normalized cometric angle **from tall to broad**. On
$$
           0<\rho\le .962,\qquad 0<\theta<\pi/3
$$
the first three levels are simple and
$$
                     \det D_{\rho,\theta}(\log R,\log S)>0 .                 \tag{1}
$$
Taking logarithms does not change any sign here. Only continuity is needed on the two isosceles walls.

For clarity put $\psi=\pi/3-\theta$, $x=\rho\cos\psi$, $y=\rho\sin\psi$, $D=1-\rho^2$. After scaling the longest side to one, the apex is $(a,h)$ with $b=1-a\le a$ and
$$
 h=\frac{\sqrt3}{2}\frac{\sqrt D}{1+x},\qquad
 b=\frac12-\frac{\sqrt3}2\frac y{1+x},\qquad
 \det D_{\rho,\theta}(h,b)=-\frac{3\rho}{4\sqrt D(1+x)^2}<0.                \tag{2}
$$
Indeed in the broad frame the inverse cometric, up to scale and a horizontal reflection, has entries $1+x,y,1-x$. Apply this metric to the equilateral edge $(1,0)$ and the incident edge $(1/2,\sqrt3/2)$, then divide their inner product by $1+x$ to obtain $a$, and use area to obtain $h$. The selected side is longest since $0\le y\le\sqrt3 x$. The Jacobian in $(x,y)$ equals $3/(4\sqrt D(1+x)^2)$. In particular (1) is exactly the negative sign in $(h,b)$ required in the outer sectors.

## 2. The center without a ratio-graph argument

Set $c=\cos3\theta$. Use [Angular order through 3/10](ANGULAR-INVERSE-THREE-TENTHS.md) and its [full-disk addendum](ANGULAR-030-OPTIONAL-ADDENDUM.md). In their notation $r=\rho$, $\alpha=59049/(3200\pi^2)$ and
$$
 m_0=\frac32(R+S),\qquad J_0=\frac9{4\alpha^2}(S-R)^2 .
$$
The contraction proof for the graph needs **no prior bound** $\lambda_3<7.552$ to label the levels. Indeed the correction matrices at $E=3,7$ have norms at most $.071,.75$ respectively. The graph at 3 gives the ground level since $\lambda_2\ge(1-.30)7=4.9$; the graph at 7 gives exactly the next two since $\lambda_4\ge(1-.30)12=8.4>7+.75$ and the ground is already identified. This uses just $(1-\rho)H\le H+\rho W$. The separate graph bounds on compression norms used in this construction are given directly in §4 below.

Through radius $.30$ the addendum and main proof give $J_0>0$ and
$$
 (m_0)_\rho/\rho<.023,\qquad (m_0)_c/\rho^3>.032,\qquad
 (J_0)_\rho/\rho>1.738,\qquad 0<(J_0)_c/\rho^3<.206 .
$$
Consequently
$$
 \rho^{-4}\det D_{\rho,c}(m_0,J_0)<.023\cdot.206-.032\cdot1.738<-.050 .
$$
The change $(R,S)\mapsto(m_0,J_0)$ has positive determinant for $S>R$, and $c_\theta<0$, proving (1). This route skips the additional signs involving square roots and logarithmic gaps and skips all the separate radius-1/5 estimates. Equivalently, using the earlier two disk certificates as stated, $T=\sqrt R+\sqrt S,\ P=\log S/\log R$ have $T_\rho<0,T_c>0,P_\rho>0,P_c>0$ and $\det D_{R,S}(T,P)>0$, also yielding (1).

## 3. The two radial chains

Use the two chart angles $\theta,\psi$ above. On the tall side $r_t=\rho\cos\theta,\ w_t=3\tan^2\theta$; on the broad side $r_b=\rho\cos\psi,\ w_b=3\tan^2\psi$. A positive tall determinant and a negative broad determinant both yield (1). Each radial change below increases at fixed angle. The use of $z=\sigma^2=r^2w/3$ at fixed $r$, or of a positive multiple of the fixed-$s$ angular derivative in a tilted chart, does not alter a determinant sign; radial column shears cancel.

First use [the tall sector](TALL-INTERIOR-SECTOR-INJECTIVITY.md) §1 (1) and [the broad companion](BOTH-INNER-SECTORS-INJECTIVITY.md) §1 (1). These give the respective signs on $.25\le r\le.50,\ 0\le w\le1$ in each frame. There is no inner gap since $.25\sqrt{4/3}<.30$. The two charts meet at $w_t=w_b=1$.

For the continuation split the chamber instead at $w_t=2/3$. On $0<w_t\le2/3$ write $w=w_t,r=r_t$. The positive tall determinants are on the following successive closed radial intervals:

* $[.50,.70]$: **A crossing-safe tall sector by paired cluster differentiation** §1 (1). The argument via the analytic squared third/fourth gap excludes its vanishing in the open chamber; it does not require smooth differentiation at the wall switch.
* $[.70,.78-.09w]$: [tilted tall continuation](TALL-TILTED-SECTOR-CONTINUATION.md) §1.
* $[.78-.12w,.88-.12w]$: **The eight-fifths continuation: tall sector beyond the third-tone switch** §1 (2).
* $[.88-.132w,.93-.132w]$: **Three-halves continuation on the tall side: a signed angular defect** §1 (2).
* $[.93-.132w,.962-.132w]$: [tall doubly graded Duffy proof](TALL-SEVEN-FIFTHS-DUFFY.md) §1 (1), with **Jacobi spectral barriers on the tall seven-fifths arm**.

Each lower edge is at most the preceding upper edge. The last polar radius is at least $.962$ since
$$
 (.962-.132w)^2(1+w/3)-.962^2\ge w(.054-.068w)\ge0 .
$$

On the other side of the split use $w=w_b,r=r_b$. At the split
$$
 w_b=\frac{(3-\sqrt{2/3})^2}{(1+\sqrt{2/3})^2}\in(1.44,1.45),\qquad
 r_b/r_t=(1+\sqrt{w_t})/2 .
$$
The second identity holds throughout. These follow from angle addition. The negative broad determinants continue as follows:

* For $w\le1$, [broad sector extension](BROAD-INTERIOR-SECTOR-EXTENSION.md) §1 (2) covers $.50\le r\le.66$. For $1<w$ up to the split, $2/3\le w_t<1$, so the *initial tall* sector through $r_t=.50$ reaches $r_b=(1+\sqrt{w_t})/4>.45$. Apply [the trans-seam bridge](TRANS-SEAM-INJECTIVITY-BRIDGE.md) §2 (2) for $.45\le r_b\le.66$, since $.57<\tan\psi<.71$. This is the only sector change needed inside the split.
* On $0\le w\le1.2$, **Tilted broad sector and the seven-fourths determination theorem** §1 (2) covers $[.66-.10w,.78-.10w]$.
* Write $f(w)=1-.16w+.027w^2$. On $0\le w\le1.47$ the three intervals for $r/f(w)$ are $[.77,.89],[.89,.93],[.93,.962]$, respectively [the first broad Duffy proof](BROAD-EIGHT-FIFTHS-DUFFY.md) §1, **Three-halves continuation on the broad side** §1 (2), and [the final broad Duffy proof](BROAD-SEVEN-FIFTHS-DUFFY.md) §1 (3). Use their respective Schur tests including **A twelve-control Jacobi fourth-tone barrier for the broad arm**.

Indeed $.78-.10w-.77f(w)=.01+.0232w-.02079w^2>0$ on $[0,1.2]$ by concavity. After $1.2$, $.77f(w)\le.77 f(1.2)<.653<.66$. Finally $f(w)\sqrt{1+w/3}\ge1$ for the full interval: for $w>0$
$$
 \frac{3\cdot10^6}{w}\left[(1+w/3)f(w)^2-1\right]
 =729w^4-6453w^3+53680w^2-81200w+40000
 \ \ge\ 44000w^2-81200w+40000>0 ,
$$
and there is equality in the desired radius estimate at zero.

This is a pointwise proof of coverage. The ceilings of the two chains need not agree on their common ray. In particular the local sign conclusion is **not** inferred from injectivity of overlapping subsets.

## 4. Direct compression inputs for the disk proof

The optional small replay `triangle_inner_compressions.py` uses the same explicit trigonometric moments as §8 of the radius-3/10 argument, with its basis conventions. The reference equilateral energies are $m^2+mn+n^2$, $m\ge n\ge1$, twice if $m>n$. In the notation of §2 of that argument put
$$
 Q_E=1-P_E,\quad D_E=|H_{Q_E}-E|,\qquad
 B_E=D_E^{-1/2}Q_E W P_E,\qquad C_E=D_E^{-1/2}Q_E W Q_E D_E^{-1/2}
$$
where $P_E$ is the energy projection. We check $\|C_3\|\le1.334$ and $\|C_{7,h}\|\le2$ where $h$ means compression to energies above 7.

On the subspace $H>k$, for $k=3,7$ respectively prove positivity of $H+rW-k$ at $r=.777,.518$ for the three directions $0,\pi/6,\pi/3$. The order-three symmetry and reflections give the twelve vertices at steps of $\pi/6$ on the corresponding circle. Affine convexity then gives the entire disk up to $.75,.5$ respectively since $.518\cos(\pi/12)>.5$ and $.777\cos(\pi/12)>.75$. Both signs of the spin are included. Dividing by the diagonal $H-k$ gives the stated bounds.

Here is the full infinite-dimensional comparison at a vertex. Write $P=1_{k<H\le21}$ and $Q=1_{H>21}$; the next energy is 27. Put $C=P(H+W)P,\ X=QWP,\ Y=X^*X$ and $d=(1-r)27-k>0$. The matrix $C$ is positive definite because $H+W$ is a directional Dirichlet energy on a bounded triangle. Its Schur inequality gives
$$
 Q(H+rW-k)Q\ \ge\ d I+r XC^{-1}X^*.
$$
Eliminating this high block bounds the remaining form below by
$$
 (1-r)H_P-k+r C(C+rY/d)^{-1}C.
$$
This identity follows by multiplication or the finite-rank inverse formula, starting with $(1-r)H_P-k+rC-r^2 X^*(dI+rXC^{-1}X^*)^{-1}X$. Test positivity using the block matrix
$$
 \begin{pmatrix}
 -r(C+rY/d)&rC\\ rC&(1-r)H_P-k
 \end{pmatrix}.
$$
In the displayed order the first $\dim P$ pivots are negative and the remainder positive. The exact lower bounds on their absolute values in the three directions are respectively $(1.530,1.863,2.635)$ at 3 and $(2.924,3.589,4.271)$ at 7. No lower eigencount or radial spectral assumption is used.

For $B_E^*B_E$ retain energies through 91 and add the omitted Gram divided by $92-E$, an upper matrix bound. The eigenvalues of this bound are independent of direction: trace and, in dimension two, determinant are invariant homogeneous polynomials of degrees 2 and 4 in the spin components, hence constant on the circle by order-three symmetry and evenness. On the axis the two-dimensional bound is diagonal by parity. Its top value is below $.729167$ at 3 and $3.170362$ at 7. Thus $\|B_3\|<.86,\ \|B_7\|<1.79$. The ground row of $B_7$ has norm below $.787$ by the same symmetry and the explicit coupling with absolute value below $1.574$. For the cross block of $C_7$ between the ground and higher energies use the same tail test with squared denominators in the Gram meaning $4(H-7)$, i.e. the normalization of both row and column squared. Its squared norm is below $.041945$, so even $.21$ is an upper bound. Consequently $\|C_7\|\le\lambda_{\max}\left(\begin{smallmatrix}0&.21\\.21&2\end{smallmatrix}\right)<2.05$. The low compression $P_7WP_7$ has eigenvalues $\pm59049/(3200\pi^2)$ by the same three equilateral modes, and $P_3WP_3=0$.

The replay uses integer centers and uniform radii at scale $2^{256}$. For a pivot $v$ with center $v_0$ and radius $\varepsilon$, and product entry $X$ centered at $X_0$ within error $e$, a rounded quotient $y$ costs at most $(e+\varepsilon(|y|+2^{-256}))/(|v_0|-\varepsilon)+2^{-256}$. All pivot signs are tested after this error propagation. Run with Python 3, NumPy and assertions enabled. The seven- and nine-dimensional low splits and the coupling checks are fixed equilateral moment calculations, independent of any shape sampling.

# Broad-sector continuation with an affine fourth-tone barrier

Regional argument with a substantive exact-arithmetic auxiliary verification, not a computer-free proof of the conjecture. The extension uses a **single continuous sector**, including both angular endpoints, the full omitted-mode Schur correction, and the paired residual identity of the tall-sector proof. The new points are an affine lower barrier valid even as the fourth level falls through the upper end of the third level's global range, and the retention of the radial signs needed for gluing despite a reversal of the radial derivative of the third ratio.

## 1. Arc, sector and angles

Use the notation and units of the tall and broad companion sector notes. In the broad chart $A_0=H-rV,\ A=A_0+\sigma U$ on the equilateral template, $\sigma\ge0$, and
$$
 w=3\sigma^2/r^2,\qquad z=\sigma^2,\qquad
 \rho=r\sqrt{1+w/3},\quad \theta=\pi/3-\arctan\sqrt{w/3},\quad c=\cos3\theta .
$$
Here **$r$ is an axial component, not the polar radius $\rho$**. The radial derivative holds $w$ fixed; $\partial_z=(3/r^2)\partial_w$ holds $r$ fixed. As before $R=\lambda_2/\lambda_1,\ S=\lambda_3/\lambda_1,\ T=\sqrt R+\sqrt S,\ P_{\log}=\log S/\log R$.

Throughout the closed rectangle
$$
 \boxed{\quad .50\le r\le.66,\qquad 0\le w\le1 \quad}                         \tag{1}
$$
the first three levels are simple and
$$
 (\log R)_r<0,\quad(\log R)_z<0,\quad
 T_r<0,\quad(P_{\log})_r>0,\quad
 \det D_{r,z}(\log R,\log S)<-.03,\quad
 (\log R)_c|_\rho<0.                                                         \tag{2}
$$
In particular the polar Jacobian in $(\rho,c)$ is negative. The radial derivative of $\log S$ is not asserted to have one sign. The wall uses the even analytic quotient. The seam $w=1$ is included without a gap: this endpoint reaches true polar radius $1.32/\sqrt3$ on the broad side.

## 2. A moving lower barrier from four vertices

We use
$$
 \lambda_4>10.6-4r-1.9\sigma
 \ \ge\ \ell(r,w)=10.6-4r-.55r(1+w).
                                                                            \tag{3}
$$
The last inequality follows from $\sqrt w\le(1+w)/2$ and $1.9/(2\sqrt3)<.55$. For the first, take the **same** three retained columns $L$ throughout, proposed by the three lowest Ritz columns at $(r,\sigma)=(.63,.30)$, rounded to denominator $2^{36}$. This is a one-sided sector; we need no reflection invariance of these columns. On the four vertices
$$
 r\in\{.50,.66\},\qquad \sigma\in\{0,.58r\}
$$
the replay checks $A+100LL^*>10.6-4r-1.9\sigma$ on the **full** space. Affinity then gives the inequality on the trapezoid containing (1), since $1/\sqrt3<.58$. Restriction to $\ker L^*$ proves (3).

For details, retain the equilateral modes through energy $N=200$ and denote projection by $P$, $Q=I-P$. Set $W=-rV+\sigma U$, $l=10.6-4r-1.9\sigma$, and choose $\tau=(1+\lfloor10^4\sqrt{r^2+\sigma^2}\rfloor)/10^4$ at each vertex. Thus $\tau H+W>0$, $\delta=(1-\tau)N-l>0$. Use
$$
 C=P(\tau H+W)P,\quad Y=PWQWP,\quad K=C+Y/\delta.
$$
The Schur complement on the retained space is bounded below by
$$
 (1-\tau)H_P-l+100LL^*+CK^{-1}C .
$$
Indeed the eliminated block before inversion dominates $\delta I+QWP C^{-1} PWQ$ by positivity of $\tau H+W$. This proves the bound by square completion. In the replay replace the last product by $X^*C+CX-X^*KX$ for an approximate solution $KX=C$. Use the full equilateral image Gram of the tall pre-crossing proof with omitted coefficient pair $(-rI,\sigma I)$, not $(rI,\sigma I)$; the sign reversal of the spin in the finite block is made separately. The matrix lower test uses a rounded inverse Cholesky factor as congruence and exact strict positive diagonal dominance.

## 3. Dual residuals on the full sector

As in the companion note, work on $|x|<y<1$ with $k=9/(4\pi^2)$,
$$
 A=k\left(-(1-r)\partial_{xx}-(1+r)\partial_{yy}/3+
             2\sigma\partial_{xy}/\sqrt3\right).
$$
For a polynomial $F$ take $D(F)=\sqrt{14}\|\mathcal P_y F\|$, where $\mathcal P_y$ is the vertical primitive with zero mean on $|x|<y<1$. It bounds both $\|A^{-1/2}F\|$ and $\|A_0^{-1/2}F\|$: square completion leaves coefficient
$$
 \frac{k}3\left(1+r-\frac{\sigma^2}{1-r}\right)\ge
 \frac{k}3\left(1+r-\frac{r^2}{3(1-r)}\right)>1/14
$$
by concavity and the two endpoints. Use integration by parts against the zero-boundary test as in the broad flux wall proof. Opposite parities are orthogonal in the primitive norm. The same elementary planar forms give
$$
 \sigma<.382,\qquad \sigma_r\le.578,\qquad A\ge.49 A_0,\qquad
 \|A_0^{-1/2}UA_0^{-1/2}\|<1.34,\qquad
 \|A^{-1/2}A_r A^{-1/2}\|<4.9.
$$
Here $\sigma_r=\sqrt{w/3}$, and the last three bounds use respectively $1-\sigma/\sqrt{1-r^2}$, $1/\sqrt{1-r^2}$, and $\sqrt{4/3}/(1-.66\sqrt{4/3})$.

Take trial $u=p+\sigma q$ and trial level $a$ for each target. The assigned parities of $p$ are even, odd, even respectively; $q$ has opposite parity. Write
$$
 B=(A-a)u=P_0+\sigma Q_0,\quad
 P_0=(A_0-a)p+zUq,\quad Q_0=(A_0-a)q+Up,\quad
 g=\langle B,u\rangle,\quad n_0=|\|u\|^2-1|.
$$
The exact polynomial comparisons give the following strict upper bounds; the norm on $p,q$ is ordinary $L^2$, and that on residuals is $D$. Derivative entries mean norms of the derivatives.
$$
 \begin{array}{c|ccc}
 &\text{value}&\partial_r&\partial_w\\\hline
 p&1.01&4.1&.32\\ q&1.4&9.4&.74\\
 P_0\ (1,2)&.00091&.0125&.00062\\ Q_0\ (1,2)&.0021&.027&.0011\\
 P_0\ (3)&.00194&.0202&.0015\\ Q_0\ (3)&.004&.0472&.00282\\
 |g|\ (1,2)&2.2\cdot10^{-8}&2.6\cdot10^{-6}&3.5\cdot10^{-7}\\
 |g|\ (3)&6.3\cdot10^{-6}&.00125&.000071\\
 |a|&-&10.8&.8
 \end{array}
$$
Also $n_0<10^{-7}$ for the first two, $n_0<.000061$ for the third, and
$$
 2.48<a_1<2.82,\qquad4.36<a_2<5.63,\qquad6.28<a_3<7.32,\qquad
 12 a_3<11\ell.                                                         \tag{4}
$$

## 4. Isolation and wall-opposite denominators

Let $\delta=D(B)\le(D(P_0)^2+.382^2D(Q_0)^2)^{1/2}$, strictly below $.001214$ for the first two and $.00247$ for the third. Each interval $a\pm.01$ must contain spectrum: otherwise $\delta^2\ge .01^2\|u\|^2/(a+.01)$ by spectral expansion. The three intervals are disjoint and lie below (3) by (4), so they identify the three simple levels in order. At the wall the same test in each target's assigned parity identifies that parity. In particular $\lambda_1>2.47$ throughout.

At the current point $\mu/|\mu-a|\le C$ on all nontarget levels of $A$, with $C=10.1$ for the first two and $12$ for the third. For the higher levels the third bound uses $12a_3<11\ell$, not the separate global minimum of $\ell$. At the current $\lambda$, all wall levels $\mu$ of $A_0$ of **opposite** parity satisfy
$$
 \mu/|\mu-\lambda|<10.1 .                                               \tag{5}
$$
For the first three wall levels use the same brackets (4) with $\pm.01$; the tight comparison is $6.27/(6.27-5.64)<10.1$. For the fourth and above put $b=10.6-4r\le8.6$. The wall bound is $\mu>b$. Since $\ell\le b-.275$, (4) gives $\lambda_3<11(b-.275)/12+.01<.9b$. This proves (5) even though we are comparing spectra at different shears.

With $e=\phi-u$ for the aligned normalized exact eigenfunction, $d=|\lambda-a|$, put $E=\|e\|$, $\eta=\|A^{1/2}e\|$, $\eta_0=\|A_0^{1/2}e\|$ and $O=\|A_0^{1/2} e_-\|/\sigma$ for the opposite component $e_-$. The same spectral projection argument as in the tall sector gives
$$
 \begin{aligned}
 e_*&=C\delta/\sqrt{2.47},\qquad \xi=.51(n_0+e_*^2),\\
 E&\le\sqrt{e_*^2+\xi^2},\quad \eta\le\sqrt{C^2\delta^2+8\xi^2},\quad\eta_0\le\eta/.7,\qquad
 d\le1.011(|g|+C\delta^2),\\
 O&\le10.1(1.34\eta_0+.64d\|q\|+D(Q_0)).
 \end{aligned}
$$
Indeed the nontarget squared mass is at most $e_*^2$, the nontarget energy at most $C^2\delta^2$, and the target coefficient has square at least $.99$. For the last inequality apply (5) to
$(A_0-\lambda)e_-/\sigma=-Ue_++(\lambda-a)q-Q_0$.
Substitution gives strict bounds
$$
 \begin{array}{c|ccccc}
 & E&\eta&\eta_0&d&O\\\hline
 1,2&.0079&.0123&.0176&.000016&.26\\
 3&.019&.0297&.0425&.000081&.62
 \end{array}                                                            \tag{6}
$$

## 5. Derivative control and signs

Use the exact paired identity for either derivative:
$$
 (\lambda-a)'=g'-2(\lambda-a)\langle\phi,u'\rangle+
              2\langle e,B'\rangle+\langle e,(A'-a')e\rangle .
$$
It follows by differentiating $g$ and substituting $(A-a)e=(\lambda-a)\phi-B$. Write $p_r,q_r,P_r,Q_r$ etc. below for the corresponding norm bounds of §3. The two error estimates are
$$
 \begin{aligned}
 |(\lambda-a)_r|\le{}& |g_r|+2d(p_r+.578q+.382q_r)
 +2\eta(P_r+.578Q+.382 Q_r)+4.9\eta^2+10.8 E^2,\\
 |(\lambda-a)_z|\le{}&
 12[|g_w|+2d(p_w+.382q_w)+2\eta(P_w+.382Q_w)+.8E^2]\\
 &+d q(q+.64O)+OQ+1.34\eta_0 O .
 \end{aligned}
$$
Here $u_z=(3/r^2)(p_w+\sigma q_w)+q/(2\sigma)$ and similarly for $B$. The singular terms pair only with the opposite component, with $\|\phi_-\|/\sigma\le q+.64O$. These identities hold first for $\sigma>0$ and extend as bounds by even analytic quotient at zero. From (6) the respective errors are below $.00229,.00786$ for levels 1 and 2 and $.0133,.0454$ for level 3.

Let $X_i=a_{ir}/a_i,\ Z_i=3a_{iw}/(r^2 a_i)$. The exact tests on cleared positive denominators give
$$
 \begin{gathered}
 |X_i|,|Z_i|<2,\qquad |X_i-X_j|<1.3,\quad |Z_i-Z_j|<1,\\
 \mathcal D=(X_2-X_1)(Z_3-Z_1)-(X_3-X_1)(Z_2-Z_1)<-.07,\\
 X_1-X_2>.30,\quad Z_1-Z_2>.30,\quad X_3-X_1<.14,\\
 X_3-X_1>1.22(X_2-X_1),\qquad(a_1-.01)(a_3-.01)^4>(a_2+.01)^5,\\
 2r(1+w/3)(Z_1-Z_2)-(X_1-X_2)>.015.
 \end{gathered}                                                        \tag{7}
$$
The errors of $X_i,Z_i$ as logarithmic derivatives are at most the corresponding derivative errors plus $2d$, divided by the lower bound on $\lambda_i$. Thus they are below $.001,.0033$ for the first two and below $.0025,.008$ for all. Expanding the determinant with first column 1, its error is less than
$3(.0025+1.305\cdot.008)<.04$. This proves the determinant in (2). The last line of (7) loses at most $1.76\cdot.0066+.002<.015$, and $\partial_w r|_\rho=-r/(6+2w)$ gives exactly the fixed-polar-radius sign in (2), as $c$ increases with $w$.

For the radial tests, the true $(\log R)_r<-.298$ and $(\log S)_r<.145$. Since $\sqrt{S/R}<1.31$ by (4), these give $T_r<0$. Also $\log S/\log R>5/4$ by (7), and the true $(\log S)_r-(5/4)(\log R)_r$ is positive: the trial margin is greater than $.03\cdot.30=.009$ whereas the derivative loss is at most $.0025+.001+1.25\cdot.002=.006$. Thus $(P_{\log})_r>0$.

## 7. Replay details

The standalone triangle_broad_sector_extension.py uses Python, NumPy, assertions enabled, preferably OPENBLAS_NUM_THREADS=1. The equilateral products through 200, paired correction method, and integer-ball and tensor Bernstein rules are as in the pre-crossing and sector proofs. For the polynomial trials take the bubble basis of the vertical flux wall proof through degree 16 (153 normalized functions), using that proof's vertical mean-free primitive Gram for **all** monomials through degree 19. Use scale $2^{320}$; all initial trigonometric enclosures are valid at this scale by the same 100-term Machin bounds. Energy matrices and primitive Grams use the exact raw monomial products and integer square-root normalizations of the vertical flux wall note. All tests use outward integer bounds. For the trial generation use the Chebyshev tensor roots of orders 9 and 7 on $r=.58+.08x,\ w=.5+.5v$ with assigned parity and alignment against the central Ritz frame at $(.58,0)$; divide opposite components by the nonzero sample shear, interpolate, round coefficients to denominator $2^{42}$, and project assigned parities exactly. No interpolation accuracy assumption is used. Norm controls for derivatives use adjacent control differences times the degree divided by $.16$ or $1$, respectively. In (7) products are formed before tensor Bernstein conversion, including the determinant with columns $a,a_r,a_w$ compared to $-.07(r^2/3)a_1a_2a_3$. The exact replay compares full polynomials over the continuous rectangle, not sampled shapes.

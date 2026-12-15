# A trans-seam bridge and the connected-boundary lemma

Geometric comparison plus a regional spectral verification with exact-arithmetic assistance. The connected-boundary lemma is abstract. The application has a current unconditional cutoff and a **separate conditional rule** for attaching any longer verified tall arc. It does not exclude partners outside the certified region.

## 2. The trans-seam spectral estimate

In the broad chart put $r=\rho\cos\psi,\ t=\tan\psi,\ \sigma=rt$ and $A=H-rV+\sigma U$ in the sector notes' equilateral units. In the whole rectangle
$$
 \boxed{\quad .45\le r\le.66,\qquad .57\le t\le.71 \quad}                    \tag{1}
$$
the first three levels are simple and
$$
 (\log R)_r<-.39,\quad(\log R)_t<-.089,\quad
 \det D_{r,t}(\log R,\log S)<-.010,\quad
 (\log R)_t|_{\rho}<0 .                                                      \tag{2}
$$
Here the first derivatives without a subscript after a vertical bar hold the other rectangle coordinate fixed. These are the desired signs in the broad chart **past** $t=1/\sqrt3$; the change from $(\rho,\psi)$ to $(r,t)$ has positive determinant. The last sign of (2) is recorded separately and is not needed by §1.

Write $k=9/(4\pi^2)$ and use the triangle $|x|<y<1$ as in the broad continuation:
$$
 A=k\left(-(1-r)\partial_{xx}-(1+r)\partial_{yy}/3+
           2rt\,\partial_{xy}/\sqrt3\right).
$$
On (1), with $\beta=\sqrt{1+.71^2}$,
$$
 \frac{k}3\left(1+r-\frac{r^2 t^2}{1-r}\right)>1/14,\qquad
 \|A^{-1/2}A_r A^{-1/2}\|\le\frac{\beta}{1-.66\beta}<6.6,\qquad
 \|A^{-1/2}A_t A^{-1/2}\|\le\frac{.66}{1-.66\beta}<3.5 .
$$
The first inequality uses concavity at $t=.71$ and the two radial endpoints. The derivative bounds follow from the cometric form relative to $H$. As in the broad continuation, $D(B)=\sqrt{14}\|\mathcal P_y B\|$, using a vertical primitive with zero mean on $|x|<y<1$, therefore dominates $\|A^{-1/2}B\|$. No reflection splitting is needed away from the walls.

Use the affine fourth-level barrier
$$
 \lambda_4>\ell=12.8-6r-5\sigma.
$$
The comparison is on the **full** space. Take the same three columns $L$ throughout, proposed by the central low Ritz frame at $(r,\sigma)=(.56,.36)$ rounded to denominator $2^{36}$. The four vertices $r=.45,.66$ and $\sigma=.57r,.71r$ pass the exact positive-definiteness test for $A+100LL^*-\ell$ by the same energy-$200$ Schur inequality as in §2 of the broad continuation. In detail, $P$ retains those modes, $Q=I-P$, $W=-rV+\sigma U$, $\tau=(1+\lfloor 10^4\sqrt{r^2+\sigma^2}\rfloor)/10^4$, $\delta_*=(1-\tau)200-\ell>0$, $C=P(\tau H+W)P$, $K=C+PWQWP/\delta_*$. Positivity of $\tau H+W$ makes the eliminated block at least $\delta_* I+QWP C^{-1}PWQ$, so the retained Schur complement dominates
$$
 (1-\tau)H_P-\ell+100LL^*+CK^{-1}C .
$$
Use $CK^{-1}C\ge X^*C+CX-X^*KX$ and test the latter lower bound by a proposed congruence and exact strict positive diagonal dominance. Affinity in $(r,\sigma)$ and restriction to $\ker L^*$ finish the barrier.

## 3. Single-slab residuals and sign transfer

For trial levels $a_i$ and trial functions $u_i$, all polynomials in $(r,t)$, write $B=(A-a)u,\ g=\langle B,u\rangle,\ n_0=|\|u\|^2-1|$ suppressing the level. The exact polynomial verification gives the following strict bounds; $B$ uses the norm $D$ while $u$ uses $L^2$. Derivative entries use norms of the indicated derivatives.
$$
\begin{array}{c|rrr}
 &\text{value}&\partial_r&\partial_t\\\hline
 u\ (1,2)&1.01&3.2&1.45\\
 B\ (1,2)&.00130&.022&.0036\\
 |g|\ (1,2)&7\cdot10^{-9}&1.4\cdot10^{-6}&7\cdot10^{-7}\\
 |a|\ (1,2)&-&8.3&2.8\\
 u\ (3)&1.06&12.1&3.55\\
 B\ (3)&.00103&.082&.013\\
 |g|\ (3)&.00005&.00683&.00158\\
 |a|\ (3)&-&14.3&4.3
\end{array}
$$
Also $n_0<6\cdot10^{-8}$ for levels 1 and 2, $n_0<.00247$ for level 3, and
$$
\begin{gathered}
2.38<a_1<2.80,\qquad4.04<a_2<5.54,\qquad5.81<a_3<7.37,\\
a_2-a_1>1.65,\quad a_3-a_2>1.77,\quad 17a_3<16\ell .
\end{gathered}                                                             \tag{3}
$$
At the current point all three intervals $a_i\pm.01$ must contain spectrum since otherwise $D(B)^2\ge .01^2\|u\|^2/(a_i+.01)$. They are disjoint and lie below $\ell$, giving three simple levels, in order. On all nontarget levels $\mu$, the bound $\mu/|\mu-a|\le C$ holds with $C=4.3$ for the first two targets, $17$ for the third. Use the **pointwise** trial gaps in (3) minus $.01$ for the other two low levels, and $17a_3<16\ell$ for the upper tail at the third. At the first two targets the ratio on higher levels decreases in $\mu$.

For the aligned normalized eigenfunction $\phi$, put $E=\|\phi-u\|,\ \eta=\|A^{1/2}(\phi-u)\|,\ d=|\lambda-a|$. As in the broad continuation, spectral projection gives
$$
 e_*=\frac{CD(B)}{\sqrt{2.37}},\qquad \xi=.51(n_0+e_*^2),\qquad
 E^2\le e_*^2+\xi^2,\quad\eta^2\le C^2D(B)^2+8\xi^2,\quad
 d\le1.011(|g|+CD(B)^2).
$$
Indeed the squared target coefficient is at least $1-n_0-e_*^2>.99$. With primes in either direction the exact paired residual identity
$$
 (\lambda-a)'=g'-2(\lambda-a)\langle\phi,u'\rangle+
              2\langle \phi-u,B'\rangle+\langle\phi-u,(A'-a')(\phi-u)\rangle
$$
therefore bounds the derivative error by
$$
 |g'|+2d\|u'\|+2\eta D(B')+\gamma\eta^2+|a'|E^2 ,
\qquad\gamma=6.6,\ 3.5
$$
respectively. This uses the full trial and its derivative, without dividing by a shear.

Let $X_i=a_{ir}/a_i$, $Z_i=a_{it}/a_i$. The exact cleared polynomial tests give
$$
\begin{gathered}
 |X_i|<2.5,\quad |Z_i|<1,\quad |X_i-X_j|<1.5,\quad |Z_i-Z_j|<.4,\\
 (X_2-X_1)(Z_3-Z_1)-(X_3-X_1)(Z_2-Z_1)<-.014,\\
 X_1-X_2>.4,\qquad Z_1-Z_2>.09,\qquad
 (1+t^2)(Z_1-Z_2)-rt(X_1-X_2)>.003 .
\end{gathered}                                                            \tag{4}
$$
Substitution gives the following strict upper bounds, with the log errors obtained by dividing the respective derivative error plus $2.5d$ or $d$ by the lower bound on the true level:
$$
\begin{array}{c|ccccc}
 & d & |(\lambda-a)_r| & |(\lambda-a)_t| & |(\log\lambda)_r-X_i|& |(\log\lambda)_t-Z_i|\\\hline
 1,2 & .0000074&.00062&.00021&.00030&.00011\\
 3   & .000069&.0155&.00423&.0028&.00080
\end{array}
$$
Expanding the determinant with first column $1$, the loss is at most
$$
 .4\cdot.0034+1.504\cdot.00102<.003.
$$
Likewise the last expression in (4) loses at most $(1+.71^2)\cdot.00022+.66\cdot.71\cdot.00060<.001$. Since $\partial_t r|_\rho=-rt/(1+t^2)$ this proves all of (2).

The standalone triangle_trans_seam.py uses the earlier exact Schur Gram, vertical primitive, integer-ball and tensor Bernstein machinery, with scale $2^{320}$. Use the normalized bubble basis through degree 16 as in the broad continuation; the full residual is in the monomials through degree 19. Interpolate trial Ritz vectors directly (no parity projection) at Chebyshev roots of orders 12 and 7 for $r=.555+.105x,\ t=.64+.07v$ with signs proposed by the central frame and coefficients rounded to denominator $2^{42}$. All polynomial inequalities are evaluated after rounding on the full rectangle; no sample or interpolation accuracy is assumed. The two derivative scales on Bernstein control differences are degree divided by $.21$ and $.14$. The script's variable w denotes $t$ here, not the squared shear of the wall charts. Assertions must be enabled, preferably with OPENBLAS_NUM_THREADS=1.

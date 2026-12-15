# Three-halves continuation on the tall side: a signed angular defect

Regional result with substantive exact-arithmetic assistance. This uses the three-even-mode framework of the eight-fifths tall proof and the tensor flux of the tilted broad proof. The new feature is a cancellation in the signed angular column: only the middle level needs an upper bound on the opposite-parity energy. This is not a result on the complementary broad side.

## 1. Domain

In the same tall coordinates as the eight-fifths note take
$$
 \boxed{\quad .88\le s\le.93,\qquad 0\le w\le2/3,\qquad r=s-.132w.\quad}        \tag{1}
$$
All three levels are simple throughout (1). We prove
$$
 (\log R)_s<-.99,\qquad
 \det D_{s,w}(\log R,\log S)>.011,\qquad R(.93,w)<3/2.                         \tag{2}
$$
As before the last argument pair is $(s,w)$. Since the inner edge $.88-.132w$ is no larger than the previous $.88-.12w$, this gives all radii through the new outer edge in the same tall sector. At $w=2/3$ the outer value $r_t=.842$ maps to $r_b=.842(1+\sqrt{2/3})/2$ on the broad side. Any matching broad proof through $w_b=((3-\sqrt{2/3})/(1+\sqrt{2/3}))^2$ with strict orientation and $R<3/2$ on the outer edge joins by the spectral-level ceiling argument from the eight-fifths assembly, provided its own radial intervals overlap the earlier broad coverage on every ray.

## 2. A signed calculation for simple levels

Retain the notation
$$
 A=A_0+\sigma U,\quad A_0=H+rV,\quad \sigma=r\sqrt{w/3},\qquad
 u=p+\sigma q,\quad B=(A-a)u=P+\sigma Q,\quad g=\langle B,u\rangle ,
$$
where $p,P$ are even and $q,Q$ odd under $x\mapsto-x$. Let $\phi$ be the aligned unit eigenvector for the target $\lambda$, $e=\phi-u$, $l=\lambda-a$. Subscripts $+,-$ indicate parity, not projections onto spectral levels. The paired identity of the earlier proofs is
$$
 l'=g'-2l\langle\phi,u'\rangle+2\langle e,B'\rangle+
                   \langle e,(A'-a')e\rangle .                              \tag{3}
$$
In the $w$ derivative write
$$
 \sigma_w=-.132\sigma_s+\frac{r^2}{6\sigma},\qquad
 A_w=-.132 A_s+\frac{r^2}{6\sigma}U .
$$
Do not split the scalar polynomial $g_w$. The terms proportional to $1/\sigma$ in the remainder of (3) are exactly
$$
 \frac{r^2}{3\sigma}
 \left[\langle e_-,Q+U e_+\rangle-l\langle\phi_-,q\rangle\right]
 =
 -\frac{r^2}{3}
 \left[\left\langle\frac{e_-}{\sigma},(A_0-\lambda)\frac{e_-}{\sigma}\right\rangle
 +l\|q\|^2\right].                                                          \tag{4}
$$
Indeed $(A_0-\lambda)e_-=-\sigma(Q+Ue_+-lq)$ and $\phi_-=e_-+\sigma q$. This calculation works for positive shear; limits extend to zero by simplicity and reflection. In this sector $A_0-\lambda$ is positive on odd vectors for all three targets. Denote the first quantity in square brackets on the right by $T\ge0$.

For the true radial logs $\widehat X_i=(\log\lambda_i)_s$ the strict order $\widehat X_1>\widehat X_2>\widehat X_3$ will hold. In the determinant with columns $1,\widehat X,\widehat Z$, where $\widehat Z_i=(\log\lambda_i)_w$, the multipliers of the three $\widehat Z_i$ are then negative, positive, negative. Consequently the terms $-r^2 T/(3\lambda)$ in rows 1 and 3 **help** the desired sign, directly of their size. Only the second row requires control of $T$ from above.

## 3. Operator bounds and the weighted tensor

The exact replay triangle_tall_three_halves.py uses the same common penalty argument as in the tall eight-fifths note, now through equilateral energy 300. For $u=.88,.93$, $t=.472$, test the degree-six control triples $(u,r_j,\sigma_j)$ of the cubic parameter curve:
$$
 r_j=u-.396 t^2\binom j2/15,\qquad
 \sigma_j=utj/6-.396t^3\binom j3/20,\qquad j=0,\ldots,6.
$$
Take the three penalty columns at $(r,\sigma)=(.88,.22)$ and coefficient 150. The upward rounding of $\sqrt{r_j^2+\sigma_j^2}$ now uses denominator $3\cdot 10^{13}$. The same odd-restricted test with no penalty is made at $r=.792,.93$ on the zero-shear wall. Convex interpolation gives
$$
 \lambda_4(A)>\ell=5.9-29(s-.88),\qquad \lambda_{1,\mathrm{odd}}(A_0)>6.05.       \tag{5}
$$
The retained matrix and exact tail Gram formulas are unchanged: for energy through 300 the difference and sum frequencies satisfy $|k|\le72, |l|\le42$ in the code's trigonometric notation; the same $10^{22}/2^{390}$ entry radius covers these frequencies by the earlier bounds.

The controls give $\rho<.939,\ \sigma^2<.75^2(1-r^2)$ and the coefficient matrix $M$ of $A$ satisfies $M\ge D_0=\operatorname{diag}(1/10,1/320)$. Use $9/(4\pi^2)>.2279$ as before. Thus
$$
 \|A^{-1/2}A_s A^{-1/2}\|<18.5,\qquad
 \|A_0^{-1/2}U A_0^{-1/2}\|<2.73 .
$$
In fact the two bounds are immediate from $\sqrt{11/9}/(1-.939)$ and $1/\sqrt{1-.93^2}$. We have $\sigma<.398$ by monotonicity in $w$, $\sigma_s<.472$ and $r^2/3<.289$.

For the dual norm use the same divergence lift as in the eight-fifths note but with $D(F)^2=10(\|f_x\|^2+32\|f_y\|^2)$. For the second inverse norm use the tilted broad proof's symmetric tensor lift, now with
$$
 \Gamma(F)^2=100(\|\mathcal T_{11}\|^2+64\|\mathcal T_{12}\|^2+
                                      1024\|\mathcal T_{22}\|^2).
$$
Indeed the norm is $\|D_0^{-1/2}\mathcal T D_0^{-1/2}\|$ and bounds $\|A^{-1}F\|$ by double integration by parts: the dual Hessian norm $\|D_0^{1/2}D^2 v D_0^{1/2}\|$ is at most $\|M^{1/2}D^2 v M^{1/2}\|\le\|Av\|$ by $M\otimes M\ge D_0\otimes D_0$ and the affine Miranda–Talenti inequality. All normal-normal traces vanish as in the tilted broad proof. These are fixed linear lifts and both norms are parity-orthogonal. In the raw tensor Gram the mixed row is $2\mathcal T_{12}$, so the code uses the anisotropy variable $32$ with weights $1,32/2,32^2$ on the two diagonal and the doubled mixed entries in order $11,12,22$.

## 4. Exact polynomial inputs and spectral transfer

Use Jacobi bubbles through degree 16, the same curl and symmetrized-curl corrections and integer-ball scale $2^{390}$ as in the previous notes. Chebyshev roots in $s=.905+.025x,\ w=(1+v)/3$ propose bidegree $(10,12)$ trials aligned with the axial eigenvectors at $.905$, rounded to denominator $2^{42}$ and parity projected. All estimates use Bernstein controls on the **entire** rectangle. Power derivatives have factors $40,3$ and Bernstein differences use degree times $20,3/2$. Enable assertions and preferably set OPENBLAS_NUM_THREADS=1.

The exact upper controls are (value, $s$ derivative, $w$ derivative), using ordinary norms on $p,q$, $D$ on $P,Q$, then $\Gamma$ on the residual values:
$$
 \begin{array}{c|ccc}
 &1&2&3\\\hline
 p&(1.01,4.64,.43)&(1.01,9.1,.64)&(1.01,13.1,.77)\\
 q&(.58,5.2,.47)&(.99,10.3,.76)&(1.4,18,1.02)\\
 P&(.0071,.13,.019)&(.0058,.106,.022)&(.0031,.116,.025)\\
 Q&(.0178,.325,.092)&(.0152,.285,.093)&(.0104,.33,.08)\\
 \Gamma(P)&.00057&.00047&.00037\\
 \Gamma(Q)&.00146&.00128&.00099\\
 (|a_s|,|a_w|)&(4.55,.15)&(12.2,.32)&(21,.45)
 \end{array}
$$
Again $|g|<10^{-8}$, $|g_s|,|g_w|<10^{-6}$ and $n_0=|\|u\|^2-1|<2\cdot10^{-7}$. Writing $a,b,c$ for the three trial levels gives
$$
 \begin{gathered}
 1.97<a<2.23,\qquad 2.93<b<3.56,\qquad 3.94<c<4.96,\quad b-a,\ c-b>.9,\\
 12c<11\ell,\qquad 33a<23(b-.03),\qquad 44b<34(c-.03).
 \end{gathered}                                                              \tag{6}
$$
Use $\delta^2=P^2+.398^2 Q^2,\ \gamma^2=\Gamma(P)^2+.398^2\Gamma(Q)^2$ with the displayed norm bounds. As before $\delta^2<.03^2(1-n_0)/(a+.03)$ shows that each trial level sees spectrum within $.03$. These intervals are disjoint and below (5), proving simplicity, odd-wall positivity of $A_0-\lambda$, and bounds $C=3.3,4.4,12$ for the three nontarget multipliers $\mu/|\mu-a|$ by (6). The first level of both $A$ and $A_0$ exceeds $1.94$ by the interval estimate and reflection.

Use the two-norm transfer (5) of the tilted broad proof with $E=\|e\|,\eta=\|e\|_A,\ d=|l|$:
$$
 \xi=.51(n_0+C^2\gamma^2),\qquad E^2\le C^2\gamma^2+\xi^2,\qquad
 \eta^2\le\delta^2+a(C^2+C)\gamma^2+7\xi^2,\qquad
 d\le1.011(|g|+\delta^2+aC\gamma^2).
$$
Indeed the target level is below 7 and the aligned squared overlap exceeds $.99$. On row 2 the opposite multiplier is below $6.05/(6.05-3.59)<2.6$. In addition,
$$
 \|e_+\|_{A_0}\le\frac{\eta}{\sqrt{1-.75^2}}<1.52\,\eta .
$$
To see this, bound the $A$ cross term below by $-2(.75)\|e_+\|_{A_0}\|e_-\|_{A_0}$ and complete the square in the odd norm. The odd equation in §2 now gives on **row 2**
$$
 T\le 2.6\left(2.73\cdot1.52\,\eta+.72 d q+ Q\right)^2 ,
$$
by pairing its right-hand side with the odd inverse of $A_0-\lambda$ in $A_0$ duality. Here $1/\sqrt{1.94}<.72$.

## 5. Signed transfer of orientation

Apply the radial derivative comparison of the eight-fifths note with the new constants. For angular derivatives let $W_i$ mean an upper bound for $l_w$ on rows 1 and 3 and an upper bound for $-l_w$ on row 2. By (3)–(4) valid choices are
$$
\begin{aligned}
 |l_s|\le{}&|g_s|+2d\sqrt{p_s^2+(.472q+.398q_s)^2}
 +2\eta\sqrt{P_s^2+(.472Q+.398Q_s)^2}+18.5\eta^2+|a_s|E^2,\\
 W_i={}&|g_w|+2d\sqrt{p_w^2+(.132\cdot.472q+.398q_w)^2}
 +2\eta\sqrt{P_w^2+(.132\cdot.472Q+.398Q_w)^2}\\
 &+.132\cdot18.5\eta^2+|a_w|E^2
 +.289\big[d q^2+\mathbf1_{i=2}\,T_{\rm upper}\big].
\end{aligned}
$$
All quantities on the right are now scalar upper estimates, using $T_{\rm upper}$ only in the middle row.

The polynomial tests for $X_i=(\log a_i)_s,\ Z_i=(\log a_i)_w$ give
$$
\begin{gathered}
 |X_i|<6,\quad |Z_i|<.15,\quad |X_i-X_j|<3.2,\quad |Z_i-Z_j|<.1,\\
 X_1-X_2>1,\qquad X_2-X_3>.55,\qquad
 (X_2-X_1)(Z_3-Z_1)-(X_3-X_1)(Z_2-Z_1)>.022,\qquad
 3a-2b>.04\quad\text{on }s=.93 .
\end{gathered}
$$
Direct substitution of the §4 constants yields
$$
 \begin{array}{c|ccccc}
 i&d&|l_s|&W_i&|\widehat X_i-X_i|&
 (-1)^{i-1}(\widehat Z_i-Z_i)\ \text{upper}\\\hline
 1&.000108&.0077&.0014&.0044&.0008\\
 2&.000080&.0073&.0040&.0028&.0015\\
 3&.000046&.0128&.0021&.0035&.0006
 \end{array}
$$
The logarithmic losses include $6d$ or $.15d$ in the numerator and use the trial lower bound minus $.03$ in the denominator. The radial estimates preserve strict ordering of the three true $\widehat X_i$. In the determinant with columns $1,X,Z$ perturb the radial column first: this costs at most $.1\cdot.0107$. The true radial differences are below $3.21$, and the three multiplier signs of §2 make the **one-sided** error bounds sufficient on the angular column, costing at most $3.21\cdot.0029$. The total is less than $.011$. Finally the edge inequality survives with margin above $.039$. This proves (2).

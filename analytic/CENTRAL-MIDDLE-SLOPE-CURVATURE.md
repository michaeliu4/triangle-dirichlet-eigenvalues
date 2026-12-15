# Antisymmetric square gap and a uniform finite-aperture middle-slope theorem

The gap and the spectral window are analytic. The final continuous-domain projection estimate is **computer-assisted**, not a conceptual proof of the whole triangle problem. This note extends the method in `FINITE-POINTED-CAP-CURVATURE.md` to the opposite side of its $m=1$ boundary, where the natural closed-cap coercivity is supplied by a different argument. Use also the polar coordinate and order-derivative identities of `thin_compact_outer_cap.md` §4.

## 1. Result

On a triangle with longest side 1 and apex $(a,h)$, set $b=1-a$, $a\ge b$, $R=\lambda_2/\lambda_1$, $S=\lambda_3/\lambda_1$,
$$
 \alpha=\arctan(h/a),\qquad m=(ab-h^2)/h.
$$
Throughout the **entire** sector
$$
 .35\le m\le 1,\qquad 0<\alpha\le .03765
$$
the first three levels are simple, and
$$
                 \det D_{\log\alpha,\log m}(\log R,\log S)<0 .
$$
This is positive orientation in $(h,a-b)$ coordinates: the change to $(\alpha,m)$ has negative determinant since $\partial_h\alpha>0,\partial_a\alpha<0,\partial_a m=(b-a)/h\le0,\partial_hm<0$. There is **no lower cutoff** on the aperture or on $R-1$. Since $2\arctan(.266^3)<.03765$, this covers the entire middle-slope remainder below the central fifteen chart of the $23/20$ proof. It does not by itself handle $m<.35$ or $m>1$.

Use $R_0=(a^2+h^2)^{1/2}$, $W=\lambda\alpha^2R_0^2/\pi^2$, $k_0=(2\pi^2)^{-1/3}$, $\sigma=m^{-1/3}$, $\chi=m\alpha$, $\kappa=k_0\sigma^2$, $Q=(W-1)/(2\kappa)$. The companion verifies (1) of the pointed-curvature note on the following four closed coefficient boxes, with physical use only at $\alpha>0$:
$$
 l\le\sigma\le u,\quad 0\le\chi\le c=.038/l^3,\quad 0\le Q\le q=.771/l^2,
 \qquad (l,u)\text{ consecutive in }(1,1.105,1.21,1.315,1.42).
$$
They obey
$$
 m\le1,\quad \alpha\le .038(1.105)^3<.052,\quad 1\le W<1.75,\quad
 2\kappa<1.50,\quad \sigma^6\chi \le .038\,u^6/l^3<.138 .
$$

## 2. Sample window

All three true $W$ values are in $(1,1.57)$. For the lower bound apply vertical Poincaré with $h=R_0\sin\alpha$. For the upper bound the sector about the left tip up to radius $R_0$ lies in the triangle since the outer boundary in polar strip coordinates $R_0\exp(\alpha v+i\alpha(1-y))$ is $v=g(y)$,
$$
 g(y)=-\alpha^{-1}\log(\cos(\alpha y)-m\sin(\alpha y))\ge0,\qquad 0<y<1 .
$$
Use the first angular sine and $x=-\nu\log(r/R_0)$, $\nu=\pi/\alpha>83$. The quotient for $W$ is $\int(f'^2+f^2)/\int e^{-2x/\nu}f^2$, decreasing in $\nu$. At $\nu=83$ use the five functions $x^i e^{-x/2}$, $1\le i\le5$. For $p=i+j$ the shifted matrix is
$$
 (p-2)!\big(ij+3p(p-1)/4\big)-\tfrac{157}{100}p!\,(83/85)^{p+1}.
$$
Its successive ordinary pivots by rational elimination belong to
$(-.424,-.423),(2.60,2.61),(-19.26,-19.25),(156,157),(-802,-801)$.
Thus the third value is strictly below $1.57$. As $.74\cdot.771>.57$ and $.35^{-1/3}<1.42$, all actual samples belong to the stated boxes.

## 3. Antisymmetric square lemma

In $0<x<y<1$ suppose $u$ has zero trace on $x=y$ and $y=1$, and at $x=0$ its trace $f$ belongs to $H^{1/2}_{00}(0,1)$ and has zero first sine coefficient. Then
$$
                  \int|\nabla u|^2\ge4\pi^2\int|u|^2.                \tag{A}
$$
Reflect oddly about $x=y$ into the square, giving traces $f,-f$ on $x=0,y=0$. Subtract the two separate trace lifts solving $(-\Delta-4\pi^2)w=0$. For the first lift use the normalized sines of index $n\ge2$ and factors $\sinh(d_n(1-x))/\sinh d_n$, $d_n=\pi\sqrt{n^2-4}$, interpreted as $1-x$ at $n=2$. For the second interchange coordinates and negate. The lifts converge in $H^1$ by the trace hypothesis. The remainder has zero boundary and is antisymmetric, so has floor $5\pi^2$ by the Dirichlet square series. It is orthogonal in the shifted form to the lifts. The lift sum has shifted energy
$$
  2\sum_{n\ge2} d_n\coth(d_n)|f_n|^2+
  2\sum_{n,j\ge2}\frac{2nj}{n^2+j^2-4}\overline{f_n}f_j ,
$$
with first multiplier $1$ at $n=2$. Indeed the outward derivative of each lift on the other lower edge gives the negative of the displayed cross matrix, and the minus sign of reflection reverses it. That matrix is positive semidefinite by integrating the rank-one Gram of $(\sqrt2\, n e^{-(n^2-2)t})_{n\ge2}$ over $t>0$, first on finite sums. This proves (A). It is essential here that the physical slant has zero trace, in contrast to the even reflection for a free slant.

For the cap $0<v<g(y)$ of the pointed-curvature form, homogeneous variations have just this high trace at $v=0$: matching to the left strip supplies $H^{1/2}_{00}$ and the prescribed first coefficient has zero variation. Since $g''>0$, $g(y)\le g(1)y$. Put $d=\chi+\alpha^2/2\le .039352$. The elementary inequalities for sine and cosine give
$$
 g(1)\le\frac{d}{\alpha}\left(1+\frac d{2(1-d)}\right)<1.048,
 \qquad e^{2\alpha g(1)}\le(1-d)^{-2}<.9606^{-2}.
$$
Extend by zero to $v<1.048y$ on the right, stretch $v=1.048x$, and apply (A). The homogeneous right kinetic form is at least
$$
 \frac{4\cdot.9606^2}{1.048^2}\,\pi^2\int e^{2\alpha v}|u|^2
 >3.35\pi^2\int e^{2\alpha v}|u|^2.
$$
The left strip contains only modes $n\ge2$ and has weighted floor $4\pi^2$. Thus the prescribed-trace form is coercive on the full window, no sample is a pole, and each eigenspace there is simple by the first-trace argument of the compact-cap note. That argument only uses coercivity here, not $m\ge1$.

## 4. Bounds in the paired-residual calculation

Keep the exact notation of the pointed-curvature note §§1–3: $v=g(r)$, $J=g'(r)/m$, $\rho=e^{2\alpha g(r)}$, $K=\sigma^6 J^{-1}u_r^2$, $V=J(u_y^2-\pi^2\rho u^2)$, $U=\pi^2J\rho u^2$ integrated in $y$ on the right, $\mathcal B$ the full divided form, $T=m\partial_m|_{\alpha,W}$, $A=\alpha\partial_\alpha|_{m,W}$. Everywhere in a box use
$$
                    D=\frac{2.35}{.742\,u^2},\qquad \delta=D-q ,
$$
where $u$ in this formula is the upper $\sigma$ endpoint. By §3 both parts of $\mathcal B$ dominate $\delta(-\mathcal B_Q)$, and $\mathcal B_0\le(D/\delta)\mathcal B$ on variations. Here $\mathcal B_0$ means $Q=0$.

The shape-form constants (2) in the pointed-curvature note still hold. For clarity,
$$
 \rho\le (1-.0394r)^{-2},\quad V\ge1.92rU,\quad 1\le J\le1.20 .
$$
The middle inequality follows from the transverse length $1-r$. With $a_0=\tan(\alpha r)/(m+\tan(\alpha r))$, $b_0=m\tan(\alpha r)/(1-m\tan(\alpha r))$, we have $0\le a_0\le.150r$, $0\le b_0\le.041r$, $.85\le L=1+b_0-a_0\le1.041$. The right density of $(T+1)\mathcal B$ is
$$
 -LK+LV-[2b_0+(W-1)(1+3b_0-a_0)]U .
$$
It is between $-1.041K-(W-1)U$ and $1.041 V$ by the moving transverse bound. Integrated, its absolute value is at most $(1.041+.75/2.35)\mathcal B_0$ on the right. Its $Q$ derivative costs at most $1.123(-\mathcal B_Q)$. The left part cancels. For $A$, one has $p=A\log J\le .193r$, $\ell=A\log\rho=2\chi rJ\le.092r$. Its density is $-pK+pV-[\ell+(W-1)(p+\ell)]U$. On the right this gives absolute bounds $.2\mathcal B_0$ and $.285(-\mathcal B_Q)$ for the form and its $Q$ derivative. On the left use $|2\alpha v e^{2\alpha v}|\le1/e$ and the high transverse bound, giving $W/(3e)$ and $2\kappa/(3e)$ relative to the left $\mathcal B_0$. For the latter $(2\kappa)D/(3e)<.30$. Hence the original coefficients $1.70,1.34,.55,.50$ in (3) remain valid with this new $D,\delta$.

For the dual test (4) round upwards to integers the weights
$$
 s_x=\frac{3.06\cdot3.35}{1.60 l^6},\qquad
 s_y=2.5(1+1.75/1.60),\qquad
 s_f=\frac5{9.86\cdot1.60},\qquad s_g=\frac{1.44}{l^3}.
$$
Indeed §3 gives the direct kinetic-to-shifted ratio $3.35/1.60$, and $\int U\le\mathcal B_R/1.60$. Use the original $.4,.4,.2$ shares for the right, and the same left trace estimate since $W<1.75$.

## 5. Changes to the all-mode verifier

Use the attached `triangle_central_curvature.py` with the **unchanged** `thin_pointed_curvature.cpp`. Other than the box coordinates and the constants above, the following details specify the changes to §§4–7 of the pointed-curvature verifier.

* The $Q$ jet factor is $2/(qj)$ at stage $j$. Right multipliers are retained through $n=13$ in $\chi r$, hence the residual mass uses spatial degree 31. The Chebyshev scale for the $n$th term is $(2c)^n$ times the original normalized interval $[0,1/2]$ power. The discarded $\sigma$ coefficients above degree 12 use $c^n$ in the derivative-weighted test, still $<10^{-11}$.
* Write $\eta=\sigma^6\ge1$ and $A_n(\eta)=[t^n]J_\eta(t)$ as in §5 there. The reciprocal and ordinary multiplier tails for $n\ge14$ are bounded termwise by $8.2 A_n(1)(.138)^n$ since $\eta\chi<.138$, $\eta<8.2$. For $J\rho$, the polynomial $A_{n+2}(\eta)/(1+\eta)$ has nonnegative coefficients and degree at most $\lfloor(n+1)/2\rfloor$: use the recurrence $\deg A_j\le\lceil j/2\rceil$ for $j\ge1$. Hence a safe term bound is $3(n+2)(n+1)A_{n+2}(1)(.052)^n/4$ using $\sqrt\eta\,\chi=\alpha<.052$ and $\sqrt\eta<3$. For either shape multiply by $n+3$ as before. These tails plus the preceding truncations are below $2\cdot10^{-9}$ raw and $5\cdot10^{-8}$ differentiated for all three multipliers. For example, sum the nonnegative recurrence through $n=28$, then use $A_j(1)\le 2^j$; successive majorant ratios after 28 are below $.30$. Multiply the last multiplier by the jet bound $9.87(2.04,1.50,0,0)$ of $\pi^2 W$.
* All closed-channel estimates still use $W\le2.04,\ \alpha/\pi<.032$; replace $.742$ by $1.50$ for its first $Q$ jet, including the differentiated inverse recurrence. In the order integral, the previous divided-$Q$ bounds for the log-sinhc remainder still hold since $(.052/.1)^4(1.50)^2<1$. The analytic Taylor tail bound also holds with $|W-1.5|\le.5$ and the same possible factor $1.50^2$. No extrapolation from $m\ge1$ is used.
* Scalar errors are propagated exactly as in the earlier verifier. It asserts each of the two homogeneous margins in (1) of the pointed-curvature note is $>1/100$ on every closed box. A pilot replay gave the following downward-shortened figures:
$$
 \begin{array}{c|cc}
 [l,u]&B(G_*)_Q-B_QG_*&-\det(Y,Y_Q,Y_{QQ}/2)\\ \hline
 [1,1.105]&.4484&.0263\\
 [1.105,1.21]&.5273&.0238\\
 [1.21,1.315]&.6768&.0160\\
 [1.315,1.42]&.9199&.1000
 \end{array}
$$

To replay in a directory containing the two source files, with assertions enabled:

```
OPENBLAS_NUM_THREADS=1 python3 triangle_central_curvature.py
```

Finally $B>0$ at $\alpha>0$ since $Z_Q<0$ by strict form monotonicity. Thus $G=G_*/B$ increases and $F=F_*/B$ is strictly concave as a function of $G$ on the whole sample window. The identity in §4 of the compact-cap note gives $4\chi\kappa^2\det(1,G_i,F_i)_{i=1}^3<0$ for the claimed Jacobian. The sign is obtained by comparing the **three actual levels**, not approximating their locations by Bessel poles.

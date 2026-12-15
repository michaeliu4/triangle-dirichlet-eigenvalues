# Finite-height orientation on a substantial thin wedge

This is a **computer-assisted estimate** to the conceptual collar proof. The spectral argument uses one continuous trial family on the entire parameter rectangle. No sampling of spectra or finite-dimensional truncation of the error space proves an inequality. The two code companions verify polynomial inequalities for the trial family by integer arithmetic and a trigonometric norming argument.

## 1. Statement and interpretation

Normalize the longest side to $1$, write $(a,h)$ for the apex and $b=1-a$. Put
$$
 s=a-b,\quad v=s^2,\quad \tau=(2h/\pi)^{2/3},\qquad
 R=\lambda_2/\lambda_1,\quad N=\lambda_3/\lambda_1.
$$
On the full wedge
$$
 \boxed{\qquad |s|\le1/2,\qquad 0<\tau\le1/6\qquad}                                   \tag{1}
$$
the map is regular in the quotient coordinates, with
$$
 \det D_{\tau,v}(\log R,\log N)>0.                                                    \tag{2}
$$
The derivative in $v$ is the smooth even derivative, including at the broad isosceles wall. In particular, using the independent global radial order for $R$, this proves strict angular order of $N$ on the **whole broad arc** $\tan\psi\ge\sqrt3/7$ of every fixed-$R$ contour with $1<R\le5/4$. It says nothing here about the remaining angular arc.

Indeed the physical-gap note proves that this arc lies in (1). In its equilateral notation let $\theta=\pi/6-\psi$, $d^2=\cos^2\theta+\delta^2\sin^2\theta$. Direct projection gives
$$
 h=\frac{\sqrt3\,\delta}{2d^2},\qquad
 |s|=\frac{\sqrt3(1-\delta^2)\cos\theta\sin\theta}{d^2}.
$$
On $0<\delta<1$, $0<\theta\le\pi/6$, $h$ increases in both variables, while $|s|$ increases in $\theta$ and decreases in $\delta$. The change $(\delta,\theta)\mapsto(\tau,v)$ is positively oriented, also in $\theta^2$ at the broad wall. Thus (2) gives the claimed direction, increasing in $\theta$ at fixed $R$.

## 2. Fixed rectangular arms

Use the physical-gap note's logarithmic arms after $z=l r$, $l=(1\pm s)/2$. The form and mass for the scaled level $\Lambda=(\lambda h^2/\pi^2-1)/\tau$ are
$$
 A=\sum_l\int_0^\infty \frac1l\|U_r+\tfrac{\tau}{2} D U\|^2
 +l\{\tau^{-1}\langle TU,U\rangle+V\|U\|^2\}\,dr,\qquad
 M=\sum_l l\int_0^\infty m\|U\|^2dr ,
$$
where the section norm is $L^2(0,1)$, $D=\eta\partial_\eta$, $T=-\pi^{-2}\partial_{\eta\eta}-1$, $m=e^{-\tau r}$, $V=(1-m)/\tau$. Both fields vanish at $\eta=0,1$ and have common trace at $r=0$. For each positive $\tau$ these are analytic forms with common energy domain locally, and $M$ is compact relative to $A$. The physical-gap theorem gives simplicity of the first three levels on (1), $\Lambda_1>1.57$, and
$$
 \Lambda_4>D_4=6.28(1+.35p+.08p^2),\qquad p=6.28\tau .
$$
For the last inequality use the lower bound $L(\min(\Lambda_4,10))>6.28$ there with $L(x)\le x/(1+.53\tau x)^{2/3}$ and $(1+.35p+.08p^2)^3\le[1+.53p(1+.35p+.08p^2)]^2$ (expand). Also $D_4<10$.

A dot denotes $\tau\partial_\tau$. For each of the first three levels let $z,Y$ be the real trial value and trial field specified in §7. Write
$$
 F=(A-zM)Y,\quad g=F(Y),\quad n=M(Y,Y)-1,\quad
 X_i=\frac{2(z_i+\dot z_i)}{1+\tau z_i},\qquad Z_i=\frac{(z_i)_v}{1+\tau z_i}.
$$
Use hats for the last two columns formed with the true scaled levels. Then the left side of (2) is $\tau/2$ times $\det(1,\widehat X,\widehat Z)$.

## 3. Two residual norms, including all transverse modes

Write sine channel $n$ for $\sqrt2\sin(n\pi\eta)$, and express $F$ as
$$
 F(U)=\sum_{l,n}\int_0^\infty P_{ln}(r)U_{ln}(r)\,dr
       +\sum_n B_n U_n(0).
$$
The same notation applies to a differentiated functional. Put
$$
 P_1^2=\sum_l l^{-1}\|P_{l1}\|^2,\quad
 P_j^2=\sum_l l^{-1}\sum_{n\ge2}\frac{\|P_{ln}\|^2}{n^j-1}\quad(j=2,4),
\quad
 B_2^{*2}=\sum_{n\ge2}\frac{B_n^2}{\sqrt{n^2-1}},\quad
 B_4^{*2}=\sum_{n\ge2}\frac{B_n^2}{n\sqrt{n^4-1}}.
$$
The following are upper bounds for $\|A^{-1/2}F\|$ (the energy dual norm) and $\|A^{-1}F\|_M$, respectively:
$$
 \Delta(F)=.90P_1+1.4|B_1|+.409P_2+.90B_2^*,\qquad
 \Gamma(F)=.72P_1+1.2|B_1|+.50P_4+.96B_4^*.                                      \tag{3}
$$

Here and below norms of unweighted fields without subscripts use $\sum_l l\int$; the inverse weight is denoted by $[-1]$. Indeed for $\|U\|_A=1$,
$$
 \|U\|^2\le\|U_\eta\|^2/\pi^2\le1/1.57+\tau<.90^2,\quad
 \|\sqrt T U\|\le\sqrt\tau,\quad
 \|U_r\|_{[-1]}\le1+(\pi/3)\sqrt{1/1.57+\tau}<1.94.
$$
For any channel weights $a_n,b_n\ge0$, integrating the derivative of $U_n^2$ on the two arms gives
$$
 \sum a_nb_n U_n(0)^2\le\|a U\|\ \|b U_r\|_{[-1]} .
$$
This gives the first inequality in (3), since $\sqrt{1.94\sqrt\tau}<.90$.

For the second take $A U=M f$ with $\|f\|_M=1$, so $\|U\|_A\le1/\sqrt{1.57}$. The physical PDE is $-h^2\Delta U/\pi^2=U+\tau f$. By the convex-domain Miranda–Talenti inequality, discarding only the pure horizontal second derivative,
$$
 \sum_l\int l\,m^{-1}\sum_n n^4 U_{ln}^2+
       \frac{2\tau}{\pi^2l}m^{-1}\|\partial_\eta(U_r+\tfrac{\tau}{2}DU)\|^2\,dr
 \le\|U+\tau f\|_M^2.
$$
The coefficients follow from the physical derivatives $\partial_x=\pm2(\partial_r+\tau D/2)/(\tau l\sqrt m)$ and $\partial_y=\partial_\eta/(h\sqrt m)$. Subtract $\|U\|_M^2$ to get $\|(\sqrt{n^4-1}\,U_n)\|\le\sqrt{\tau(2/1.57+\tau)}<.491$. Also
$$
 \|\partial_\eta U_r\|_{[-1]}/\pi\le
 \sqrt{1/1.57+\tau/2}+\frac\pi3\sqrt{4/3}(1/1.57+\tau)<1.83 .
$$
Indeed $\|\partial_\eta D U\|^2=\|\eta U_{\eta\eta}\|^2+|U_\eta(1)|^2\le(4/3)\|U_{\eta\eta}\|^2$ on each section, since $U_\eta(1)=\int\eta U_{\eta\eta}$. Now use the trace estimate with $a_n=\sqrt{n^4-1}, b_n=n$ to get the second inequality of (3). These arguments apply to weak solutions by convex polygon $H^2$ regularity and the displayed bounds, taking ordinary smooth-section identities by density.

## 4. Certified inputs

The common trial family has the following bounds on the entire rectangle, using only polynomial inequalities in §7–§9:
$$
\begin{gathered}
 1.59<z_1<2.10,\quad 3.50<z_2<4.95,\quad5<z_3<7.60,\\
 z_2>2.01z_1,\qquad z_3>1.375z_2,\qquad 51D_4>61z_3,\qquad|\dot z_i|<3,\\
 |X_i|<11,\qquad |Z_i|<.65,\qquad
 |X_2-X_1|<4.35,\quad |X_3-X_2|<3.5,\quad |X_3-X_1|<7.30,\\
 \det(1,X,Z)>.50+1-4s^2 .
\end{gathered}                                                                    \tag{4}
$$
Here are norm upper bounds; in the table $\Delta_s,\Delta_{ss},\Delta_{\log\tau}$ denote norms of the **differentiated residual**, not derivatives of norms. All trial field derivative norms here are unweighted mass norms $\|\,\cdot\,\|$ (thus larger than $\|\,\cdot\,\|_M$).
$$
\begin{array}{c|rrrrrrrr}
 i&\Delta&\Delta_{\log\tau}&\Delta_s&\Delta_{ss}&\Gamma&
 \|\dot Y\|&\|Y_s\|&\|Y_{ss}\|\\\hline
1&.023&.142&.0178&.075&.00139&.21&.60&2\\
2&.0185&.094&.0373&.108&.00112&.35&1.82&3.45\\
3&.0179&.072&.0647&.207&.00110&.58&3.06&9.13
\end{array}                                                                     \tag{5}
$$
Moreover $|g|<4\cdot10^{-8}, |\dot g|<5\cdot10^{-7}, |g_s|<1.5\cdot10^{-6}, |g_{ss}|<.00030,\ |n|<2\cdot10^{-9}$.

## 5. Paired eigenvalue transfer

Align the exact unit eigenvector $\phi$ of the targeted level $\Lambda$ in $M$ with $Y$. Write $e=\phi-Y,\ d=|\Lambda-z|,\ \beta=\|e\|_M,\ \eta=\|e\|_A$. First, each interval $|z-\mu|<.055$ sees spectrum: otherwise $\Delta^2\ge .055^2(1+n)/(z+.055)$ by the spectral theorem, contradicting (4)–(5). The intervals are disjoint and below $D_4$, so target identification is rigorous and the nontarget multipliers $\mu/|\mu-z|$ are bounded by $C=2.1,3.8,6.1$ respectively. For instance in row 2 use $(z_3-.055)/(z_3-.055-z_2)$ for the upper levels. In row 3 use $D_4/(D_4-z_3)$.

Elementary spectral expansion now gives
$$
 \xi=.51\big(2\cdot10^{-9}+C^2\Gamma^2\big),\qquad
 \beta^2\le C^2\Gamma^2+\xi^2,\quad
 \eta^2\le\Delta^2+z(C^2+C)\Gamma^2+8\xi^2,\quad
 d\le1.001\big(|g|+\Delta^2+z C\Gamma^2\big).                                        \tag{6}
$$
Indeed $\xi$ bounds the target component of $e$ by subtracting squared norms. For nontarget spectral coefficients $F_\mu$, use $e_\mu=-F_\mu/(\mu-z)$ and split $\mu/(\mu-z)^2$ as $1/\mu+z/[\mu(\mu-z)]+z/(\mu-z)^2$. For the last bound isolate the target in $g$ and use $1/(\mu-z)=1/\mu+z/[\mu(\mu-z)]$; the target's squared overlap exceeds $.9999$.

Put $l_*=\Lambda-z$, $Q=A-zM$. For any derivative a direct differentiation and the true eigenvalue equation give
$$
 l_*'=g'-2l_* M(\phi,Y')+2F'(e)+Q'(e,e)-l_* M'(\phi,\phi).                             \tag{7}
$$
The variable mass term must be retained. In form order $|A_s|\le2A,\ |M_s|\le2M$ by the arm coefficients, $|\dot M|\le\tau A$ by $t e^{-t}\le1-e^{-t}$, and $|\dot A|\le3A$. Indeed differentiating the longitudinal square costs at most $2(.94) A$ by §3 and the other terms at most $A$. Use $|z_s|\le1.5$ from (4), $|s|\le1/2$, $|\Lambda|\le8$. Consequently
$$
\begin{aligned}
 |(l_*)_s|&\le |g_s|+2d(1+\|Y_s\|)+2\eta\Delta_s+2\eta^2+(2z+1.5)\beta^2,\\
 |\dot l_*|&\le|\dot g|+2d(.70+\|\dot Y\|)+2\eta\Delta_{\log\tau}
                 +(3+z/6)\eta^2+3\beta^2.
\end{aligned}                                                                    \tag{8}
$$
The resulting angular estimate divides by $2|s|$, so we need a different bound at the broad wall.

## 6. Regularity in the even coordinate

For $0<s\le1/8$ decompose under arm interchange, using the parity of the target at $s=0$. The targets have parity $+,-,+$ there by the trial parities and nonzero overlaps. Write
$$
 Y=Y_0(v)+sY_1(v),\quad F=F_0(v)+s F_1(v),\quad
 A=A_0(v)+s A_1(v),\quad M=M_0+sM_1 .
$$
Field subscripts $0,1$ refer to same and opposite parity, with $1$ divided by $s$; operator subscripts are diagonal and off-diagonal respectively. Thus $|A_1|\le A_0,\ |M_1|\le M_0$, and $A(0)\le A_0\le A(0)/(1-s^2)$ by the longitudinal coefficient $2/(1-s^2)$ in $A_0$. Denote ordinary projections of $\phi,e$ by subscripts $+,-$ for same, opposite; in particular $\phi_-=sY_1+e_-$.

In (7) take the $v$ derivative. Apart from $g_v$, first differentiate only the coefficient functions, freezing explicit factors of $s$. Denote these regular derivatives by a circle. All remaining terms combine exactly to
$$
 -\langle e_-/s,(A_0-\Lambda M_0)e_-/s\rangle
 -l_*\left[M_0(Y_1,Y_1)+2M_1(\phi_+,Y_1)\right].                                   \tag{9}
$$
Indeed the singular pieces before cancellation are
$$
 s^{-1}\big[-l_*M(\phi,Y_1)+F_1(e_-)+(A_1-zM_1)(e_+,e_-)-l_*M_1(\phi_+,\phi_-)\big].
$$
Substitute
$$
 (A_0-\Lambda M_0)e_-/s=-F_1-(A_1-\Lambda M_1)e_+
                                   +l_*(M_1Y_0+M_0 Y_1)
$$
to obtain (9).

On the opposite space $\mu/|\mu-\Lambda|$ for $(A_0,M_0)$ is bounded by $C_o=2.2,4.0,6.2$. To see this, $A_0$ preserves the parity decomposition and its first three eigenvalues are between $\Lambda_j(0)$ and $\Lambda_j(0)/(1-s^2)$, with disjoint ranges. Use $|\Lambda_j(0)-z_j(s)|<.04$ by (4), (6) and integration of $|(z_j)_v|\le1.5$. Thus for these three take the bounds $z_j-.04$ and $(z_j+.04)64/63$; the fourth stays above $D_4$. Use $|\Lambda_i-z_i|<.001$. This proves the claimed constants by (4).

Set $r_*=1/\sqrt{1-s}$, $c_*=(1-s^2)^{-1}$, $j_*=\sqrt{(1+s)/(1-s)}$. Since $F_1$ is the centered divided difference, its dual norm with respect to $A_0$ is at most $r_*\Delta_s$ using uniform bounds at all intervening points. Similarly $\|Y_1\|_{M_0}\le r_*\|Y_s\|_{\rm sup}$. The absolute value of the first term in (9) is therefore bounded by
$$
 T=C_o r_*^2\left[
 \Delta_s+\eta+\frac{(z+d)\beta+d(1.01+\|Y_s\|)}{\sqrt{1.57}}
 \right]^2 .
$$
Indeed apply the opposite inverse multiplier to the displayed equation, using $A_0\ge1.57M_0$ and $\|Y_0\|_{M_0}\le1.01r_*$. All field and residual bounds in this section mean their uniform bounds from (5). Since
$$
 Y^\circ=\frac{Y_s-Y_1}{2s}=\frac14\int_{-1}^1(1+t)Y_{ss}(ts)\,dt
$$
and likewise for $F$, their regular derivatives cost at most $j_*/2$ times the respective uniform second derivative bounds measured in the mass or dual norm at $s$. The regular derivative of $A$ costs at most $c_* A$. Finally $|g_v|\le .00015$ by evenness. Thus
$$
 |(l_*)_v|\le.00015+j_*(d\|Y_{ss}\|+\eta\Delta_{ss})
       +c_*\eta^2+1.5\beta^2+T+d r_*^2(\|Y_s\|^2+2\|Y_s\|).                        \tag{10}
$$
The estimates extend to zero by simplicity and parity.

Here is the error ledger obtained by substituting (4)–(5) into (6), (8), (10), using $s=1/8$ for the last constants:
$$
\begin{array}{c|rrrrrrr}
 i&\beta&\eta&d&T&|\widehat X-X|&2|s|\cdot|\widehat Z-Z|&
                      |\widehat Z-Z|_{|s|\le1/8}\\\hline
1&.00293&.02357&.000539&.0056&.022&.0042&.011\\
2&.00426&.02135&.000367&.0267&.015&.0052&.035\\
3&.00672&.02681&.000377&.1263&.018&.0092&.145
\end{array}
$$
For the last three columns one can use respectively $2|\dot l_*|+(2+11/6)d,\ |(l_*)_s|+.65d,\ |(l_*)_v|+.65d$. The displayed upper bounds are rounded after, not before, substitution. Replacing $X$ in the determinant costs at most $1.3(.022+.015+.018)$. The new absolute differences for rows $(2,3),(1,3),(1,2)$ are at most $3.54,7.34,4.39$. For $|s|\ge1/8$ the additional cost of changing $Z$ is at most
$$
 4(3.54\cdot .0042+7.34\cdot .0052+4.39\cdot .0092)<.375.
$$
For $|s|\le1/8$ it is at most $3.54\cdot .011+7.34\cdot .035+4.39\cdot .145<.94$. In either case (4) proves (2).

## 7. Trial and modal certificate

The companions are `thin_arm_orientation.py` and `thin_arm_orientation.cpp`. Run the Python file with assertions, Python 3.12, NumPy/SciPy and a C++17 compiler with signed-overflow sanitizer and OpenMP. The floating-point eigensolves propose coefficients only, not bounds. The final proof includes no claim that the proposals themselves are Ritz eigenpairs. The integer checks, including the seam and reflection assertions, apply to whatever dyadic family is proposed.

The polynomial variables and radial basis are
$$
 q=10/3,\quad x=\frac{\tau}{q+\tau},\quad p=42x-1,\quad w=2s,\quad
 \dot{\ }=x(1-x)\partial_x,\qquad G_j(r)=e^{-qr/2}L_j(qr).
$$
Thus $(p,w)$ ranges over the full square $[-1,1]^2$ (using limiting residuals at zero), $\int G_jG_k=q^{-1}\delta_{jk}$, $G_j(0)=1$, and
$$
 G_j'=-q(G_j/2+\sum_{k<j}G_k).
$$
Use modes $1\le n\le18$, $0\le j\le23$ and coefficient polynomials of Chebyshev degrees $(19,23)$, rounded to denominator $2^{44}$ in the first arm. The scalar $z$ uses the same degrees with odd powers of $w$ removed. The second arm is obtained by parity and $w\mapsto-w$. For every $n>1$ multiply the field coefficients by $21x$ after rounding, so that the strong residual extends regularly to $x=0$. The trace constraint is checked before that factor.

Let $D_{nm}=\langle\phi_n,D\phi_m\rangle$ and $L_{nm}=\langle D\phi_n,D\phi_m\rangle$ in the sine basis. For $n\ne m$ direct integration gives
$$
 D_{nm}=\frac{(-1)^{n+m}2nm}{m^2-n^2},\qquad
 L_{nm}=\frac{(-1)^{n+m}4nm(n^2+m^2)}{(n^2-m^2)^2};
 \qquad D_{nn}=-1/2,\qquad L_{nn}=n^2\pi^2/3+1/2.
$$
Integration by parts in $r$ gives the exact bulk and seam functionals in §3:
$$
\begin{aligned}
 P_l&=l^{-1}\left[-Y_{rr}-\tfrac{\tau}{2}(2D+I)Y_r+\tfrac{\tau^2}{4}LY\right]
           +l[(T/\tau+V)Y-zmY],\\
 B&=-\sum_l l^{-1}\big[Y_r(0)+\tfrac{\tau}{2}D Y(0)\big].
\end{aligned}                                                                      \tag{11}
$$
These include every transverse mode, not merely the first 18. The only nontrivial longitudinal multipliers are $m$ and $V$. In the Laguerre basis their matrices are
$$
 W_{kj}=(1-x)\sum_{i=0}^{\min(k,j)}
  \binom ki\binom ji x^{k+j-2i}(1-x)^{2i},\qquad
 (I-W)/\tau .
$$
For example use $\sum L_j(t)h^j=(1-h)^{-1}\exp[-th/(1-h)]$ in the defining integral and expand the two-variable generating function. Both matrices are polynomial in $x$, since $I-W$ vanishes at zero. Their dot derivatives use the same sum, each term of $W$ multiplied by $k+j-2i-(k+j+1)x$.

For the bulk retain $0\le k\le45$. This is exact for computing $g,n$ and their derivatives. For $k\ge46,\ j\le23$ one has $W_{kj}\le b_k=\binom{k}{23}21^{23-k}$: the other binomial factors are weights with sum at most one. The same bound multiplied by $6$ holds for $W_{kj}/\tau$, by retaining the power of $x$ before maximizing. Dot derivatives of either term cost at most a further factor $k+25$. Now $b_{46}<3.20\cdot10^{-18}$, $b_{k+1}/b_k<.10$, and $\sum_{k\ge46}(k+25)b_k<3\cdot10^{-16}$. Thus the respective operator norms on the trial subspace are bounded by $\sqrt{24}$ times these sums, also for derivatives with the factors just stated. The discarded part of each $\Delta,\Gamma$ in (5) costs less than $10^{-10}$ by the triangle inequality: use $\|Y\|<3$ from $\|Y\|_A^2=g+z(1+n)$, the derivative bounds on $Y$ in (5), $|z|<8$, $|\dot z|<3$, $|z_s|<1.5$ and $|z_{ss}|<1400$. The last crude bound follows from $|z_s|\le1.5$ and the degree-21 Markov inequality on $[-1/2,1/2]$ with a factor of $2$. The independent scalar and field tests are performed without this discarded bulk term.

## 8. Infinite sine tails

In (11) the high bulk $n>18$ contains only the constant cross matrix
$$
 R_n=(2D_{nm}, L_{nm})_{m=1}^{18}
$$
applied to the two blocks $-\tau Y_r/2,\ \tau^2Y/4$, divided by $l$. The seam has matrix $R_n=(D_{nm})_{m=1}^{18}$ applied to the summed vector $-\tau Y(0)/(2l)$. These descriptions commute with differentiation. Replace the corresponding weighted Gram by a finite upper Gram $G^TG$ with 36 or 18 rows respectively. Use weights $1/(n^2-1)$ in the bulk and $n/(n^2-1)\ge1/\sqrt{n^2-1}$ on the seam. In the second norm divide the bulk squared bound by $19^2+1$ and the seam squared bound by $19\sqrt{19^2+1}$.

For completeness here are the details of the upper Gram construction in the replay. Use the exact rows through $K=2048$. If $h_m=(-1)^{m+1}2m$, the leading row beyond $K$ is $(-1)^n H/n$ with $H=(2h,-2h)$ in the bulk, $H=h$ on the seam. From (11), the error in the bulk blocks is bounded entrywise by $5m^3/n^3,13m^3/n^3$ and on the seam by $2.1m^3/n^3$. Use
$$
 (P+Q)^2\le1.005 P^2+201 Q^2
$$
and monotone integral tails. This gives the upper matrices
$$
 \frac{1.01}{3K^3}H^T H+\frac{203\cdot194\sum m^6}{7K^7} I,\qquad
 \frac{1.01}{2K^2}H^TH+\frac{203\cdot5\sum m^6}{6K^6} I .
$$
The mode sums here stop at 18. The first $K$ rows and their weighted versions are separately rounded down at scale $S_*=2^{50}$. For integer matrices $A,B$ obtained this way, the entrywise product error of $A^TB$ at scale $S_*^2$ is bounded by the respective absolute column sums plus $K$. Add one more unit for rounding down the outer-product tail, and round the scalar diagonal upper term upwards. A dyadic square root proposal $G$ is accepted only if the difference of its Gram and the rounded matrix is strictly diagonally dominant after subtracting **all** these row errors, with positive diagonal. This is the test in `gTail`. There is no use of a spectral convergence assumption.

## 9. Polynomial norming and exact arithmetic

Use the following elementary Chebyshev certificate. For polynomials of degree at most $d$ in $y=\cos\theta$, values on a grid whose maximum angular distance is $a$ bound the uniform norm by $\sec(da)$ times the maximum grid norm for $da<\pi/2$. Indeed at a positive global maximum $M$, the real trigonometric Bernstein inequality $|f'|\le d\sqrt{M^2-f^2}$ gives $f(\theta+t)\ge M\cos(dt)$ for $0\le d|t|\le\pi/2$. Equivalently, compare to a shifted cosine by sign alternation: were the derivative strictly larger at some value, one could increase the cosine amplitude slightly above $M$ and match that value with a smaller same-direction derivative, forcing three zeros in one monotone semicircle and one in each remaining semicircle, more than $2d$. For a norm of a vector polynomial use a supporting linear functional at the maximum. The two-variable factor is the product of the two secants.

In each variable the replay uses proposed grid nodes rounded at scale $2^{40}$. They are checked in decreasing order, with $|T_n(y)|<2\cdot10^{-6}$ and alternating signs of $T_{n-1}(y)$. In this check each recurrence uses rounding down at scale $S_*$; the accumulated error is bounded by $n^2/S_*$ since the Green coefficients of the recurrence are the second-kind Chebyshev polynomials, of magnitude at most $j+1$. Thus the nodes visit the $n$ distinct cosine-root neighborhoods and $a<1.571/n$. For grids using only the first half by reflection, the proposals must be symmetric; this can equivalently be ensured by taking the reflected first-half grid. In particular the middle angular gap is at most $2a$.

**Scalar certificate.** Use 560 nodes per coordinate. Set $Q=3(41-p)$, $I_*=10(1+p)$, so $\tau=I_*/Q$. The replay clears common positive denominators using
$$
 \mathcal Z_i=Q+I_* z_i,\qquad \mathcal A_i=2Q(z_i+\dot z_i),
 \qquad \mathcal B_i=Q(z_i)_v.
$$
All inequalities in (4) are positivity tests on scalar polynomials of bidegree at most $(68,68)$ after clearing, including the stronger determinant floor $.50+1-w^2$ with $w=2s$. If enclosing grid extrema are $L,U$, the code checks $100L>2U$. Applying the norming inequality to the polynomial minus $(U+L)/2$ proves positivity, since $\sec^2(68\cdot1.571/560)<1.04$.

The scalar control values $z,\dot z,z_v$ use exact rational Chebyshev and derivative coefficients rounded at scale $S_*$, followed by integer matrix products, rounded to nearest at scale $2^{28}$. The error is less than one unit at the latter scale: the coefficient absolute sum is below 20, dot basis values are bounded by $2\cdot19^2$ and $|2T_j'(w)/w|\le2j^2$ for even $j$ (use the sine double-angle identity). The two axes do not carry derivatives simultaneously. The code's integer tolerances are direct product rules. For example with all values in units of $H=126S_*$ times the $2^{28}$ scale, each $\mathcal Z,\mathcal A,\mathcal B$ is bounded in magnitude by 24 and its error by $1,4,1$ times $2^{-28}$ respectively. This gives far less than $100000\cdot2^{-28}$ for the cleared determinant $2\det(\mathcal Z,\mathcal A,\mathcal B)-(3-2w^2)\prod\mathcal Z_i$, and less than $50000\cdot2^{-28}$ for the hundred-scaled cross-product differences. The check uses the equivalent cyclically permuted columns and the factor $S_*^2$ when representing $w^2$.

**Vector certificate.** Use 300 nodes in $p$, 180 in $w$. The residuals through longitudinal index 45 are rational with common clearing factor
$$
 C=(1-x)^2(1-s^2)^3.
$$
This covers $\dot F,F_s,F_{ss}$ as well: the dot derivative of a cleared denominator contributes no additional pole, and twice differentiating $1/l$ needs only $l^3$. The section $n^2-1$ term has its pole canceled by the factor $21x$. Balance the clearing factor by multiplying by
$$
 L=(1+2x+3x^2)\sum_{j=0}^{6}\binom{j+2}{2}s^{2j},
 \qquad .998<CL\le1 .
$$
For the factors $1/\sqrt l$ and $\sqrt l$ in the norms use the polynomial approximants $\sqrt2 P(\pm s)$ and $(1\pm s)P(\pm s)/\sqrt2$, respectively, where $P(y)=\sum_{j=0}^5\binom{2j}j(-y/4)^j$. Their ratio to the exact factors is between $.995$ and $1$: differentiate $P(y)\sqrt{1+y}$ and check the endpoints. These balancing and weight polynomials are only needed in the **proof of the norming factor**. At the grid nodes the replay bounds the original norms, which dominate the balanced polynomial norms.

For clarity, $W_{kj},(I-W)_{kj}/\tau$ have degree at most $69$ here. Including $Y$ of degree at most $(20,23)$ and $z$ of degree at most $(19,22)$, after multiplication by $CL$ and the polynomial weights the vector degrees are at most $(113,70)$. In the pairing $g$ only $k\le23$ occurs, and the corresponding scalar degrees including its derivatives and $n$ are at most $(113,87)$. The secant product divided by $.995\cdot .998$ is below $1.50$ for the vector tests; the scalar product divided by $.998$ is below $1.72$. This proves (5) and the scalar defect bounds using exactly the multipliers in the replay. The vector tests reserve $10^{-10}$ each for the discarded Laguerre tail.

The C++ companion uses center-radius balls at scale $2^{50}$ and signed 128-bit intermediates. Integer floor, ceiling, and square root checks are outward; the square root seed is corrected by integer comparisons. Compile with signed-overflow checks and assertions enabled. Nonproposal coefficients passed from Python have error at most one unit at that scale; use $3.14159265358979323846<\pi<3.14159265358979323847$ in the diagonal entries of $L$ (for example by the alternating Machin formula). Products include both radius terms, and the four field entries are value, dot derivative, first and second $s$ derivative. All sample maxima are integers. The upper controls are tested directly by integer cross multiplication, not by the displayed decimal diagnostics.

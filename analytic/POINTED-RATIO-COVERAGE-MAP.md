# Mapping the remaining pointed sector and cutting off its large-slope end

Analytic bounds. The contour cutoffs below use only cone comparison, Airy comparison and an explicit extension of the first transverse mode. They do **not** assert the missing angular derivative sign.

## 1. Common coordinates and exact seams

Take a longest side of length 1, apex $(a,h)$ with $a+b=1$, $0<b\le1/2$. Write $R=\lambda_2/\lambda_1$. Given the separate seven-fifths continuation through cometric radius $\rho=.962$ and the whole joined $b\ge.10$ wedge beyond it, the only region requiring study has
$$
 \rho>.962,\quad b<.10,\quad 1<R<1.40 .
$$
Here are conversions without an angle approximation. In the wall-to-wall coordinates, set
$$
 \delta=\sqrt{(1-\rho)/(1+\rho)},\quad \theta=\pi/6-\psi,\quad
 d^2=\cos^2\theta+\delta^2\sin^2\theta,\qquad
 h=\frac{\sqrt3\delta}{2d^2},\quad a-b=\frac{\sqrt3(1-\delta^2)\cos\theta\sin\theta}{d^2}.
$$
In particular $b\ge2\tan\psi/(\sqrt3+\tan\psi)$ and $b<.10$ requires $\tan\psi<\sqrt3/19$, not conversely. Let
$$
 \alpha=\arctan(h/a),\quad k=\tan(\alpha/2),\quad t=\tan\alpha,\quad
 m=(ab-h^2)/h,\qquad \mu=\frac{m+k}{1-mk}.
$$
Then $\mu$ is the tilt magnitude at the base in the angle-bisector chart. In fact the long radii are $1$ and $R_0=\cos\alpha-m\sin\alpha=\sqrt{a^2+h^2}$, so $\mu=(1-R_0)/(k(1+R_0))$. The centered wall is $m=-k$ or $\mu=0$; the right-angle curve is $m=0$ or $\mu=k$. Direct substitution gives
$$
 m=\frac{(1-\delta^2)\sin(\pi/6+2\psi)-(1+\delta^2)/2}{\sqrt3\delta},
 \qquad D:=\frac{1-ab+h^2}{h}=\frac{\sqrt3(1+\delta^2)}{2\delta}.
$$
In particular $m$ increases in $\psi$ and decreases in $\delta$ on the rays at issue. The exact physical region $\rho>.962,\ b<.10$ is given equivalently by
$$
 a=\cos\alpha(\cos\alpha-m\sin\alpha),\quad h=at,\qquad D>D_*=\frac{\sqrt3(1+19/981)}{2\sqrt{19/981}},
 \qquad -k\le m<m_b=\frac{1-9t^2}{10t}.
 \tag{1}
$$
For the inverse use $0<\alpha<.162$: indeed $h\le2\delta/\sqrt3<.161$, so $t<.18$. At fixed $t$,
$D=(1/a-1+a)/t+at$ is convex in $a$, and its larger endpoint on $[.9,1]$ is $.9$. The inequality $D_*>6.343$ thus gives $t<.1632$ by solving the quadratic, whence $\alpha<.162$ and $k<.0811$. The inverse conditions imply $R_0\le1$, $a>.9$, and the short radius to the other end of the longest side is automatically smaller.

For the outer cap $m\ge1$ the range is
$$
 0<\alpha<\alpha_*=\arctan((\sqrt{136}-10)/18)<.09207,\qquad
 1\le m<m_b,\quad \chi=\alpha m<.10,\quad \kappa=(2\pi^2m^2)^{-1/3}<.371 .
 \tag{2}
$$
Here $D>D_*$ is automatic since $h<.093$ and $1-ab>.91$. For the complementary bounded slopes the exact strip is
$$
 0\le\mu<\min\left\{\frac{1+k}{1-k},\ \frac{1-19k^2}{k(19-k^2)}\right\},
 \qquad D>D_*,\quad 0<k<.0811.                                      \tag{3}
$$
The second function comes from $R_0=.9/\cos\alpha$. It is decreasing and the first is increasing; they meet at $k_*=\tan(\alpha_*/2)<.0461$. Thus **$\mu<1.097$ throughout (3)**. For instance $k\ge.064$ further imposes $\mu<.760$. The $m=1$ seam is included in (2), and both analytical charts permit that seam. The centered wall and individual nonquantified collars are not a proof on (3).

## 2. Actual contour cutoffs

For $b\le.10$ the following are rigorous **necessary lower bounds** on the aperture in radians, not approximate contour locations:
$$
\begin{array}{c|c|c}
 \text{condition}& \alpha\text{ (all slopes)} &\alpha\text{ if }m\ge1\\\hline
 R\ge1.10 &>.0125&>.014\\
 R\ge1.20 &>.034&>.040\\
 R\ge1.25 &>.0465&>.060\\
 R\ge1.27 &>.0465&>.069\\
 R\ge1.30 &>.060&\text{impossible}\\
 R\ge1.35 &>.074&\text{impossible}\\
 R\ge1.40 &>.090&\text{impossible}
\end{array}
$$
In particular the separate $m\ge1$ curvature question cannot affect $1.30\le R<1.40$. Even at $R\ge1.25$ the only outer caps needing that sign have $1\le m<1.62$ by (1); at $R\ge1.27$ one has $m<1.39$.

### Ground-state comparison

Write $\tau=(2h/\pi)^{2/3}$. Then
$$
 h^2\lambda_1/\pi^2\ge (1+1.78\,\tau/3)^3 .                               \tag{4}
$$
Indeed scale to altitude one and take the vertical $L^2$ norm as the scalar field $f(X)$, $X$ measured horizontally from the apex seam. The horizontal energy dominates $\int |f'|^2$ by differentiating after zero extension. The local transverse Poincaré term is $\pi^2/(1-hV)^2$ with $V=\max(-X/a,X/b)$. Use the tangent at $hV=s$, namely $\pi^2(1-3s+2hV)/(1-s)^3$, and extend $f$ to the line. If $e$ is the ground level of $-\partial_X^2+V$, homogeneity and $s=e\tau/(3+e\tau)$ give (4) with $e$ instead of $1.78$.

Here $e\ge e|_{b=.1}>1.78$. For detail, set $B(x)=\mathrm{Ai}(-x)/\mathrm{Ai}(0)$, $p_l=l^{-1/3}B'(l^{2/3}e)/B(l^{2/3}e)$. Before the first Dirichlet poles the matching rule is $p_a+p_b=0$. The root has $p_b>0$ when $b<a$ by the strict decrease of $B'/B$ and the ordering of its arguments. Since
$$
 \partial_e p_l=-l(e+p_l^2),\qquad
 \partial_l p_l=-p_l/(3l)-2e(e+p_l^2)/3,
$$
one gets $de/db=-p_b/[3ab(e+p_b^2)]<0$. At $b=.1,e=1.78$, $p_b>1.087$, $p_a>-1.071$. Neither pole has been reached, e.g. $B(x)\ge1+Ax-x^3/6-Ax^4/12>0$ up to $1.78$, $A=B'(0)$.

For these checks and the sector check below the elementary series has $c_0=1,c_1=A,c_2=0,\ c_n=-c_{n-3}/(n(n-1))$. One has $.728<A<.730$: at $A=.728$, $B'(-4)<-.17$, and at $A=.730$, $B(-4)<-.08$. These force the bounds by affine dependence and positivity of both for the true $A$. Also $B(2.34)<-.003,\ B(4.089)>.0018$, so the second positive Airy zero is below $4.089$. The listed bounds follow by truncating through degree 70 with errors below $10^{-9}$ for the series and derivative on $[-4,4.089]$ (bound each residue-class tail by the geometric majorant); the ratios defining $p_l$ have extrema at the endpoints in $A$.

### A finite virtual extension using a single triangular trial

Use the polar strip of the compact-cap note, $v<g(y)$ with
$$
 g(y)=-\alpha^{-1}\log(\cos(\alpha y)-m\sin(\alpha y)),\quad 0<y<1,
 \qquad W=\lambda\alpha^2R_0^2/\pi^2 .
$$
The shifted strip form is $\int(|\nabla U|^2-\pi^2W e^{2\alpha v}|U|^2)$. In the all-slope case $m\ge-k$ gives $g\ge\alpha^{-1}\log\cos(\alpha/2)$, so one can use the corresponding Dirichlet sector. For $m\ge1$ one has $g(y)\ge y$ and we will instead compare to a sector ending at $v=d=.33$.

Fix an aperture ceiling $A_0$ from the table below and write $x=(\alpha/A_0)^{2/3}\le1,\ T_0=(2A_0/\pi)^{2/3}$. A sector ending at zero has a two-dimensional negative plane in its first transverse sine at $W=1+wx$ provided
$$
       [3(\sqrt w-\arctan\sqrt w)]^{2/3}/T_0-T_0^2/16>4.089 .                \tag{5}
$$
Indeed the exponential half-line Liouville comparison from the two-cone and compact-cap notes has transformed energy $[3(\sqrt{wx}-\arctan\sqrt{wx})]^{2/3}/(T_0x)$ and positive correction at most $(T_0 x)^2/16$. The energy is decreasing in $x$ by its integral form. Translating the sector wall by $d$ multiplies the trial threshold by $e^{-2\alpha d}$.

For $m\ge1$ set $W=(1+wx)e^{-.66\alpha}$. On $[0,d]$ the sector energy for any first-sine trial with amplitude $F(0)$ is at least
$$
 q\cot(qd)|F(0)|^2,\qquad q=\pi\sqrt{wx},
$$
since $We^{2\alpha v}\le1+wx$, $qd<\pi$ and the minimum with fixed ends is the sine interpolant. Replace this piece on the true cap $0<v<y<1$ by the antisymmetric square trial
$$
 F(0)\{H(v)\phi(y)-H(y)\phi(v)\},\qquad \phi(z)=\sqrt2\sin(\pi z),\qquad
 H(z)=\frac{\sin(q_0(1-z))}{\sin q_0},\quad q_0=\pi\sqrt{.30},
$$
extended by zero beyond that triangle. The trace agrees. At constant parameter $W_0=1.30$ this is the Helmholtz solution with the indicated boundary values. By its conormal at zero, its energy coefficient is $Z(W_0)$, where
$$
 Z(u)=p\cot p+\frac{2}{2-u},\qquad p=\pi\sqrt{u-1}.
$$
Indeed $-\partial_v$ contributes $p\cot p$ on the first term while $\phi'(0)\int H\phi=2/(2-u)$. Differentiating the energy of the constant-parameter family yields $Z'(W_0)$ equal to $-\pi^2$ times the square norm of the unit-trace solution, since the field derivative has zero boundary. Consequently the cost with actual potential $We^{2\alpha v}\ge W$ is at most
$$
             Z(W_0)+Z'(W_0)(W-W_0) \quad\text{per } |F(0)|^2 .             \tag{6}
$$
Here $2.5972<Z(W_0)<2.5973$ and $-1.3991<Z'(W_0)<-1.3989$. As a function of $x$, (6) is convex since $W=(1+wx)\exp(-.66 A_0x^{3/2})$ is concave by direct differentiation. Meanwhile $q\cot(qd)$ is concave, as the minimum of forms affine in $x$. At zero it equals $1/d>3.03$, exceeding (6) which is below $3.018$. At $x=1$ it exceeds (6) by at least $.05$ in each of the five rows used below. Thus the replacement lowers the cost on the entire negative plane; the map is injective there since a vector with vanished replacement could not have had negative energy. This proves the sector comparison for $m\ge1$.

Here are all the elementary scalar checks. Let $j=0$ in the universal case, $j=1$ for the outer cap. The second-tone bound in units $h^2/\pi^2$ is at most
$$
 U(x)=(1+wx)e^{-.66 j\alpha}(1-.332j\alpha^2).
$$
Indeed for $j=0$ the translation factor times $\sin^2\alpha/\alpha^2$ is $(\sin(\alpha/2)/(\alpha/2))^2\le 1$; for $j=1$ use $(\sin\alpha/\alpha)^2\le1-.332\alpha^2$ through $\alpha=.09207$. By (4) and $h\ge.9\alpha$ this gives
$$
 R< \frac{U(x)}{(1+C x)^3},\qquad C=\frac{1.78}{3}(1.8 A_0/\pi)^{2/3}.                \tag{7}
$$
The last column is an upper bound for (7) at $x=1$.
$$
\begin{array}{c|ccc}
 j&A_0&w& U(1)/(1+C)^3\\\hline
0&.0125&.1740&1.0998\\
0&.034&.3604&1.1993\\
0&.0465&.4572&1.2485\\
0&.060&.5576&1.298\\
0&.074&.6590&1.347\\
0&.090&.7731&1.3992\\\hline
1&.014&.1887&1.098\\
1&.040&.4076&1.191\\
1&.060&.5577&1.246\\
1&.069&.6231&1.269\\
1&.09207&.7880&1.320
\end{array}
$$
Throughout the table (5) has left side $>4.08909$ and the right side of (7) is increasing: its log derivative in $x$ is at least $w/(1+w)-3C-j(.99A_0+1.01A_0^2)>.06$. For reproducibility all these short scalar tests permit $3.14159265<\pi<3.14159266$, sine, cosine and exponential Taylor polynomials through degree 18 with their ordinary remainder bounds, and the arctangent addition formula at $1$ followed by the alternating expansion through degree 25 on an argument of magnitude $<.412$. Roots may be bracketed by raising endpoints to powers with absolute tolerance $10^{-9}$.

### Strengthening the last row to $R<1.30$

The last row at $x=.85$ already gives $R<1.295$, so assume $.85\le x\le1$. The minimum of the projected ground comparison
$$
 L_b(h)=\lambda_1\big[-(h/\pi)^2\partial_X^2+(1-V(X))^{-2}\big]
 \quad\text{on }(-a,b)
$$
over $b\le.10$ occurs at $.10$. This is a one-dimensional continuous symmetrization: every sublevel interval of the potential has its center multiplied by $\gamma=.8/(a-b)$ with its length unchanged when passing to $b=.10$. The positive ground state is unimodal (its second derivative changes sign only across the single allowed interval). Move its superlevel interval centers by the same factor $\gamma$. Nesting and mass are preserved. The kinetic integral cannot grow: by coarea at each regular level the sum of the two reciprocal endpoint speeds decreases when their fixed sum is divided more equally. Potential energy cannot grow because each overlap of a field superlevel interval with a potential sublevel interval increases as the distance of their centers shrinks. Truncation and layer cake justify this also for the unbounded potential. The same vertical norm comparison as before gives $h^2\lambda_1/\pi^2\ge L_b(h)$.

Two endpoint bounds suffice:
$$
                L_{.10}(.064)>1.239,\qquad L_{.10}(.0831)>1.292.             \tag{8}
$$
Here are details using a short Bessel fraction. At the test value $u$ on an arm of length $l$ use the positive tip solution
$\sqrt z\,J_\nu(qz)$, where $z$ is distance from the tip divided by $l$, $\nu=\sqrt{1/4+(\pi l/h)^2}$, $q=(\pi l/h)\sqrt u$. Its outward derivative at the seam divided by the trace is
$$
   (\tfrac12+\nu-r_0)/l,\qquad r_j=qJ_{\nu+j+1}(q)/J_{\nu+j}(q).
$$
For both endpoint tests and each arm set $B_{16}=q$ and
$$
   B_{i-1}=q^2/[2(\nu+i)-B_i],\qquad i=16,\ldots,1 .
$$
These upper-bound $r_j$ and certify no pole up through this $q$: at all orders $j\ge16$, $\nu+j>q$ and the recursion preserves $0<r_j\le q$ from large order (where positivity and convergence to zero for each argument follow from the Bessel series). The 16 denominators then stay positive for all smaller arguments by the same bounds, and the positive-order tail propagates positivity of the Bessel values back down. For ease of checking the final $(1/2+\nu-B_0)/l$ exceed, respectively, $(-21.98,22.32)$ and $(-19.33,19.47)$ on $(l=.9,l=.1)$, with all divisors $>6$. One may round $q^2,q$ up and $\nu$ down to the next multiples of $10^{-7}$ before the fraction. The positive conormal sums give (8) by the ground-state transform on each arm.

Since $L_{.10}$ is concave in $h^2$ by the variational principle and $.064<.9\tan\alpha\le h\le\sqrt{.34}-.5<.0831$, the lower bound on $h^2\lambda_1/\pi^2$ improves to
$$
 B(x)=1.239+\frac{.053}{.0831^2-.064^2}\big[(.9\tan\alpha)^2-.064^2\big].
$$
Here $\alpha=.09207 x^{3/2}$ as in the last row. We have $(\log B)'<.318$ by replacing $x$ by 1 in the numerator of the derivative and $B$ by $1.239$ below, whereas $(\log U)'>.340$ by the same log-derivative test as in (7). Thus $R<U(1)/B(1)<1.299$. This completes the cutoffs.

No ratio derivative has been inferred from these value comparisons. In particular, neither (2) nor (3) is covered by the present reduction alone.

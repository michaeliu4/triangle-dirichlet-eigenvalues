# A physical two-arm strip, and a uniform compact-wedge third-to-fourth gap

This is an explicit **nonzero-height** spectral-isolation theorem. It occupies a substantial angular part of each $1<\lambda_2/\lambda_1\le5/4$ contour if combined with the separate global radial-order result. It does **not** yet prove angular order there.

## Statement

Take a triangle with longest base $1$, apex $(a,h)$, $b=1-a$, $1/4\le a,b\le3/4$. Write
$$
\tau=(2h/\pi)^{2/3},\qquad
E_i=\frac{\lambda_i h^2/\pi^2-1}{\tau}.
$$
For all $0<\tau\le1/6$, i.e. $0<h\le\pi/(12\sqrt6)$, the first four levels obey
$$
\boxed{\quad E_2-E_1>.80,\qquad E_3-E_2>.49,\qquad E_4-E_3>.19 .\quad}
\tag{1}
$$
In particular the first three are simple, including at the broad isosceles wall. On the outer boundary $\tau=1/6$,
$$
\boxed{\lambda_2/\lambda_1>5/4.}
\tag{2}
$$

## 1. Exact rectangular arms

On each side of the altitude let $l=a$ or $b$. Measure the horizontal coordinate from the corresponding base tip inward. Straighten that arm by
$$
x=l\exp(-\tau z/(2l)),\qquad
y=h\eta\exp(-\tau z/(2l)),\qquad z>0,\quad 0<\eta<1.
$$
The traces of the two functions at $z=0$ agree, since both use $\eta=y/h$ there. After a common positive normalization the energy minus $\lambda$ times mass is exactly
$$
\sum_l\int\left[
\left|u_z+\frac{\tau}{2l}\eta u_\eta\right|^2
+\frac1\tau(\pi^{-2}|u_\eta|^2-|u|^2)
+\left(\frac{1-e^{-\tau z/l}}{\tau}-E e^{-\tau z/l}\right)|u|^2
\right]dz\,d\eta ,
\quad \lambda h^2/\pi^2=1+\tau E .
\tag{3}
$$
This follows directly from the Jacobian $h\tau e^{-\tau z/l}/2$ and the original derivatives. Each horizontal edge in $\eta$ is Dirichlet. The energy spaces agree by completion: before subtracting mass, the longitudinal shear is bounded at fixed parameters, transverse Poincaré controls $L^2$, and one may approximate by cutoff toward the two tips. If desired, putting $z=l r$ on each arm makes both exponential weights identical and leaves the angular dependence only in factors $l,l^{-1}$.

Set $\phi=\sqrt2\sin(\pi\eta)$, $u=F(z)\phi+w$ with $w\perp\phi$ in each section. Write $D=\eta\partial_\eta$. Then
$$
\langle\phi,D\phi\rangle=-1/2,\qquad
\|D\phi\|^2=\pi^2/3+1/2<3.79,\qquad
\|\operatorname{proj}_{\phi^\perp}D\phi\|^2<3.54 .
$$
For $0\le E\le10$, projecting the first square in (3) onto the first transverse channel and using $|A+B|^2\ge\rho|A|^2-\rho|B|^2/(1-\rho)$ with $\rho=.95$ gives the lower form
$$
\rho\sum_l\int\left|F'-\frac{\tau}{4l}F\right|^2
+\sum_l\int\left(\frac{1-e^{-\tau z/l}}{\tau}-E e^{-\tau z/l}\right)|F|^2
+\frac12\sum_l\int\|w\|^2 .
\tag{4}
$$
Indeed $\langle\phi,D w\rangle=-\langle D\phi,w\rangle$, and the high-mode margin is at least $18-10-19\cdot 3.54/9>.5$. In (4) the integral of the mixed term gives the positive seam $\rho\tau|F(0)|^2/(4ab)$; one may drop the remaining positive longitudinal potential $\rho\tau^2/(16l^2)$. Conversely the exact first-channel trial ($w=0$) gives the same scalar form with unmodified kinetic coefficient $1$, seam $\tau/(4ab)$, and extra potential $\|D\phi\|^2\tau^2/(4l^2)$.

## 2. Actual shifted levels versus Airy levels

For $0\le E\le10$ write $\sigma=\tau E$ and
$$
L(E)=\frac{[3(\sqrt\sigma-\arctan\sqrt\sigma)]^{2/3}}{\tau}
= E\left(\frac32\int_0^1\frac{\sqrt u}{1+\sigma u}\,du\right)^{2/3}.
$$
Then $0<L'(E)\le1$ (differentiate the Liouville expression, or use the integral, which gives strict increase since the logarithmic derivative of the factor costs at most $2/3$). In particular $L(10)\ge10/(1+.6\cdot10/6)^{2/3}>6.29$ by Jensen. Also $L(E)\le E/(1+.53\tau E)^{2/3}$ by the harmonic-mean chord in §4 of the true-Airy-order note.

Let $e_i[d]$ be the levels of $-\partial_Z^2+\max(-Z/a,Z/b)$ on the line with point term $d|U(0)|^2$, $e_i=e_i[0]$. We need only the following elementary floor/ceiling table:
$$
\begin{array}{c|rrrr}
 i&1&2&3&4\\\hline
 e_i\text{ greater than}&1.60&3.57&5.08&6.39\\
 e_i\text{ less than}&2.01&3.72&5.21&-
\end{array}
$$
Indeed with $p=2 e_i^{3/2}/3$ the Airy phase identity of the inward-parallelogram note is $p+\eta(pa)+\eta(pb)=i\pi$, with $0\le\eta<.89$ and $\eta>.75$ for arguments above $.57$. Hence $p>i\pi-1.78$ and, for $i\ge2$, $pa,pb>.57$ so $p<i\pi-1.50$. For $e_1$ the test $(1+2|Z|)e^{-2|Z|}$ has quotient $.8+.225/(ab)\le2$. Also
$$
e_i[d]\le e_i+d/e_i\qquad (d\ge0):
$$
at an eigenvalue $e$ with nonzero seam, the squared norm for unit value there is $a(e+m_a^2)+b(e+m_b^2)\ge e$, using the half-line Airy mass identity in the collar note with the two logarithmic derivatives. The derivative in $d$ of the normalized level is therefore at most $1/e$ (zero at a node), which proves the bound by integration. Simplicity with a point interaction follows by the Wronskian and transmission.

For the lower form (4) rescale $z=\rho^{1/3}\widetilde z$ after expanding its longitudinal square, divide by $\rho^{2/3}$, and put $\widetilde \tau=\rho^{1/3}\tau$, $\widetilde E=E/\rho^{1/3}$. The scalar terms are now exactly the two exponential cones in the Liouville note, already in its intermediate coordinate $\widetilde z=\widetilde\varepsilon x$, with $\widetilde\varepsilon=\sqrt{\widetilde\tau}$ and $\lambda_{\rm cone}=1+\tau E$. The point term becomes $\widetilde\tau/(4ab)$. On applying (1)–(2) of that note the transformed energy parameter is $L(E)/\rho^{1/3}$; the regular potential is strictly positive, and so is the **net seam**, of strength
$$
\frac{\widetilde\tau}{ab}\left(\frac1{4p_0}-\eta_{\rm L}\right)>0,\qquad
1\le p_0<1.3,\qquad\frac1{10p_0}\le\eta_{\rm L}\le.1,
$$
where $\eta_{\rm L}$ denotes the Liouville seam magnitude, not the phase correction in the Airy table. All Liouville bounds apply since $1+\tau E\le8/3$. Thus if $E_i\le10$ the nonpositive $i$-plane projects injectively by (4), and
$$
L(E_i)>\rho^{1/3}e_i .
\tag{5}
$$
Here $E_i>0$ already by (4) at zero.

For the upper trial take instead the first channel with $\rho=1$. Its transformed regular potential is bounded above by
$$
\frac{\tau^2}{l^2}\left(\frac1{16}+\frac{3.79}{4p^2}\right)
\le D_0(1+\tau V(Z)),\qquad D_0=1.01\frac{\tau^2}{\min(a,b)^2}\le.449 .
$$
To verify this step with the Liouville notation, $p^{-2}=F(q)^{2/3}$ and $\varphi=qF(q)^{2/3}$. For $q\le0$ one has $p^{-2}\le1$; otherwise $p^{-2}-\varphi\le1$ by $F(q)\le(1-q)^{-1}$. Also $\varphi=\tau(V(Z)-L(E))$. The net seam is at most $d=.15\tau/(ab)\le2/15$. By min–max on the Airy trial planes this gives, for $i\le3$,
$$
L(E_i)\le (1+\tau D_0)e_i+D_0+d/e_i .
\tag{6}
$$
More explicitly the trial operator before subtracting $L(E)$ is at most $(1+\tau D_0)(-\partial_Z^2+V)+D_0+d\delta_0$, so use the Airy levels with point strength $d/(1+\tau D_0)$ above. Its third level is less than $6.09<L(10)$, so the trials at $E=10$ first show $E_i<10$ for $i\le3$, avoiding an assumption on the window.

Combining (5) and (6) yields
$$
\begin{array}{c|rrrr}
 i&1&2&3&4\\\hline
 L(\min(E_i,10))\text{ greater than}&1.57&3.50&4.99&6.28\\
 L(E_i)\text{ less than}&2.70&4.50&6.09&-
\end{array}
$$
using $e_1\le2$ and $.95^{1/3}>.983$. Since $L'\le1$ this gives (1). A useful additional consequence is
$$
E_2>3.50(1+.35\cdot3.50\tau)
$$
by $L(E)\le E/(1+.53\tau E)^{2/3}$ and $(1+.35z)^3\le(1+.53z(1+.35z))^2$ for $z\ge0$.

## 3. A first-ratio interface

At $\tau=1/6$ the first-channel test
$$
F_l(z)=e^{-2z}\left[1+(1+2l)z+(7l-5/2)z^2\right]
$$
gives $E_1<2.15$ uniformly. Here is an explicit polynomial check. Put $M_l=\int e^{-\tau z/l} F_l^2$, $N_l=\int |F_l'|^2+(\int F_l^2-M_l)/\tau+3.79\tau^2\int F_l^2/(4l^2)+\tau/(4l)$, with the derivative integral over $z>0$. Use $\int z^j e^{-v z}\,dz=j!/v^{j+1}$ on the half-line. With $w=a-b$, $v=4w^2\in[0,1]$, the polynomial
$$
\frac{153600}{10^{15}}(1-w^2)^2(169-144w^2)^5\sum_l(N_l-2.15 M_l)
$$
has Bernstein coefficients of degree eight in $v$ bounded above in order by
$$
-4.19,\ -3.15,\ -2.32,\ -1.67,\ -1.17,\ -.79,\ -.50,\ -.29,\ -.14.
$$
For a direct expansion replace $v^j$ in coefficient $k$ by $\binom{k}{j}/\binom8j$. This proves the test. Thus $R=\lambda_2/\lambda_1=(6+E_2)/(6+E_1)>5/4$ on this outer boundary.

Finally, in the equilateral chart of the wall-to-wall note the limiting shorter apex fraction is $b_0=\sin\psi/\sin(\psi+\pi/3)$. At positive $\delta$ the actual $b$ satisfies $b\ge b_0$ directly by the projection formula (the difference is $\delta^2\cos(\psi+\pi/3)\sin(\pi/3)/[\sin(\psi+\pi/3)d_1^2]$). The height $h=\sqrt3\delta/(2d_1^2)$ increases strictly with $\delta$. On every ray with $\tan\psi\ge\sqrt3/7$ one has $b_0\ge1/4$, so every $1<R\le5/4$ point on that ray is inside (1) by **the separate global strict radial order of $R$** and (2). This translates the isolation wedge into global coordinates. No angular derivative sign or conclusion for the other rays is included.

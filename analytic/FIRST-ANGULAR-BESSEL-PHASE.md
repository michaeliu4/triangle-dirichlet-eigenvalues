# Finite first-angular phase enclosures in the physical run

This supplies scalar estimates for the circular two-arm pressure route. They are estimates on the regular **first angular mode**, not on a matched two-dimensional eigenfunction. No derivative of a spectral enclosure is taken.

Use a run $m\ge8$, altitude one and $12.4\le\lambda\le16$. Set
$$
 k=\sqrt{\lambda-\pi^2},\quad
 \nu=\pi/\arctan(1/m),\quad R(r)=J_\nu(\sqrt\lambda r),\quad
 J=m[k-\pi\arctan(k/\pi)].
$$
Two different sections of the continued angular mode are of interest.

* **Circular seam $r=m$.** For $J\ge1.1$ the continuous argument $\alpha=\arg(R'(m)+ikR(m))$, lifted from the regular positive solution at the tip, satisfies
$$
            J+.757-.79/m<\alpha<J+.869-.20/m .                       \tag{1}
$$
The upper $.869$ improves to $.815$ for $J\ge1.6$. There is no upper bound on $J$ needed here.
* **Slant endpoint $\ell=\sqrt{m^2+1}$.** Write $v(r)=\sqrt r R(r)$, $q=\lambda-(\nu^2-1/4)/\ell^2$ and evaluate
$$
                    U=\frac{\sqrt q\,v v'}{v'^2+q v^2}
$$
at $\ell$. For $1.18\le J\le1.98$, $v>0,\ v'<0,\ U<-.31$; if $J\le1.96$ in this range then $U<-.32$. For $2.58\le J\le3.58$, $v<0,\ v'<0,\ U>.18$.

## 1. From the true radial action to the Airy line

Let
$$
 k_r=\sqrt{\lambda-\nu^2/r^2},\qquad
 j_r=r k_r-\nu\arctan(r k_r/\nu),\qquad x_r=(3 j_r/2)^{2/3}.
$$
These are used only at the two stated sections where $k_r>0$. Put $d=(2/\nu)^{2/3}$, $w=-\log(\lambda r^2/\nu^2)$, $\sigma=e^{-w}-1$, $p^{-3}=\frac32\int_0^1\sqrt u/(1+\sigma u)\,du$. In the notation of the two-cone Liouville proof, $p$ is the derivative of $\varphi(w)=-\sigma/p^2$. Let $x=-\varphi(w)/d$ and put $R=p^{-1/2}V(x)$. Direct substitution in $4R_{ww}+\nu^2(e^{-w}-1)R=0$ gives
$$
     V''+(x-d^2\mathcal R)V=0,\qquad \mathcal R=p''/(2p^3)-3p'^2/(4p^4),
$$
with derivatives of $p$ taken in $w$. The decaying solution at $x=-\infty$ has the positive orientation. At a stated section $x=x_r=\sigma/(p^2d)$, and
$$
 (R',k_rR)=\frac{2\sqrt p}{rd}\left(V_x-d\eta V,\ \sqrt{x_r} V\right),
 \qquad\eta=-p'/(2p^2).
$$
The Liouville note §2 proves $0<\mathcal R<1/16$ from $x=-\infty$ to either section and $1\le p<1.3,\ 1/(10p)\le\eta\le1/10$ at the sections. Its range condition holds since $\lambda\ell^2/\nu^2<16(65/64)/\pi^2<20/7$.

Let $B(x)=\operatorname{Ai}(-x)/\operatorname{Ai}(0)$. For any fixed positive $h$, the lifted angle $\arg(V_x+i h V)$ at $x_r$ lies between the corresponding angles for $B(x_r-d^2/16)$ and $B(x_r)$. This follows by Sturm comparison for decaying solutions: start with zero and positive derivative at a large negative point, apply the Wronskian comparison, then pass to the decaying lines. The lifts retain their order since the solutions are positive with positive derivative on $x<0$ in that limiting normalization. No division by a zero of $B$ or $V$ is required. At $h=\sqrt{x_r}$ the angle loss from the unshifted comparison is at most
$$
 \frac{d^2}{16}\sqrt{x_r}=\frac{\sqrt{\sigma}}{8\nu p}
$$
when $x_r>d^2/16$, as the derivative of $\arg(B'(x)+ih B(x))$ for $0\le x\le x_r$ is $h(B'^2+xB^2)/(B'^2+h^2B^2)\le h$.

## 2. Bounds for the action

Write $\Phi(r,n)=\sqrt{\lambda r^2-n^2}-n\arctan\sqrt{\lambda r^2/n^2-1}$. This is the perspective of a convex function of $n/r$, with gradient $(\sqrt{\lambda-n^2/r^2},-\arctan\sqrt{\lambda r^2/n^2-1})$. We have $J=\Phi(m,\pi m)$ and $j_r=\Phi(r,\nu)$. On $m\ge8$,
$$
 .331\pi/m<\nu-\pi m<\pi/(3m),\qquad
 0<\nu^2/m^2-\pi^2<6.60/m^2 .
$$
For example the alternating series for $\arctan(1/m)$ gives the first lower bound; for the upper use $\arctan u>u/(1+u^2/3)$ by Jensen. Since $k_m>1.557$, $\nu/m<3.159$ and $k<2.477$, endpoint tangents give
$$
      .47/m<J-j_m<.701/m,
$$
with upper $.595/m$ if $k\le2$.

At $\ell$ the lower tangent gives $j_\ell-J\ge(\ell-m)k-(\nu-\pi m)\arctan(k/\pi)>0$. Since $\ell\arctan(1/m)=\omega/\sin\omega\le(1-1/(6m^2))^{-1}$ for $\omega=\arctan(1/m)$, we have $k_\ell^2\le k^2+\pi^2/(3m^2)$. The upper tangent gives
$$
 j_\ell-J\le \frac{k_\ell/2-.331\pi\arctan(k_\ell/\pi)}m <.070.
$$
Here $\nu/\ell<\pi$, and the numerator is increasing. If $J\le1.98$, then $k<2.10$ by substitution at $m=8$, so $k_\ell<2.113$ and $j_\ell-J<.056$. The scalar arctangent roundings can use the alternating series on the displayed arguments.

## 3. Uniform Airy offset and circular phase

Let $j=2x^{3/2}/3$, $\Theta=\arg(B'(x)+i\sqrt x B(x))$, lifted from $0$, and $\eta_0(j)=\Theta-j$. Then
$$
               \Theta_j=1+\frac{\sin2\Theta}{6j}.
$$
For $j\ge1$, $\Theta$ is strictly increasing. The minima of $\eta_0$ occur at function zeros, the maxima at derivative zeros, and successive minima increase and successive maxima decrease. To see this, in the $\Theta$ variable integrate $\sin(2\Theta)/(6j+\sin2\Theta)$ over a full period. From a minimum, pair a positive sine with the subsequent negative one displaced by $\pi/2$; the second denominator is larger since the intervening increase in $6j$ exceeds $2$ by $\Theta_j\le7/6$. The integral is positive. From a maximum the negative sine comes first with the smaller denominator and the integral is negative.

The first function zero lies in $(2.338,2.3383)$ and the next derivative zero in $(3.248,3.249)$. At $j=1,1.5$ the offsets lie respectively in $(.867,.869)$ and $(.812,.814)$. Thus $.757<\eta_0<.869$ for $j\ge1$, with upper $.815$ for $j\ge1.5$. For verification, use $B(x)=\sum c_n x^n$ with $c_0=1,\ .729007<c_1<.729012,\ c_2=0,\ c_n=-c_{n-3}/[n(n-1)]$, from the Airy slope estimates of the thin notes. Through degree 40 on $[0,3.25]$ the alternating tails including first derivatives are below $10^{-10}$; evaluating both initial-slope endpoints suffices. The first zero is identified without a scan: consecutive zeros up to 3.25 have spacing at least $\pi/\sqrt{3.25}$ by comparison, so three cannot precede 2.3383 and two cannot lie beyond 2.338 up to 3.25. The derivative sign is fixed by $B''=-xB$ between zeros. For the two offset evaluations use $\Theta=\pi/2+\arctan(-B'/(\sqrt x B))$ there.

At $r=m$, $j_m\ge1$ and $j_m\ge1.5$ in the improved range. Compared with $\Theta(j_m)$ the Airy shift costs at most $.032/m$. The shear $V_x\mapsto V_x-d\eta V$ increases angle by at most $d\eta/\sqrt{x_m}\le .26/(m k_m)<.167/m$, by differentiating the angle in the shear parameter. Rescaling the second component by $k/k_m$ changes the angle by at most
$$
 \tfrac12\log(k/k_m)<\frac{6.60}{4m^2 k_m^2}\le .086/m,
$$
with upper $.054/m$ for $k\ge2$. Consequently the total downward error from $J+\eta_0(j_m)$ is at most $(.595+.032+.086)/m$ for $k\le2$, $(.701+.032+.054)/m$ otherwise. The upper shift is at most $(-.47+.167+.086)/m$. This proves (1).

## 4. Endpoint products

At $\ell$ we have the exact expression
$$
 \frac{v'}{\sqrt q\,v}
 =\frac{k_\ell}{\sqrt q}\frac{V_x}{\sqrt{x_\ell}V}
      +\frac{1/2-2p\eta}{\ell\sqrt q}.
$$
Here $.999<k_\ell/\sqrt q\le1$ and the last term lies in $(0,.024)$ since $k_\ell\ge k$. Also $d^2/16<.0022$.

For $1.18\le J\le1.98$, the action bounds give $1.463<x_\ell<2.105$ and hence $1.46<x_\ell-d^2/16$. If $J\le1.96$ then $x_\ell<2.092$. The comparison angles lie in the second quadrant. The function $D(x)=-B'(x)/(\sqrt x B(x))$ increases on this range by the positive $\Theta_j$. The above series gives
$$
 D(1.46)>.48,\qquad D(2.105)<2.85,\qquad D(2.092)<2.69.
$$
For the shifted line multiply $D(x_\ell-d^2/16)$ by $\sqrt{1-d^2/(16x_\ell)}>.999$. Thus $v>0,\ v'<0$, with $|v'/(\sqrt q\,v)|$ between $.45$ and $2.85$ (upper $2.69$ in the smaller range).

For $2.58\le J\le3.58$, $2.46<x_\ell-d^2/16<x_\ell<3.11$, so the comparison angles lie in the third quadrant. Here $-D(2.46)<5.18$ and $-D(3.11)>.25$. Consequently $v<0,\ v'<0$ and $.24<v'/(\sqrt q\,v)<5.21$. Substituting these intervals into $h\mapsto h/(1+h^2)$ proves all stated products.

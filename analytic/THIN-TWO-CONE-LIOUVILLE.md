# The exact Airy tent behind the exponential cones

This note gives explicit, uniform spectral comparisons on the entire range of the two-cone order note. These are value bounds for actual nonzero apertures, not a differentiation of a pointwise inequality.

## 1. Coordinates

For the two smaller angles $\pi\alpha,\pi\beta$ take $s=\alpha+\beta\le1/6$. Put
$$
a=\beta/s,\quad b=\alpha/s,\quad
\varepsilon=(2sab)^{1/3},\quad t=\varepsilon^2,\quad
V(X)=\max(-X/a,X/b).
$$
Thus the cone weight $b_{\rm cone}$ from the two-cone note is $\exp(-tV(\varepsilon x))$. At $1\le\lambda\le20/7$ let
$$
w=tV(\varepsilon x)-\log\lambda,\quad
q=1-e^{-w},\quad
F(q)=\frac32\int_0^1\frac{\sqrt u}{1-qu}\,du,\quad
\varphi(w)=qF(q)^{2/3},\qquad p=\varphi'=F(q)^{-1/3}.
$$
In particular $\varphi p^2=q$. These identities follow by differentiation or by integrating the elementary square root of $|1-e^{-w}|$. The new energy and coordinate are
$$
E=-\varphi(-\log\lambda)/t,\qquad
Z=\operatorname{sign}(x) l\,[\varphi(w)-\varphi(-\log\lambda)]/t,
\quad l=\begin{cases}a&x<0,\\b&x>0.\end{cases}
$$
Hence $E$ increases strictly with $\lambda$, $dZ/dx=\varepsilon p>0$.

For $f(x)=p^{-1/2}U(Z)$ the scalar cone form obeys exactly
$$
\begin{aligned}
\varepsilon^{-1}\int_{\mathbb R} (|f'|^2+(1-\lambda b_{\rm cone})|f|^2)\,dx
&=\int_{\mathbb R}\Big(|U'|^2+\big[V(Z)-E+\tfrac{t^2}{l^2}R(w)\big]|U|^2\Big)\,dZ\\
&\quad-\frac{t}{ab}\eta(\lambda)|U(0)|^2,\\
R(w)&=\frac{p''}{2p^3}-\frac{3(p')^2}{4p^4},\qquad
\eta=-\frac{p'(-\log\lambda)}{2p(-\log\lambda)^2}.
\end{aligned}
\tag{1}
$$
The primes on $p$ refer to $w$. Indeed the kinetic integrand becomes $|U'-(p_Z/2p)U|^2$. Integrating the mixed term by parts leaves the regular potential and the jump of $p_Z/(2p)$ at zero, exactly the indicated point term. The constant profile on the two sides at zero is the same, so no discontinuous conjugation is made. The identity passes to energy spaces by density. More explicitly, $p^{-2}\asymp1+|Z|$ at infinity at each fixed pair of positive angles (from the integral or $F(q)\sim3w/2$); $p_Z/p$ is bounded and smooth on each half up to the seam. Hence the transformed $H^1$ condition is precisely finite kinetic and first-potential moment.

## 2. Size and sign of the Liouville terms

The following estimates hold all the way to $20/7$:
$$
0<R(w)<1/16,\qquad \frac{1}{10p_0}\le\eta(\lambda)\le\frac1{10},
\qquad p_0=p(-\log\lambda)\in[1,1.3).
\tag{2}
$$

First, at $\sigma=\lambda-1>0$ put $P=p_0^3=1/F(-\sigma)$. Then
$$
\eta=\frac{1+\sigma-P}{4\sigma p_0},\qquad
\sigma P'=\frac32 P(1-P/(1+\sigma)).
$$
Jensen gives $1<P\le1+.6\sigma$, proving the lower estimate and $p_0<1.3$. For the upper estimate compare $H=P+.4\sigma P^{1/3}-1-\sigma$. It is positive initially by the series $F(-\sigma)=1-.6\sigma+3\sigma^2/7+O(\sigma^3)$. At any positive zero, writing $p_0=d$ gives $\sigma=(d^3-1)/(1-.4d)$ and
$$
H'=-\frac{(d-1)(4d^3-21d^2+4d+10)}{5(5d^2-2)}>0.
$$
The cubic is negative at 1 and decreasing up to $1.3$. Thus $H$ cannot cross down. The bounds extend to $\lambda=1$ by continuity.

For the Schwarzian, differentiate $\varphi p^2=q$ to get
$$
R=\frac{5-(1-q)(5-q)F(q)^2}{16q^2 F(q)^{4/3}},\qquad R(0)=1/140 .
\tag{3}
$$
For $0<q<1$, the numerator lies strictly between $0$ and $q^2 F(q)$. Here is a coefficient proof. Set $H_m=\sum_{j=0}^m(2j+3)^{-1}$. The $q^n$ coefficient of $F^2$ is $9H_n/(n+3)$ by partial fractions. The two initial coefficients of the numerator vanish, while for $n\ge2$ the coefficient divided by 9 is
$$
A_n H_{n-2}-B_n,\qquad
A_n=\frac{2(2n+1)}{(n+1)(n+2)(n+3)},\quad
B_n=\frac{2(n-1)(4n+7)}{(n+2)(n+3)(2n+1)(2n+3)}.
$$
This is positive: $B_n/A_n<1/2$, $H_{n-2}>1/2$ for $n\ge3$ and $n=2$ is immediate. For the upper comparison use
$$
H_{n-2}<J_n=\frac{1/(3(2n-1))+B_n}{A_n}.
$$
Indeed $J_{n+1}-J_n-1/(2n+1)$ has the sign of $16n^4-176n^3-112n^2-148n-165$ by clearing denominators. This is negative up to 11 and positive from 12 by division by $n^3$. At the minimum $J_{12}>1.25$ and $H_{10}<1.23$. This proves the coefficient comparison and hence (2) since $F(q)>1$.

For $q<0$ put $v=-q/(1-q)\in(0,.65]$ and $U_*(v)=F(q)/(1-v)$. Now
$$
R=\frac{(1-v)^{2/3}}{16v^2 U_*^{4/3}}
\left[5-(5-4v)U_*^2\right],\qquad
2v(1-v)U_*'+(3-2v)U_*=3 .
$$
The comparison function $g=(1-.8v)^{-1/2}$ is a strict supersolution for $v>0$: after positive factors the comparison is $3-3.6v+.8v^2>3(1-.8v)^{3/2}$. The difference of squares is $v^2(.48-1.152v+.64v^2)>0$ up to $.65$. Both initial values are 1, so the positive integrating factor, vanishing at $0$, gives $U_*<g$. This proves positivity. For the other direction use the positive-coefficient expansion $U_*\ge1+2v/5+8v^2/35+16v^3/105$ obtained from the differential equation. Substituting this cubic into the bracket and dividing by $v^2$ gives a polynomial with positive coefficients whose value at $.65$ is below 1. This proves the remaining bound in (2).

## 3. Consequences for actual triangles

For the true spectral values $\lambda_i$ with $i\le3$ all previous bounds apply since the two-cone order note shows $1<\Lambda_1[b_{\rm cone}]\le\Lambda_i[b_{\rm cone}]<\lambda_i<20/7$. Denote by $e_i$ the ordered ordinary Airy-tent levels for $-\partial_Z^2+V$, by $e_i[d]$ the levels with an extra point term $d|U(0)|^2$ in the form, and by $E_i^*=E(\lambda_i)$ the actual transformed levels. Then
$$
\boxed{\quad
e_i[-t/(10ab)]<E_i^*
\le e_i+\frac{t^2}{16\min(a,b)^2}
+\frac{\lambda_i t}{4ab}\sqrt{e_i}.\quad}
\tag{4}
$$
Indeed the lower bound follows from (1)–(2) and the strict negative $i$-plane for the scalar cone form at $\lambda_i$. For the upper bound test the scalar problem with weight $b_{\rm cone}(1-s r^2/2)$ at the *same* $\lambda_i$. Its $i$-th level is at least $\lambda_i$, so every $i$-plane contains a direction with nonnegative form. In transformed coordinates take the span of the first $i$ Airy tent modes. The added potential is $\lambda_i s b_{\rm cone}r^2/(2t p^2)$, of total $Z$ integral at most $\lambda_i t/(4ab)$: use $dZ=\varepsilon p\,dx$, $\int e^{-2|x|}dx=1$, and $b_{\rm cone}/p\le1$ since $F(q)\le e^w$ for $w\ge0$ while $p\ge1$ for $w\le0$. For unit vectors in the trial space, $\|U\|_\infty^2\le\|U\|_2\|U'\|_2\le\sqrt{e_i}$. Discard the attractive point term to obtain (4).

In particular the singular correction in (1) has the **opposite** sign to the localized true Schur correction. It is not valid to assert direct positivity relative to the pure Airy tent without paying the seam term. Neither (4) nor the cone comparison licenses differentiation of either bound.

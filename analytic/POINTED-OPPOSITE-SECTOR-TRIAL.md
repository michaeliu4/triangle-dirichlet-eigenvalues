# Opposite-tip trial and a signed high-channel correction for the pointed cap

Analytic continuation of the pole-free pointed-cap test. This is a **finite admittance enclosure**, not a finite curvature theorem. It gives an exact comparison with a single regular sector, a quadratic error estimate, and the first two fractional-power terms of the comparison. The whole triangle need not be solved to compute the trial.

## 1. Window and the short-sector trial

Use $m,\alpha,\chi,\kappa,Q,w,Z$ of the cap jet note, with
$$
                 \mu=1/m,\qquad
 0<\chi\le .1,\quad 0<\kappa\le .1,\quad 0\le Q\le1.32 .
$$
Here $\mu^2=2\pi^2\kappa^3$, $\alpha=\chi\mu$, so $\mu<.141$ and $1\le w\le1.264$. All three actual levels are in the window: the long-sector upper comparison of the cap jet note now has Airy coordinate
$\big[3(\sqrt d-\arctan\sqrt d)\big]^{2/3}/(2\kappa\chi^{2/3})$
at $d=2\kappa\cdot1.32$, exceeding $5.56$ even at the worst endpoint $\kappa=\chi=.1$ (use the alternating arctangent series). Its Liouville cost is $<.001$.

On the cap $0<v<g(y)$ use physical complex coordinates with apex at zero
$$
 P(v,y)=\alpha^{-1}(e^{\alpha(v+iy)}-1),\qquad
 g(y)=-\alpha^{-1}\log(\cos\alpha y-m\sin\alpha y).
$$
The slant is $\Re P=m\Im P$ and the other edge at $y=1$ is on a line of inclination $\alpha$. Their intersection and the short tip aperture are
$$
 B=(m+i)\frac{\sin\alpha}{\alpha(\cos\alpha-m\sin\alpha)},\qquad
 \beta=\arctan\mu-\alpha .
$$
In the short sector set
$$
 \beta(s-i\tau)=\log\big((B-P)/B\big),\quad
 \widetilde w=w(\beta|B|)^2,\quad \nu_*=\pi/\beta,\quad
 R(s)=\frac{J_{\nu_*}(\nu_*\sqrt{\widetilde w}\, e^{\beta s})}
                 {J_{\nu_*}(\nu_*\sqrt{\widetilde w})}.
$$
Here $0\le\tau\le1$ and $s\le0$. On the seam $v=0$, the distance $|B-P|$ decreases from $|B|$ by the cosine law at the long tip; the other two edges are straight segments to $B$. The cap lies in the disk of radius $|B|$.

The trial $W=R(s)\phi_1(\tau)$ with $\phi_n(y)=\sqrt2\sin n\pi y$ is pole free and positive in the open sector up to this radius. Indeed $\mu^{-1}\beta>.893$ and
$$
 1\le(\beta|B|)^2
   =\left(\frac{\beta}{\sin\beta}\frac{\sin\alpha}{\alpha}\right)^2
   \le1+.34\mu^2
$$
by $\beta>\alpha$, $\beta\le\mu$, and the elementary sine bounds. Hence $\widetilde Q=(\widetilde w-1)/(2\kappa)<1.364$ and the first Bessel comparison coordinate is at most
$\widetilde Q/(m\beta)^{2/3}<1.48$ using $u-\arctan u\le u^3/3$. This lies below the first Airy Dirichlet zero in the same Liouville comparison as above.

At $v=0$ decompose
$$
 W=c\phi_1+f,\qquad
 -W_v=\tau_y R_s\phi_1(\tau)-s_y R\phi_1'(\tau)=d\phi_1+h ,
$$
where $c>0$ and $f,h$ are orthogonal to $\phi_1$. The derivative is by Cauchy–Riemann; the operator in the cap is exactly $-\Delta-\pi^2 w e^{2\alpha v}$. Thus $W$ has **no bulk residual**.

## 2. A high-channel completion of squares

On modes $n\ge2$ write $Y_n=\pi\sqrt{n^2-w}$, $\|z\|_Y^2=\sum Y_n |z_n|^2$ and $E z=e^{-tY}z$ on $t>0$. All fields may be taken real. Our formulas in these straightened strips use energies **before** the factor $m\kappa$. On the right set
$$
 r=1-e^{-\mu t},\quad v=g(r),\quad y=1-(1-\eta)e^{-\mu t},
 \quad J=g'(r)/m,\quad b=1-\eta,\quad \Pi=e^{2\alpha g(r)-2\mu t}.
$$
Use $v=-t,\ y=\eta$ on the left. The right form, left high form and common frozen high form are respectively
$$
 \begin{aligned}
 A_R(u)&=\int J^{-1}|u_t-\mu b u_\eta|^2
                 +J(|u_\eta|^2-\pi^2w\Pi |u|^2),\\
 A_L(u)&=\int |u_t|^2+|u_\eta|^2-\pi^2w e^{-2\alpha t}|u|^2,\\
 A_0(u)&=\int |u_t|^2+|u_\eta|^2-\pi^2w |u|^2.
 \end{aligned}
$$
Call the differences $\Delta_R=A_R-A_0,\ \Delta_L=A_L-A_0$, using the displayed formula also to pair $A_0$ with zero-first-trace right tests, which need not themselves be high. Put
$$
 z=\tfrac12(f+Y^{-1}h),\qquad z_-=\tfrac12(f-Y^{-1}h).
$$
Use $W-Ez$ on the right and $Ez_-$ on the left. The traces match and the first trace is $c$. The result is the **exact** identity
$$
 \frac{c^2 Z}{m\kappa}
    =cd+\tfrac12(\|f\|_Y^2-\|h\|_{Y^{-1}}^2)
       +\Delta_R(Ez)+\Delta_L(Ez_-)-\mathfrak E,                       \tag{1}
$$
with finite bounds throughout the stated window
$$
 \begin{gathered}
 0\le\mathfrak E\le
    \mu^2(4.21\|z\|_Y^2+.0001\|z_-\|_Y^2),\\
 -.045\mu\|z\|_Y^2\le\Delta_R(Ez)\le1.37\mu\|z\|_Y^2,\qquad
 0\le\Delta_L(Ez_-)\le .0045\mu\|z_-\|_Y^2.                            \tag{2}
 \end{gathered}
$$
In particular the leading comparison contains **no mixed $f,h$ term**. In fact $A_R(W)=cd+\langle f,h\rangle$ by Green, $A_0(Ez)=\|z\|_Y^2$ and $A_R(W,Ez)=\langle h,z\rangle$. This gives the trial energy in (1). On the homogeneous space of matched traces and zero first trace, the residual is exactly
$$
 \mathcal R(u)= -\Delta_R(Ez,u_R)+\Delta_L(Ez_-,u_L)
$$
since $h-Yz+Yz_-=0$. The last term of (1) is the squared dual norm of $\mathcal R$ with respect to $A_R+A_L$, by completion of squares.

## 3. Quantitative bounds

First consider the self terms. The diagonal parts of $\Delta_R(Ez)$ after combining the longitudinal and angular contributions are
$$
 \int (J+J^{-1}-2)\|(Ez)_t\|^2
      +J\pi^2w(1-\Pi)\|Ez\|^2+\mu^2 J^{-1}\|b(Ez)_\eta\|^2 .
$$
All are nonnegative. Here the norms inside the integral are over $\eta$. The mixed shear is, at each $t$, $\mu/J$ times
$$
 -2\langle b(Ez)_\eta,(Ez)_t\rangle
 =\sum_{j,n\ge2}\frac{2\pi^2jn}{Y_j+Y_n} z_j z_n e^{-(Y_j+Y_n)t}
             -\pi^2 w\sum_{n\ge2}\frac{z_n^2 e^{-2Y_nt}}{Y_n}.         \tag{3}
$$
Indeed $\langle \phi_j,b\phi_n'\rangle=2jn/(j^2-n^2)$ off diagonal and $1/2$ on it. On symmetrization $Y_j-Y_n$ cancels the difference of squares. The first sum in (3) is a positive Gram form by integration of exponentials; the second costs at most $\pi^2 w/(2Y_2^3)<.045$ after integration. One may first truncate all high series and pass by continuity.

The bounds $Y_2>5.19$, $1\le J\le1+.114r$ follow from the window and $J=(1+\tan(\alpha r)/m)/(1-m\tan(\alpha r))$. Moreover
$$
 |(J^{-1})_t|\le.103\mu,\qquad
 0\le1-\Pi\le 2\mu t,\qquad |1-J\Pi|\le 2\mu t .
$$
Use $J_r=\chi(J^2+\mu^2)$ and $r\le\mu t$. For $\|z\|_Y=1$ the following are upper bounds in the strip $L^2$ norm, by elementary integration:
$$
 \begin{array}{c|ccc}
   & Ez &(Ez)_t &(Ez)_\eta\\ \hline
    1 &.1364&.708&.856\\
    t &.0186&.097&.117
 \end{array}
$$
Indeed the unweighted bounds follow from $1/(\sqrt2Y_2),\,1/\sqrt2,\,1/\sqrt{2(1-w/4)}$; the extra factor $t$ costs at most $1/(\sqrt2Y_2)$. The three diagonal terms and the absolute shear are bounded together by
$$
 \mu\left[\mu(.114^2\cdot.097^2+.856^2)+
       \frac{1.114\,\pi^2 w}{2Y_2^3}+2\cdot.856\cdot.708\right]<1.37\mu .
$$
The left potential cost is at most $\alpha\pi^2 w/(2Y_2^3)$ at unit norm, proving the self bounds.

Here is a coercivity estimate suited to $\mathcal R$. Write $L=\int_0^t J\,dt$ and $u_R=p(L)\phi_1+V(L,\eta)$, $V\perp\phi_1$, $p(0)=0$. For $H=\mu t-\alpha g(r)$,
$$
 H_L=\mu(J^{-1}-\chi e^{-\mu t})\ge .885\mu .
$$
On the $L$ strip the kinetic term is $\|u_L-\mu b u_\eta/J\|^2$, where $u_L$ in this term denotes the $L$ derivative of the right field. Retain $.77\|u_L\|^2$ at cost $(.77/.23)\mu^2\|b u_\eta\|^2$, and bound
$\|b u_\eta\|^2\le1.5(\pi^2/3+1/2)|p|^2+3\|V_\eta\|^2$.
The high remainder is at least $.47\|V_\eta\|^2$ since
$1-w/4-3(.77/.23)\mu^2>.47$.
The low effective potential is bounded below by
$$
  \pi^2[1-\delta-w e^{-2\cdot.885\mu L}],\qquad
  \delta=(.77/.23)\mu^2\,1.5(\pi^2/3+1/2)/\pi^2<.039,\quad
  \delta/(2\kappa)<.195 .
$$
It suffices to spend $.45\int |p_L|^2$ on this potential. Indeed this half-line Dirichlet exponential form reduces to the first Bessel channel of order $\pi\sqrt{(1-\delta)/.45}/(.885\mu)$ at relative squared argument $w/(1-\delta)$. Its comparison coordinate is at most
$$
 \frac{Q+\delta/(2\kappa)}{[.45((1-\delta)\cdot.885)^2]^{1/3}}<2.338 .
$$
The relative squared argument is below $20/7$, so the positive Liouville remainder gives the claim by the first Airy zero. Consequently
$$
 A_R\ge\int\left(.32|p_L|^2+.77\|V_L\|^2+.47\|V_\eta\|^2\right)dL.     \tag{4}
$$

For the high test part in $\Delta_R(Ez,V)$ use the table and $\|V\|\le\|V_\eta\|/(2\pi)$, now over the $t$ strip. At $\|z\|_Y=1$ this gives an absolute bound
$$
 \mu(.868\|V_t\|+.917\|V_\eta\|)
 \le1.70\mu\left(\int(.77\|V_L\|^2+.47\|V_\eta\|^2)dL\right)^{1/2}.
$$
Here the first coefficient covers $.114\cdot.097+.856$ and the second covers
$.114\cdot.117+.708+.141\cdot.856+2\pi^2w\cdot.0186/(2\pi)$.
For the first test channel the only terms are shear and its square. After integrating once in $\eta$ and once in $t$, the shear pairing is
$$
 \mu\int [2p_t/J+p(J^{-1})_t]\langle Ez,b\phi_1'\rangle\,dt .
$$
There is no endpoint term since $p(0)=0$. The norm of the high projection of $b\phi_1'$ is $<\sqrt{3.54}$. For the term undifferentiated in $p$, use $|p(t)|\le\int_0^t|p_t|$ and
$\int_t^\infty\|Ez(\ell)\|\,d\ell\le\|Ez(t)\|/Y_2$; similarly for $(Ez)_\eta$ in the shear square, with $\|b^2\phi_1'\|<1.95$. The total low cost is at most
$$
 \mu\left[\sqrt{3.54}\cdot.1364(2+.103\mu/Y_2)
    +\mu\cdot1.95\cdot.856/Y_2\right]\|p_t\|
 \le1.05\mu\left(.32\int|p_L|^2dL\right)^{1/2}.
$$
By (4) the right dual norm is bounded by $2.05\mu\|z\|_Y$.
The left pairing costs at most
$2\pi^2w\cdot.0186\,\alpha\|z_-\|_Y A_L^{1/2}/Y_2
<.01\mu\|z_-\|_Y A_L^{1/2}$.
Combining the two by Cauchy proves (2).

## 4. First fractional powers of the comparison

In the same window as $\kappa\to0$, let $Z_0$ denote the limiting Airy admittance of the cap note and set
$$
 C_i=2\sqrt2\sum_{n\ge2}\frac{n^2}{(n^2-1)^{5/2+i}}\quad(i=0,1).
$$
Then the exact short-angular projection has the signed correction
$$
 Z-m\kappa\,d/c
   =-C_0\kappa^{5/2}
      + C_1(7Q+8Z_0^2)\kappa^{7/2}+O(\kappa^4).                       \tag{5}
$$
The error is uniform with any fixed number of $Q,\chi\partial_\chi,\kappa\partial_\kappa$ derivatives. No claim of a complete expansion for $d/c$ is required here.

First, $A_*=m\kappa R_s(0)=Z_0+O(\kappa)$, including the stated derivatives. For clarity, in $\zeta=-s/(m\kappa)>0$ this is the negative derivative at the start of the decaying unit-value solution for the potential
$$
 V_*=\frac{1-\widetilde w e^{-2m\beta\kappa\zeta}}{2\kappa}.
$$
Since $m\beta=1-\chi+O(\kappa^3)$ and $\widetilde Q=Q+O(\kappa^2)$,
$V_*=(1-\chi)\zeta-Q+O(\kappa(1+\zeta)^2)$, also after the stated derivatives. The homogeneous Dirichlet form controls the norm with squared terms
$\int |p'|^2+(1+\min(\zeta,1/\kappa))|p|^2$ uniformly. Indeed $V_*\ge c\min(\zeta,1/\kappa)-C$ for fixed positive constants. Failure of a uniform positive $L^2$ gap along $\kappa\to0$ would then give a tight bounded sequence of unit vectors with convergent parameters, hence a nonpositive Airy Dirichlet level in the limit, impossible since $Q/(1-\chi)^{2/3}<1.42$. This proves the norm control. Relative coefficient derivatives are bounded in this norm directly by the exponential. Trial the Airy decayer normalized to one: its equation residual is $O(\kappa)$ in $L^2$, also under the indicated derivatives, by exponential decay. Bounded inversion with the Dirichlet condition thus gives the assertion about the stationary value $A_*$.

At the long seam use $L_0(y)=y-y^2/2$ and $b=1-y$. Expansion of the logarithm at $v=0$ gives
$$
 s=-\mu L_0+O(\mu^3),\qquad \tau=y+O(\mu^2).
$$
Indeed $B^{-1}=(1-\chi)\mu(1-i\mu)+O(\mu^3)$,
$P(0,y)=iy-\chi\mu y^2/2+O(\mu^2)$; the real part of $\log(1-P/B)$ is even in $\mu$ and the imaginary part odd. These expansions and fixed $y$ derivatives are uniform including $\chi\to0$. With $r_*=R_s(0)=\sqrt2\pi\sqrt\kappa\,A_*$, Taylor expansion on this short seam yields
$$
 R(s)=1-\mu r_*L_0+O(\mu^2),\qquad
 R_s(s)=r_*+2\pi^2\kappa Q\,\mu L_0+O(\kappa^2\mu).
$$
Use $R_{ss}=-\pi^2(\widetilde w e^{2\beta s}-1)R$, $|s|\le C\mu$ and $R_{sss}=O(\mu+\kappa^{3/2})$ there. All estimates persist under one $y$ derivative and any fixed number of the parameter derivatives by the same Taylor expansions and the regular scalar equation.

Write $P_\perp$ for high projection. Since $c=1+O(\kappa^2)$, one has
$$
 \begin{aligned}
 f&=-\mu r_* P_\perp(L_0\phi_1)+O(\mu^2),\\
 h&=\mu P_\perp\big(b\phi_1'+2\pi^2\kappa Q L_0\phi_1\big)+O(\kappa^2\mu).
 \end{aligned}
$$
The first remainder has the $H^1_0(0,1)$ bound (both seam endpoints vanish), the second an $L^2$ bound. Put $b_n=\langle\phi_n,b\phi_1'\rangle=2n/(n^2-1)$. Then
$\langle\phi_n,L_0\phi_1\rangle=-2 b_n/(\pi^2(n^2-1))$ by twice differentiating $L_0\phi_1$.
Therefore
$$
 \frac{\|f\|_Y^2-\|h\|_{Y^{-1}}^2}{\mu^2}
 =\sum_{n\ge2}\frac{b_n^2}{\pi\sqrt{n^2-1}}
  \left[-1+\frac{\kappa}{n^2-1}(7Q+8Z_0^2)\right]+O(\kappa^2).
$$
Here $-7Q$ in the squared $h$ norm comes from $-8Q$ in the squared flux plus $Q$ in $Y_n^{-1}$. The other term follows from $r_*^2=2\pi^2\kappa(Z_0^2+O(\kappa))$. By (2) and $\|z\|_Y+\|z_-\|_Y=O(\mu)$, the self-form corrections are $O(\mu^3)$ and the squared dual correction $O(\mu^4)$. After multiplication by $m\kappa$ this proves (5).

For the differentiated remainder the last order estimates need justification directly of their undifferentiated signs. In the fixed $t,\eta$ coordinates the right homogeneous form controls the squared norm
$$
 \int |p_t|^2+[\kappa+\min(1,\mu t)]|p|^2+
           \|V_t\|^2+\|V_\eta\|^2\,dt .
$$
To see this repeat (4), spending $.47$ of the low kinetic coefficient and $.90$ of the $1-e^{-2\cdot.885\mu L}$ potential coefficient on the exponential comparison, increasing $Q+\delta/(2\kappa)$ by $.02$. This works since
$2.338[.47(.90\cdot.885)^2]^{1/3}>1.32+.195+.02$,
leaving both a positive potential fraction and a positive multiple of $\kappa e^{-2\cdot.885\mu L}$. The left high norm is standard $H^1$. Derivatives of the form are bounded in these norms: derivatives of $J-1,1-\Pi$ are $O(\min(1,\mu t))$ directly from $r=1-e^{-\mu t}$ and the exponential, those of $w-1$ are $O(\kappa)$, and the relative derivatives of the mixed coefficient cost $O(\mu)$. For the left potential the derivatives of $1-e^{-2\alpha t}$ are bounded and $O(\alpha t)$. Inverses on the fixed homogeneous space thus have bounded derivatives relative to the same base norms. The extension of any high datum of $Y$ norm $O(\mu)$ with those derivatives retains $O(\mu)$ in the table norms including extra fixed powers of $t$, since differentiating $e^{-tY_n}$ costs only polynomial factors in $t$ with a uniform exponential gap. In pairing the differentiated differences with a right test, the pure longitudinal, transverse and potential pieces still annihilate its first channel; only the mixed term and its square remain, each of order at least $\mu$. The undifferentiated low test factor is controlled against exponential decay by $|p(t)|\le\sqrt t\|p_t\|$. Thus $\mathcal R$ and its derivatives are $O(\mu^2)$ in the dual norm, and the self-form differences and derivatives are $O(\mu^3)$. This supplies the claimed differentiated orders in (5).

The comparison (1) places the finite error on a high seam rather than in the bulk. To pass to angular orientation one still needs the **differentiated** errors at useful finite $\kappa$ or a sign test directly at the three samples. Neither (2) nor the limiting sign of (5) alone licenses such a conclusion.

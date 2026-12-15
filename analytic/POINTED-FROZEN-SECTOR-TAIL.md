# Uniform large-slope curvature by a recentered sector and a frozen seam

**Finite pointed-cap comparison.** The proof uses one exact angular solution, a full high-mode correction by frozen strip extensions, and scalar inequalities. The companion short scalar replay uses exact arithmetic on Taylor bounds; no discretization of a PDE or interpolation of spectral samples is used. The arithmetic certification is part of the proof.

## 1. Statement

Use $m\ge1$ and $\alpha>0$ of the compact outer cap, **not** the physical runs of the altitude-one chart. Thus for longest side one and apex $(a_{\rm phys},h)$, $b_{\rm phys}=1-a_{\rm phys}\le .1$, we have
$$
 m=(a_{\rm phys}b_{\rm phys}-h^2)/h,\quad \alpha=\arctan(h/a_{\rm phys}),\quad
 \chi=m\alpha,\quad \mu=m^{-1},\quad k=\kappa=(2\pi^2m^2)^{-1/3}.
$$
Put $v_0=\mu^2=2\pi^2 k^3$, $w=1+2kQ$. On the box
$$
 0<\chi\le .1,\qquad 0<k\le .04,\qquad 0\le Q\le 1.15                         \tag{1}
$$
we show for the true cap
$$
 \boxed{G_Q>0,\qquad G_Q F_{QQ}-F_QG_{QQ}<0.}                                 \tag{2}
$$
This covers $m\ge125/(\sqrt2\pi)=28.1348848\ldots$ in the physical sector. Indeed the moving-sine comparison of the pointed extension through three (§2 of the note with $Q_3<1.10+\kappa$) places the true three levels in $0<Q<1.10+k\le1.14$. We also use the prescribed-trace form gap at $D=2.15$ from the larger pointed-window estimate, valid **before** eliminating the high channels, separately on each side. In particular none of the three samples has zero first trace. The compact-cap formula then gives strict negative log-ratio Jacobian in $(\log\alpha,\log m)$ and positive orientation in $(h,a_{\rm phys}-b_{\rm phys})$, by strict concavity of $F$ as a function of $G$. This is a local Jacobian result, not by itself global uniqueness.

Here is the notation for (2). $Z$ is the prescribed-first-trace minimum of the compact cap, scaled by $mk$, and
$$
 T=m\partial_m|_{\alpha,w},\qquad L=\alpha\partial_\alpha|_{m,w}.
$$
With $\nu=\pi/\alpha$, put
$$
 I=2\nu\int_0^\infty e^{-2\nu t}K_0(2\nu\sqrt w\sinh t)\,dt,\qquad C=(1-I)/k.
$$
Primes on $I$ in this note differentiate in $\log w$, i.e. **half** the Euler derivative in the argument of $K_0$. Set
$$
 D_0=Z^2+Q,\quad B=D_0-\chi w Z_Q>0,\quad
 M=(T-1/3)Z,\quad N=C D_0+\chi\{LZ-(1+2I')Z-2\chi k I''\}.
$$
Then $F=M/B,\ G=N/B$. In a column $(b_0,b_1,b_2)^\mathsf T$ use the divided $Q$-jets $b_i=\partial_Q^i b/i!$. Here and below the indicated shape operation, if any, is taken **before** the $Q$ jet. We prove
$$
 B_0 N_1-B_1 N_0>.18,\qquad -\det[B,N,M]>.0016.                              \tag{3}
$$
In the first inequality the subscripts mean jets of $B,N$, not the earlier symbol $D_0$. These two left sides are $B^2G_Q$ and $-B^3(G_Q F_{QQ}-F_QG_{QQ})/2$.

## 2. Scalar model and target errors

Use the exact short-tip solution of the opposite-sector trial. To recall the construction, in the log strip $v<g(y)$, $0<y<1$ where $g(y)=-\alpha^{-1}\log(\cos\alpha y-m\sin\alpha y)$, put
$$
 P=(e^{\alpha(v+iy)}-1)/\alpha,\quad B_*=(m+i)\frac{\sin\alpha}{\alpha(\cos\alpha-m\sin\alpha)},\quad
 \beta=\arctan\mu-\alpha,\quad \beta(s-i\tau)=\log((B_*-P)/B_*).
$$
On $v>0$ the short sector $s\le0,0\le\tau\le1$ contains the cap; the solution is positive by the opposite-sector comparison. With $\phi(y)=\sqrt2\sin\pi y$ use $W=R(s)\phi(\tau)$,
$$
 R(s)\ \propto\ J_{\pi/\beta}(\pi\sqrt w\,|B_*|e^{\beta s}),\quad R(s_0)=1,
 \quad s_0=-\mu\ell,\quad \ell=\tfrac13+\tfrac1{4\pi^2}.
$$
This recentering cancels the first-order trace drift because $\ell=\int_0^1(y-y^2/2)\phi^2dy$. Put
$$
 d=m\beta,\quad \Lambda=\log\left(\frac{\beta}{\sin\beta}\frac{\sin\alpha}{\alpha}\right)+\beta s_0,\quad
 w_*=we^{2\Lambda},\quad q_*=(w_*-1)/(2k),\quad
 a=R_s(s_0),\quad A=mk a,\quad \widehat Z=A+k/2 .
$$
The $k/2$ term is the projected normal tilt at the seam. The scalar calculation in §7 gives the following input bounds (each entry bounds an absolute divided jet):
$$
 \begin{array}{c|rrrr}
 &0&1&2&3\\\hline
 a &.70&1.40&1.10&1.20\\
 Ta,\ La&1.05&2&3.30&-
 \end{array}                                                              \tag{4}
$$
We show the transfer estimate
$$
 \begin{split}
 |(Z-\widehat Z)_i|&<.0015\qquad(0\le i\le3),\\
 |[(T-1/3)(Z-\widehat Z)]_i|,\ |[L(Z-\widehat Z)]_i|&<.007\qquad(0\le i\le2).
 \end{split}                                                             \tag{5}
$$
At (1) the recentered *single-sector* model with these errors suffices for (3); §7 gives the scalar calculation. In particular none of the estimates below needs a differentiated Airy comparison inequality.

## 3. Absolute jet bookkeeping and seam geometry

A pair $(p,q)$ denotes an upper bound for the value norm and the norm after **either** $\partial=T,L$. Both rows can be lists of nonnegative divided $Q$-jet bounds, with orders 0 through 3 in the value row and 0 through 2 in the shape row. Missing higher entries in an energy-independent coefficient are zero. All products in the majorants use convolution, dropping orders above the required ones and second shape derivatives. The unused third energy entry in a shape row is immaterial. For an error pair $E$ with $E_{00}<1$, $(1-E)^{-1}$ means geometric convolution, obtained by triangular back substitution. These are the conventions of class H in the replay. We write $\preceq$ for this coefficientwise majorization. In majorants, the symbols $\mu,v_0$ themselves mean
$$
            (.03555,.03555),\qquad (.001265,.00253),
$$
respectively. Untagged numerical multipliers are constants. Sup norms are used unless another norm is indicated.

On the seam $v=0$ put
$$
 b=1-y,\quad l=y-y^2/2-\ell,\quad e=s-s_0=\mu u,\quad
 d_s=-s_y/(\mu b),\quad J_s=\tau_y,\quad U=(J_s-1)/v_0,\quad
 \psi=\phi(\tau).
$$
Use $\psi'=\phi'(\tau)$, not the $y$ derivative. The following geometry estimates will be used:
$$
\begin{array}{c|cc}
 &0&\partial\\\hline
 d_s-1&1.6 v_0&4v_0\\
 (u+l)/v_0&.8&3.6\\
 u&.361&.004\\
 \|u\phi\|_2&.095&.004\\
 U&.68&.10\\
 \int U\phi^2&.057&.02\\
 (\tau-y)/v_0&.134&.017\\
 (\psi-\phi)/v_0&.60&.08\\
 (\psi'-\phi')/v_0&1.88&.25
\end{array}                                                               \tag{6}
$$
In the first line $v_0$ in each cell is an ordinary value multiplier. For verification let $D_*=\cos\alpha-m\sin\alpha$, $d_*=(1-D_*)/\chi=\mathrm{sinc}(\alpha)+\chi v_0(1-\cos\alpha)/\alpha^2$, and
$z=v_0D_*\,\mathrm{sinc}^2(\alpha b/2)b^2/d_*^2$. The logarithm gives
$$
 d_s=\frac{D_*}{d\,d_*^2}\frac{\mathrm{sinc}(\alpha b)}{1+z},\quad
 J_s=\frac{D_*}{d\,d_*}-v_0 b^2\frac{D_*}{d\,d_*}\frac{1+D_*}{2d_*^2}
                       \frac{\mathrm{sinc}^2(\alpha b/2)}{1+z}.
$$
The sine and arctangent series with $|\partial\alpha|\le\alpha,\ |\partial\chi|\le\chi,\ |\partial\mu|\le\mu$ give $|d_*-1|,|\partial d_*|$ bounded by $(.05,.11)$ times the value of $v_0$ and the corresponding bounds for $d-(1-\chi)$ are $(.334,.67)v_0$. Hence $D_*/d-1$ costs $(.38,.84)v_0$ and $z$ costs $(1.001,2.11)v_0$. This gives the first line. Integrate using $s(0)=0$; for the second line allow the denominator derivative $|\partial v_0|\le2v_0$. Use $\|l\phi\|_2<.093$ and $\|(l\phi)'\|_2<.61$ from direct integration; the latter squared is $\pi^2\|l\phi\|^2+\|b\phi\|^2$.

The coefficient of $v_0 b^2$ subtracted in $J_s$ differs from $1-\chi/2$ by at most $(2,4)v_0$ in the same value/derivative notation. Since $\int J_s=1$, $U$ differs from $(1-\chi/2)(1/3-b^2)$ by at most $(4,8)v_0$. Use $\int(1/3-b^2)\phi^2=1/(2\pi^2)$ and the primitive bound $2/(9\sqrt3)$ for $1/3-b^2$. For the last two rows write the differences as the displacement times the integral of the derivative along the segment, using $|\phi'|<4.45,\ |\phi''|<14,\ |\phi'''|<44$.

Here are useful consequences, now in $L^2$:
$$
\begin{array}{c|cc}
 &0&\partial\\\hline
 J_s\psi&1.002&.005\\
 d_s\psi&1.004&.008\\
 b d_s\psi'&1.96&.019\\
 V_0=(J_s\psi-\phi)/v_0&1.30&.15\\
 (d_s\psi-\phi)/v_0&2.3&7.5\\
 (J_s\psi'-\phi')/v_0&4.1&.50\\
 b(d_s\psi'-\phi')/v_0&5.1&14.5
\end{array}                                                               \tag{7}
$$
Use the sharper $|\partial U|\le .05(2/3)+8v_0<.044$ from the preceding mean-zero expansion, $\|\phi'\|_2=\pi,\ \|b\phi'\|_2<1.95$ and the normalized pair $(1.6,7.2)$ for $(d_s-1)/v_0$. For example the last derivative costs at most $.25+7.2(1.95+1.88v_0)+1.6(2\cdot1.88+.25)v_0$. From (6)–(7),
$$
 \frac{\int\phi J_s\psi u}{v_0}\preceq(.94,3.7),\qquad
 \tfrac12\int |\phi J_s\psi|u^2\ \text{costs at most }(.005,.0006).
                                                                            \tag{8}
$$
In the latter statement differentiated terms may be estimated absolutely before integration. For the first write the integral after division as $\int\phi^2(u+l)/v_0+\int\phi V_0 u$. For the second use $J_s\psi=\phi+v_0 V_0$ and the weighted $u$ bound.

## 4. Transferring the mode and its high traces

Use $r=R(s_0+e)$, $r'=R_s(s_0+e)$, and include intermediate displacements $\theta e$, $0\le\theta\le1$. The ODE is $R_{ss}=-K R$, $K=\pi^2(w_*e^{2\beta\theta e}-1)$. Use $K'$ for the derivative in the displacement. The bounds are
$$
 K\preceq([.79\cdot1.15+.017,.80],[.038,.0026]),\qquad
 K'\preceq([.78,.058],[.80,.059]).
$$
Indeed $|\Lambda|\le.20 v_0,\ |\partial\Lambda|\le.41v_0$ by the formulas in §7, $|\partial\beta|\le\mu$ and $|\partial e|\le.365\mu$. Thus $|2\Lambda+2\beta\theta e|\le1.122v_0$ and its shape derivative costs at most $2.272v_0$. Both shape operations fix $w$.

For the following majorants use $j=(.361,.004)$ for $u$, $f_0=(.095,.004)$ for $u\phi$, and $a$ for its table in (4). The majorant for $r$, and those for $(r-1)/\mu,\ (r'-a)/\mu,\ \phi(r-1)/\mu$ (last in $L^2$), respectively, are
$$
 \begin{split}
 \mathcal P&=(1+a\mu j)(1-\tfrac12K(\mu j)^2)^{-1},\\
 r_x&=aj+\tfrac12\mu j^2K\mathcal P,\qquad
 r_y=K\mathcal P j,\qquad r_0=f_0(a+\tfrac12\mu jK\mathcal P).
 \end{split}
$$
These follow by integrating the radial equation twice; e.g.
$r=1+ae-e^2\int_0^1(1-\theta)(KR)(s_0+\theta e)d\theta$. Use the same estimates for any smaller displacement.

At the seam let
$$
 W=c\phi+f,\qquad -W_v=J_s r'\psi+\mu b d_s r\psi'=d_p\phi+h,\qquad
 f,h\perp\phi .
$$
Here $c=\int\phi r\psi$, and the normal flux uses the Cauchy–Riemann equations. By the same Taylor identity and $\int l\phi^2=0$,
$$
 c-1\preceq C_0=v_0\left[a\mu(.8,3.6)+\tfrac12 f_0^2 K\mathcal P+(.60,.08)\mathcal P\right],
                   \qquad C_b=(1-C_0)^{-1}.
$$
An important cancellation for the **derivative** is
$$
 r'-ar=-(K(0)+a^2)e-e^2\int_0^1(1-\theta)
                 [K'R+K(R_s-aR)](s_0+\theta e)d\theta ,
$$
where $K(0)$ is at displacement zero. In
$$
 X=\frac{d_p-(a+\mu/2)c}{v_0}
   =a\int\phi\psi r U+
      \int\phi J_s\psi\frac{r'-ar}{v_0}
      +\frac1\mu\int\phi r(bd_s\psi'-\psi/2)
$$
the three terms are bounded, respectively, by
$$
 \begin{split}
 X_1&=a[(.057,.02)+(.68,.10)\{\mu r_x+v_0(.60,1.2)\mathcal P\}],\\
 X_2&=\mu(.94,3.7)(K+a^2)+(.005,.0006)[K'\mathcal P+K\mu(r_y+a r_x)],\\
 X_3&=\mu(5.6,16)\mathcal P+1.883\,r_0.
 \end{split}                                                            \tag{9}
$$
In the first term use $\psi r-\phi=\phi(r-1)+r(\psi-\phi)$; the second uses (8). In the third, $b\phi'-\phi/2$ is orthogonal to $\phi$ with norm below $1.883$, and the difference of the two parenthesized expressions divided by $v_0$ has norm at most $(5.6,16)$ by (6)–(7).

Freeze the higher frequencies at $w=1$, writing $Y_n=\pi\sqrt{n^2-1}$ for $n\ge2$. For the trace errors write $\|\cdot\|_Y^2=\sum_{n\ge2}Y_n|\cdot_n|^2$ in normalized transverse sines and analogously for $Y^{-1}$. Then
$$
 \begin{split}
 g&=\mu(.60,.08)\mathcal P+v_0(.8,3.6)a+\tfrac12\mu f_0 j K\mathcal P,\\
 g_y&=\mu(1.004,.008)r_y+a v_0(2.3,7.5)+\mu(4.1,.50)\mathcal P\\
      &\hspace{25mm}+3.142[a v_0(.8,3.6)+\tfrac12\mu j^2K\mathcal P],\\
 \|f/\mu\|_Y&\preceq F_0=.24 a+\operatorname{sqrtprod}(g,g_y),\\
 \|h/\mu\|_{Y^{-1}}&\preceq H_0=.74+.43[\mu(1.30,.15)a
         + f_0(1.002,.005)K\mathcal P+v_0(5.1,14.5)+\mu(1.96,.019)r_x].
 \end{split}                                                            \tag{10}
$$
A norm with a jet bound here means that **each derivative of the underlying field** is bounded in that norm. The operation sqrtprod takes the geometric mean separately at each jet position, not by convolution.

To see (10), $g,g_y$ bound in $L^2$ the field $G=(r\psi-\phi)/\mu+a l\phi$ and its $y$ derivative: expand
$$
 G_y=-b d_s \psi (r'-a)-a b(d_s\psi-\phi)
       +r(J_s\psi'-\phi')/\mu+[(r-1)/\mu+al]\phi'.
$$
Use $\|P_\perp g_1\|_Y^2\le\|g_1\|\|g_1'\|$ for an endpoint-zero field and $\sqrt{.093\cdot.61}<.24$. For $h/\mu$ subtract $a\phi/\mu+b\phi'$ from the full divided flux before projection. The four terms use (7) and the bound on $(r'-a)/\mu$ with $u\phi$ in the leading factor: for the latter replace the apparent $f_0(1.002,.005)$ by the direct bound for $u J_s\psi$,
$$
 \|uJ_s\psi\|_2\le\|u\phi\|_2+v_0\|u\|_\infty\|V_0\|_2 .
$$
More explicitly $\|u\phi\|_2<.093+.8v_0$, $|\partial u|\le2v_0$, so this last bound and its derivative are below the stated product. Finally $Y_2>5.44$ gives the multiplier $.43$, and $\|P_\perp b\phi'\|_{Y^{-1}}<.74$ using the coefficient $4/3$ at $n=2$, total high squared norm $<3.54$ and $Y_3>8.88$.

## 5. The entire frozen seam, with errors

Use the straightened physical strips of the opposite-sector trial. To distinguish the cap variable from the radial solution, write $r_c=1-e^{-\mu t}$ and $y=1-(1-\eta)e^{-\mu t}$ on the right, $v=g(r_c)$; on the left use $v=-t,\ y=\eta$. Write $J=g'(r_c)/m,\ \Pi=e^{2\alpha g(r_c)-2\mu t}$ and $b=1-\eta$. Before scaling the forms are
$$
 \begin{split}
 \mathcal A_R(u)&=\int J^{-1}|u_t-\mu b u_\eta|^2+
             J(|u_\eta|^2-\pi^2w\Pi |u|^2),\\
 \mathcal A_L(u)&=\int |u_t|^2+|u_\eta|^2-\pi^2w e^{-2\alpha t}|u|^2.
 \end{split}
$$
Only the high channels remain on the left. Let $\Delta_R,\Delta_L$ subtract from each form the straight form at $w=1$, i.e. $\int|u_t|^2+|u_\eta|^2-\pi^2|u|^2$. For
$$
 z_\pm=\tfrac12(f/\mu\ \pm Y^{-1}h/\mu),\qquad E z=e^{-tY}z,
 \quad \|z_\pm\|_Y\preceq z_b=(F_0+H_0)/2,
$$
use $W-\mu E z_+$ on the right, $\mu E z_-$ on the left. In particular **the extensions are independent of all parameters except through their data**. Set $\mathcal A=\mathcal A_R+\mathcal A_L$ on the matched homogeneous space with first trace zero,
$$
 \mathcal U(u)=-\Delta_R(Ez_+,u_R)+\Delta_L(Ez_-,u_L),\qquad
 \mathfrak E=\langle\mathcal U,\mathcal A^{-1}\mathcal U\rangle.
$$
Green's identity and completion of squares as in the opposite-sector trial give exactly
$$
 Z-\widehat Z=k\mu\left[\frac Xc+
     \frac{\tfrac12(\|f/\mu\|_Y^2-\|h/\mu\|_{Y^{-1}}^2)
             +\Delta_R(Ez_+)+\Delta_L(Ez_-)-\mathfrak E}{c^2}\right].         \tag{11}
$$
Indeed the frozen conormals cancel the high mismatch since $Yz_+-Yz_-=h/\mu$, and the frozen bulk terms vanish on each high extension. The term $\langle f,h\rangle$ in the energy of $W$ cancels the mixed term in its correction. Freezing at $w=1$ changes the two $\Delta$ forms, not this cancellation.

For unit $Y$ data the $L^2$ norms of $E,E_t,E_\eta$ and of $t$ times these three are bounded respectively by
$$
 (.130,.708,.817),\qquad (.017,.092,.107)
$$
by integration of exponentials. For a unit $\mathcal A$ test write $u_R=p(t)\phi+V(t,\eta)$ with $V\perp\phi$. The opposite-sector trial §3, inequality (4), gives
$$
 \|(u_R)_t\|\le1.87,\quad\|V_\eta\|\le1.46,\quad\|V\|\le.233,\qquad
 \|u_L\|\le1/5.35 .
$$
Indeed $J\le1.114$, and on the left use $\pi\sqrt{4-w}>5.35$. In a diagonal pairing with an extension the first test channel disappears; for the mixed shear and its square use the one-dimensional Hardy estimate $\|p/t\|\le2\|p_t\|$ as $p(0)=0$.

The resulting uniform bounds are
$$
 \begin{aligned}
 \Delta_R(E z_+)+\Delta_L(E z_-)&\preceq S=([.08,.028],[.08,.001])z_b^2,\\
 \|\mathcal U\|_{\mathcal A^{-1}}&\preceq U_b=([.20,.05],[.25,.002])z_b .
 \end{aligned}                                                            \tag{12}
$$
Here are details for reproducing them. Let $m_0=.03555$ in the following estimates; in each of the four rows bound the coefficients for the value, shape, $Q$ derivative and $Q$ derivative after shape respectively. The first number $\gamma$ bounds the pure derivative coefficient differences after multiplication by $m_0t$. The right and left potential differences cost $\pi^2(\gamma_R m_0t+\delta_R)$ and $\pi^2(\gamma_L m_0t+\delta_L)$. The mixed and shear-square coefficients cost $\gamma_M m_0,\ \gamma_S m_0^2$ (each mixed term). The rows are
$$
\begin{array}{c|rrrrrrr}
 &\gamma&\gamma_R&\delta_R&\gamma_L&\delta_L&\gamma_M&\gamma_S\\\hline
 0&.114&2&.092&.2&.092&1&1\\
 \partial&.30&4(1.092)&0&.2(1.092)&0&1.3&2.3\\
 Q&0&0&.08&0&.08&0&0\\
 \partial\ \text{then }Q&0&.32&0&.016&0&0&0
\end{array}
$$
In fact $J=(1+\mu\tan(\alpha r_c))/(1-\tan(\alpha r_c)/\mu)$, $J_r=\chi(J^2+\mu^2)$, $|\partial r_c|\le r_c$. Thus $1\le J\le1+.114r_c$, $|\partial\log J|\le.25r_c$. Also $|\partial\log\Pi|\le2.45\mu t$, $\Pi\le e^{-1.77\mu t}$, $J\Pi\le1$, $1-J\Pi\le2\mu t$. For instance $\alpha g=-\log(\cos(\alpha r_c)-m\sin(\alpha r_c))$ has derivatives at fixed $r_c$ bounded by $.112r_c$ for $T,L$, and its $r_c$ derivative is $\chi J\le.112$. These prove the coefficient rows.

At unit data an upper bound for the sum of absolute self terms is
$$
 \gamma m_0(.092\cdot.708+.107\cdot.817)
 +9.87[(\gamma_R+\gamma_L)m_0\cdot.017+(\delta_R+\delta_L).130]\cdot.130
 +2\gamma_M m_0\cdot.817\cdot.708+\gamma_Sm_0^2\cdot.817^2 .
$$
For the dual pairing use
$$
 \begin{split}
 &\gamma m_0(.092\cdot1.87+.107\cdot1.46)
  +9.87[(\gamma_R m_0\cdot.017+\delta_R\cdot.130).233+
               (\gamma_L m_0\cdot.017+\delta_L\cdot.130)/5.35]\\
 &\quad+\gamma_Mm_0(.817\cdot1.87+.708\cdot1.46+2\pi\cdot.092\cdot1.87)
     +\gamma_Sm_0^2(.817\cdot1.46+2\pi\cdot.107\cdot1.87).
 \end{split}
$$
The self entries are below $(.076,.061,.027,.00027)$, the dual entries below $(.187,.186,.044,.00047)$, proving (12) by convolution. The self calculation also bounds absolute polarized pairings for two different extension data, as needed for that convolution.

## 6. Inverse-form cost

All operations in (11) can be differentiated on the fixed straightened strips at each positive shape. The homogeneous energy is coercive there: the right estimate (4) of the opposite-sector trial gives the derivative and high-channel controls and the prescribed-trace gap controls the remaining weighted mass. The unweighted mass on the right is then bounded by the transverse energy by Poincaré. The coefficient derivatives are bounded as below; the fixed-domain seam formulas and the radial equation give the differentiated data. One can thus differentiate (11) itself, without assuming differentiability of a mode-by-mode approximation of the true solution.

At fixed positive parameters the full homogeneous forms obey the following estimates relative to $\mathcal A$:
$$
 \|\mathcal A_Q\|_{\mathcal A}\le(2.15-Q)^{-1},\qquad
 \|\partial\mathcal A\|_{\mathcal A}\le5,\qquad
 \|(\partial\mathcal A)_Q\|_{\mathcal A}\le.55 .                             \tag{13}
$$
Both $\mathcal A,\partial\mathcal A$ are affine in $Q$. For the first inequality use the cap gap. Write $D=2.15$, $\mathcal A_0=\mathcal A|_{Q=0}$, so $\mathcal A_0\le D\mathcal A/(D-Q)$. On the right let $S_0,V$ be the longitudinal square and the remaining term of $\mathcal A_0$. Then $V\ge\int J\pi^2(1-\Pi)u^2$ and $\int J|u_\eta|^2\le V+\mathcal A_{0,R}/(2kD)$. The shape derivative of the square costs at most
$$
 .25 S_0+2\mu\sqrt{S_0\int J|u_\eta|^2}
       \le.25 S_0+.19\mathcal A_{0,R}.
$$
Use $|\partial\Pi|\le1.4(1-\Pi)$ by the exponential bound, giving a cost $1.65 V$ for the derivative of $V$. The remaining term costs at most $.25(Q/D)\mathcal A_{0,R}+1.4(.092)V$. For its mixed derivative use $.25/(D-Q)+1.4(.08)D/(D-Q)<.55$ relative to $\mathcal A_R$. On the left the only nonzero derivative is the $L$ derivative of the potential; use $2\alpha t e^{-2\alpha t}\le1/e$ and $\int |u_\eta|^2\ge4\pi^2\int|u|^2$ there. This proves (13) as quadratic forms and hence in the corresponding operator norms.

Let $U_0,U_1$ be the two rows of $U_b$ in (12), and set
$$
 V_{-1}=0,\qquad V_i=(U_0)_i+V_{i-1}/(2.15-1.15).
$$
This $V$ bounds the value jets of $\mathcal A^{-1}\mathcal U$ in $\mathcal A$ norm by the affine pencil and (13). Differentiate the paired expression for $\mathfrak E$ before taking $Q$ jets. By (13) its pair is bounded by
$$
 E_b=(U_0 V,\ 2U_1 V+[5,.55]V^2)
$$
where single-row products are ordinary convolution. Combining with (11) proves (5) by the majorant
$$
 (.001423,.002846)\left[
    (X_1+X_2+X_3) C_b+\{\tfrac12(F_0^2+H_0^2)+S+E_b\} C_b^2
                       \right].                                           \tag{14}
$$
In fact $(T-1/3)(k\mu)=-2k\mu$, $L(k\mu)=0$. The four value entries of (14) are below $.00115,.00091,.00089,.00108$, and the first three shape entries below $.00460,.00454,.00630$. The routine bound in the companion replay gives these convolutions with upward rounding.

## 7. Scalar verification of (4) and (3)

This section involves only elementary real-variable inequalities. As in §2 use $A=mkR_s(s_0)$, $P_*=A^2+q_*$ and $I_*,C_*$ at order $\pi/\beta$ and argument $w_*$. Then
$$
 \begin{split}
 J_*&=(1+2I_*')A+C_*P_*/d-2dk I_*'',\\
 A_Q&=-P_*/(dw),\\
 (T-1/3)A&=-J_*/((1+v_0)d)-P_*T\Lambda/(kd),\\
 LA&=-\chi J_*/d-P_*L\Lambda/(kd).
 \end{split}                                                            \tag{15}
$$
These are the recentered-sector identities of the affine-support note: differentiate the Bessel Riccati equation using the log-order identity of the compact cap. Explicitly the differential is $dA=A\,d\log(mk)+J_*\,d\log\beta-[P_*/(2dk)]d\log w_*$, where in the denominator $d$ denotes $m\beta$, not a differential. The derivative of $a=A/(mk)$ uses the last two rows divided by $mk$; $1/(mk)=\sqrt{2\pi^2k}<.889$.

### 7.1. Scalar ingredients

All formulas are used throughout the closed coordinate ranges at their removable limits. The routine radial uses the following enclosures:
$$
 \begin{array}{rl}
 d=&1-\chi+v_0(-1/3+v_0/5-v_0^2/7+v_0^3/9\ \pm10^{-11}),\\
 \Lambda/v_0=&(d^2-\chi^2)/6+v_0(d^4-\chi^4)/180-d\ell\ \pm3\cdot10^{-9},\\
 T\Lambda/v_0=&\ell(d+i_0)-d i_0(1/3+v_0d^2/45)\ \pm6\cdot10^{-9},\\
 L\Lambda/v_0=&\chi[\ell-(d+\chi)/3-v_0(d^3+\chi^3)/45]\ \pm10^{-9},\qquad
 i_0=(1+v_0)^{-1}.
 \end{array}                                                            \tag{16}
$$
Use $T\beta=-\mu/(1+v_0)$, $L\beta=-\alpha$. For $x\le.03555$, the residuals of $\log(x/\sin x)$ after $x^2/6+x^4/180$ and of $1-x\cot x$ after $x^2/3+x^4/45$ are at most $.00036x^6,.00213x^6$ respectively, directly from the sine and cosine series (or integrate the second bound to obtain the first). This proves (16) with the alternating arctangent series. In particular $-.193<\Lambda/v_0<-.188$, $|T\Lambda/v_0|,|L\Lambda/v_0|<.41$. For $z=2\Lambda$ use $(e^z-1)/z=1+z/2+z^2/6+z^3/24\pm10^{-14}$, so
$q_*=Q+2\pi^2 k^2(\Lambda/v_0) w(e^z-1)/z$.

To enclose $A$ **in value only**, put
$$
 u=2k q_*,\qquad H=\tfrac32\int_0^1\frac{y^{3/2}}{1+uy}\,dy,\quad
 p=(1-uH)^{-1/3},\quad
 \nu_s=2kd^{2/3},\quad \xi=q_*/(d^{2/3}p^2),\quad
 \eta=\frac{1-H/(1-uH)}{4p}.
$$
The first-angular Liouville comparison gives, for some $0\le t\le \nu_s^2/16$,
$$
       A=d^{1/3}p\left[\frac{\mathfrak B'(\xi-t)}{\mathfrak B(\xi-t)}
                               -\nu_s\eta\right],\qquad
       \mathfrak B(x)=\operatorname{Ai}(-x)/\operatorname{Ai}(0).
                                                                            \tag{17}
$$
Indeed $p^{-3}=(3/2)\int_0^1\sqrt y/(1+uy)\,dy$, so the exact Liouville shear $(1+u-p^3)/(4up)$ equals the displayed $\eta$. The Schwarzian inequalities $0<\mathcal R<1/16$ from the two-cone Liouville comparison hold also on the forbidden side $u<0$. Sturm comparison of the decaying lines gives (17) there as well as for $u\ge0$, since $|\xi-t|<1.5$ is before the first Dirichlet pole. No division by $\sqrt{\xi}$ is needed. Formula (15), not differentiation of (17), now gives all required jets.

For the scalar pressure terms let $b=\chi$ or $d$, $q=Q$ or $q_*$, $u=2kq$, with $\nu^{-2}=2b^2k^3$. Put $I_\infty=\int_0^1(1+uy^2)^{-1}dy$, with primes equal to $(1+u)\partial_u$. Then
$$
 \begin{split}
 C&=(1-I_\infty)/k-\frac{b^2 k^2}{12}
           (4I_\infty'+12 I_\infty''+8 I_\infty''')\ \pm10^{-7},\\
 |I^{(j)}-I_\infty^{(j)}|&\le(3,7,19,64)_j\,10^{-6},\qquad 1\le j\le4 .
 \end{split}                                                            \tag{18}
$$
Here $I,C$ stand also for their starred versions as applicable. To check put $X=x\partial_x$ on $K_0(x)$ and $M_j=\sup|X^j K_0|$. Then $M_1\le1$ by the Bessel derivative or the positive integral for $K_1$; for $j\ge2$ use
$$
 X^j K_0=x^2(X+2)^{j-2} K_0,\qquad
 x^{i+2}|K_0^{(i)}|\le((i+2)/e)^{i+2}
$$
by $K_0(x)=\int_0^\infty e^{-x\cosh y}dy$ and $\int_0^\infty\mathrm{sech}^2y\,dy=1$. This gives $M_{2,3,4,5}\le.542,2.43,13.58,93.2$. After changing $s=2\nu t$ in $I$, the argument $\sqrt{1+u}\,s$ is multiplied by $\mathrm{sinhc}(s/(2\nu))$. Its log increment lies between $a-a^2/2$ and $a=s^2/(24\nu^2)$ by the series. Hence the derivative errors are at most $M_{j+1}/(12\nu^2 2^j)$. For the value the first increment integrates to
$X(X+1)(X+2)I_\infty/(24\nu^2)$, using two integrations by parts with the $e^{-s}$ weight and $X=2(1+u)\partial_u$ on this integral. The error is at most $(M_1+M_2)/(48\nu^4)$ by the fourth moment of that weight. Divide by $k$ to obtain (18). All jets of these functions follow by direct log differentiation: for either argument $\partial_Q\log(1+u)=2k/w$.

### 7.2. A reproducible scalar inequality check

The attached triangle_frozen_sector.py uses only Python's standard library. Its inputs are the preceding formulas, not fitted numbers. The following details specify the arithmetic for independent reproduction.

* Use $\pi^2=9.86960440109\pm10^{-11}$. For $|u|\le.11$ take the first fourteen coefficients $3(-1)^n/(2n+5)$ in $H$, with tail $<4\cdot10^{-14}$. Binomial powers $\pm1/3$ at 1 use degrees through 13 with remainder $<5\cdot10^{-14}$ for displacement at most $.11$. Use $\mathfrak B(0)=1,\ \mathfrak B'(0)=.7290095\pm.0000025$ from the Airy slope bounds, recurrence $b_n=-b_{n-3}/[n(n-1)]$ through degree 26; both value and derivative tails are $<10^{-11}$ up to $1.5$ by residue-class geometric bounds.
* Use $I_\infty=\sum(-u)^n/(2n+1)$ through degree 16. In the replay each log derivative is truncated at one lower degree: at step $j$ the exact Taylor coefficients through $16-j$ are kept. For absolute tail bounds put $b_{0,i}=1/(2i+1)$, $b_{j+1,i}=i b_{j,i}+(i+1)b_{j,i+1}$. For $j=1,2,3,4$, summing $b_{j,i}(.11)^i$ from $i=17-j$ to $22$ gives respectively less than $5.02\cdot10^{-16},1.43\cdot10^{-13},3.67\cdot10^{-11},8.514\cdot10^{-9}$. Beyond this use $b_{j,i}\le 16(i+4)^4/(2i+1)$ and twice the first majorant term ($<4\cdot10^{-17}$), giving $<10^{-8}$ overall for each derivative. For $(1-I_\infty)/k$ cancel $u/k=2q$ first; the omitted series is below $10^{-14}$ and covered together with the integral remainder by the $10^{-7}$ radius.
* The only subdivisions are two equal intervals each in $\chi$ and $k$ and twelve in $Q$. Use centered total-degree-five polynomials in the three independent variables normalized on each interval to $[-1,1]$, with an added uniform radius. Coefficients are integers in units $2^{-76}$. Multiplication charges in absolute value every product of combined degree above five, every term containing a radius, and one rounding unit per coefficient. An approximate polynomial reciprocal $r$ for $x$ uses the verified error $\|rx-1\|/\inf|x|$. Bounds use the constant coefficient plus or minus all nonconstant absolute coefficients and the radius. No radius is differentiated. The resulting maxima for (4) are below $(.650,1.192,.809,.735)$ and $(.937,1.820,2.775)$ respectively.
* For the determinant check, first insert $\widehat Z$ without transfer errors and compute the negative determinant $D_{\rm nom}$. The minimum certified lower bound is $>.00469$. Next add (5) as independent radii to each of the three types of jet. This gives the first inequality in (3) directly. For the second, apply the mean-value inequality on the segment from the model jets to the true jets, enclosing the entire gradient in these enlarged radii. Explicitly the cofactor columns of the positive determinant are $N\times M,M\times B,B\times N$. For variations of the $Z$ jets the first column varies as $2Z\,\delta Z-\chi w(\delta Z)_Q$ and the second as $[2 C Z-\chi(1+2I')]\delta Z$. The remaining variations are directly $\chi\,\delta(LZ)$ and $\delta M$ in the second and third columns. Charge the sum of the absolute cofactor contractions times the corresponding radii within each scalar group. The smallest lower bound after this debit exceeds $.00164$.

This proves (3), hence (2), uniformly without a lower cutoff in $\chi$ or $k$. Positivity of either limiting parameter is needed only to use the original cap and shape coordinates. The proof says nothing about an arbitrary comparison triangle outside this sector in the absence of a separate level-set assembly.

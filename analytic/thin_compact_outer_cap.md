# A compact cap chart for the outer thin corner

This is an analytical reduction, not a claim of the missing determinant sign. It gives a fixed, pole-free window in which to study the still-uncovered pointed regime, and actual angular and radial sample slopes **without solving any virtual-wall-zero equation**. It is complementary to the virtual-wall curvature formulation. The pressure calculation arrived directly via the angular virial approach; here we use a log-order Riccati identity.

## 1. Uniform coordinates

Normalize the longest side to length one, apex $(a,h)$, $b=1-a$. We treat
$$
 0<b\le1/10,\qquad m=\frac{ab-h^2}{h}\ge1,\qquad
 \alpha=\arctan(h/a),\quad \chi=\alpha m,\quad \kappa=(2\pi^2m^2)^{-1/3}.
$$
Thus $0<\chi\le b\le.1,\ 0<\kappa<.371$. Put $R_0=\sqrt{a^2+h^2}$, $W=\lambda\alpha^2R_0^2/\pi^2$, $Q=(W-1)/(2\kappa)$. Our assertions are:
1. The first three levels lie in $0<Q<1.70$.
2. On the whole slab $0\le Q\le1.80$ the cap with closed-channel continuation and **prescribed first trace** has a coercive homogeneous form. Thus its admittance $Z$ below has no poles there. The first three true levels are simple.
3. Two sample slopes $F,G$ on this box, given by (6) below, suffice for actual angular order. The curvature inequality (7) is not yet proved on the box.

In polar logarithmic coordinates at the left tip, the physical point is
$$
 R_0 e^{\alpha v+i\alpha(1-y)},\qquad
 0<y<1,\quad v<g(y)=-\alpha^{-1}\log(\cos(\alpha y)-m\sin(\alpha y)).
$$
Indeed the right side of the triangle has equation $x+(b/h)y_{\rm phys}=1$. The eigenvalue equation is $(-\Delta-\pi^2 W e^{2\alpha v})U=0$ with Dirichlet boundary. For $v>0$ set
$$
 z=e^{-\kappa t},\quad y=1-z\eta,\quad v=V(t)=g(1-z),\quad
 J(y_*)=g'(y_*)/m,\quad J=J(1-z),\qquad 0<\eta<1,\quad t>0.
$$
The cap form times $m\kappa$ becomes
$$
 \int_0^\infty J^{-1}\|U_t+\kappa\eta U_\eta\|^2+
 \frac{J}{2\kappa}
 \big[\pi^{-2}\|U_\eta\|^2-W e^{2\alpha V-2\kappa t}\|U\|^2\big]\,dt.                     \tag{1}
$$
This follows by $V'=m\kappa z J$ and $\pi^2m^2\kappa^2=1/(2\kappa)$. At $t=0$ attach the decaying modes $n\ge2$ of the strip $v<0$, retaining their full energy with the same factor $m\kappa$. These modes have strictly positive form since $W\le1+2(.371)(1.80)<4$ and $e^{2\alpha v}\le1$. The transverse reversal at $t=0$ only changes the signs of even sine coefficients. The first transverse trace uses $\phi=\sqrt2\sin(\pi\eta)$.

## 2. Prescribed-trace gap

Put $L(t)=\int_0^t J\,dt$, $H=\kappa t-\alpha V$. Since
$$
 J(y_*)=\frac{\cos(\alpha y_*)+m^{-1}\sin(\alpha y_*)}
               {\cos(\alpha y_*)-m\sin(\alpha y_*)},\qquad
 J_{y_*}=\chi(J^2+m^{-2}),
$$
one has $1\le J\le1.24$ and $J^{-1}\ge1-2\chi y_*$ by the elementary sine and cosine bounds, using $\alpha\le\chi$. Thus
$$
 \frac{dH}{dL}=\kappa(J^{-1}-\chi z)\ge .8\kappa .
$$
Write $U=f(t)\phi+w$ with $w\perp\phi$ on sections. Prescribing the homogeneous first trace means $f(0)=0$ and **not** $w(0)=0$. Project the longitudinal square in (1) to $\phi$, retain the fraction $\rho=.78$ of $|f_t-\kappa f/2|^2$, and charge the cost $(\rho/(1-\rho))\,3.54\kappa^2\|w\|^2$ under $J^{-1}$ by the first-channel calculation in the physical-gap note. The remaining higher margin under $J$ is
$$
 \frac{3}{2\kappa}-Q-\frac{.78}{.22}\,3.54\kappa^2>.5 .
$$
In the variable $L$, the retained lower square is $\rho|f_L-cf|^2$, $c=\kappa/(2J)$. Integrating by parts yields the extra potential
$$
 c^2+c_L=\frac{\kappa^2}{4J^2}
 [1-2\chi z(J+m^{-2}/J)]>0 .
$$
The low form is therefore bounded below by the half-line Dirichlet form
$$
 \int_0^\infty \rho|f_L|^2+
 \left[\frac{1-e^{-1.6\kappa L}}{2\kappa}-Qe^{-1.6\kappa L}\right]|f|^2\,dL .
$$
Rescale $L=(\rho/.8)^{1/3}r$. In the scalar exponential-cone Liouville comparison this corresponds to $A=(\rho\cdot .8^2)^{1/3},\ \tau=2\kappa A,\ E=Q/A$. Since $W\le2.336$, that comparison holds throughout, with positive Schwarzian, no seam, and transformed energy at most $E$. But $Q\le1.80<2.33 A$ and the first half-line Airy zero exceeds $2.33$. Hence the homogeneous form is strictly positive. At each fixed pair of positive parameters it is also coercive: the form without the $W$ potential controls $H^1$ by the positive bounded coefficients, and the subtracted potential tends to zero at both ends, hence is form compact. The trace matching is a closed condition.

Define $Z(\chi,\kappa,Q)$ to be the minimum of the cap plus closed-mode form on the affine space with first trace one. In particular the minimum is not the inverse-force problem, which would introduce a spurious pole at a Neumann crossing. At fixed positive shape parameters, all derivatives used below exist by ordinary coercive perturbation, for example with $\xi=v/(m\kappa)$ on the upper-mode left half-line. Since increasing $Q$ strictly decreases the form at the minimizer,
$$
                                  Z_Q<0.                                             \tag{2}
$$

## 3. Uniform sample window

Vertical Poincaré gives $\lambda h^2>\pi^2$, whence $W>1$ by $h=R_0\sin\alpha$. For an upper trial, retain only the first sine on $v<0$ with a Dirichlet cut at zero. In $r=-\chi^{1/3}v/(m\kappa)$ this is the same half-line exponential cone, now with
$$
 \tau=2\kappa\chi^{2/3},\qquad E=Q/\chi^{2/3}.
$$
At $Q=1.70$ the transformed energy is
$$
 E\left(\frac32\int_0^1\frac{\sqrt u}{1+2\kappa Q u}\,du\right)^{2/3}>5.56
$$
at all parameters: its minimum on the closed upper rectangle is at $\chi=.1,\kappa=.371$, where the integral gives a value greater than $5.566$ (use $[3(\sqrt d-\arctan\sqrt d)]^{2/3}/(2\kappa\chi^{2/3})$ with $d=2\kappa Q$; for instance expand $\arctan\sqrt d$ at $1$ by the addition formula and alternating series). The positive Schwarzian term costs at most $\tau^2/16<.002$, while the third Airy zero is below $5.53$. Three negative directions in the cut form establish assertion 1.

Here are elementary Airy checks if needed. The initial slope $p=-\mathrm{Ai}'(0)/\mathrm{Ai}(0)$ lies in $(.72,.75)$: the upper bound follows by testing the Dirichlet energy of $-\partial_x^2+x$ at unit boundary value with $e^{-x}$, and the lower follows e.g. from the Airy constants in the large-slope note. For $Y_p''+x Y_p=0$, $Y_p(0)=1,\ Y'_p(0)=p$, the zeros increase with $p$ by the Wronskian. At $p=.75$, signs at $2.5,4.2,5.53$ are $-,+,-$. At $p=.72$ the value at $2.33$ is positive and the first zero exceeds $2.33$: first and subsequent zeros are at distance at least $\pi/(2\sqrt{2.33})$ and $\pi/\sqrt{2.33}$ respectively within this interval by Sturm comparison. These signs use just the first 99 Taylor terms with $a_0=1,a_1=p,a_2=0,\ a_n=-a_{n-3}/[n(n-1)]$, bounding each residue-class tail by twice the first omitted term.

## 4. Removing the virtual zero

On the left the regular first mode is a multiple of $J_\nu(xe^{\alpha v})$, where $\nu=\pi/\alpha,\ x=\nu\sqrt W$. Write $D=x\partial_x$, $\rho=D J_\nu(x)/J_\nu(x)$. A true eigenfunction cannot have zero first trace in our window. Otherwise the cap and attached closed modes would solve the homogeneous prescribed-trace equation and vanish, by §2; the regular first mode on the left would then have zero value and derivative at the interface. A nonzero first trace determines the minimizer, and its scalar yields a unique regular first continuation. In particular every eigenspace in the window is one-dimensional, and its spectral equation at a true sample is exactly
$$
                               Z+\chi\kappa\rho=0.                                  \tag{3}
$$
No actual sample lies at a Bessel pole. Away from the samples we shall need only the smooth Bessel-order integral
$$
 I=2\nu\int_0^\infty e^{-2\nu t} K_0(2x\sinh t)\,dt,\qquad I'=DI,\quad I''=D^2I.
$$

Here is a direct order differentiation identity, including its sign and normalization. For $H=K_0(2x\sinh t)$ the modified Bessel equation gives $D^2H=4x^2\sinh^2(t)H$, $\partial_t D H=4x^2\sinh(t)\cosh(t)H$. Thus
$$
 (D^3+4x^2D+4x^2)H=\partial_t^2 D H .
$$
Integrate twice in $t$ against $2\nu e^{-2\nu t}$, using $D H(0)=-1,\ \partial_t D H(0)=0$ and decay at infinity. The result is
$$
                 (D^3+4(x^2-\nu^2)D+4x^2)I=4\nu^2.                                 \tag{4}
$$
Consequently $-I D J_\nu+I' J_\nu/2$ solves the same inhomogeneous equation as $\nu\partial_\nu J_\nu$ under $D^2+x^2-\nu^2$, with right side $2\nu^2 J_\nu$. The difference is a multiple of the regular solution: near zero both functions are $O(x^\nu(1+|\log x|))$ by the Bessel series and the integral ($I=O(1+|\log x|),\, I'=O(1)$ follow from the logarithmic singularity of $K_0$ and boundedness of $xK_0'(x)$). Logarithmic differentiation gives, between poles,
$$
 \nu\partial_\nu\rho=-I\,D\rho-I'\rho+I''/2,\qquad D\rho=\nu^2-x^2-\rho^2 .             \tag{5}
$$

Set
$$
 P=Q+Z^2,\qquad B=P-\chi W Z_Q>0,\qquad
 \boxed{\begin{aligned}
 F&=\frac{\chi Z_\chi-\tfrac23\kappa Z_\kappa+\tfrac23 QZ_Q-Z/3}{B},\\
 G&=\frac{(1-I)P/\kappa+\chi\{\chi Z_\chi-(1+I')Z-\chi\kappa I''/2\}}{B}.
 \end{aligned}}                                                                     \tag{6}
$$
All subscripts on $Z$ are partial derivatives in $(\chi,\kappa,Q)$. The formulas involve no Bessel ratios and no zero location. At the true samples
$$
 (\log W_i)_{\log m}=2\chi\kappa F(Q_i),\qquad
 (\log W_i)_{\log\alpha}=2\kappa G(Q_i).
$$
To check, at (3) one has $(\chi\kappa)^2D\rho=-P$, and the derivative of its left side in $\log W$ is $-B/(2\chi\kappa)$. At fixed $W,\alpha$ the $\log m$ derivative of the left side is the numerator of $F$. At fixed $W,m$ its $\log\alpha$ derivative follows by $\partial_{\log\alpha}\rho=-\nu\partial_\nu\rho-D\rho$ and (5); it is $BG/\chi$. This proves the sample formulas. The positivity of $B$ uses (2) and does not assume any monotonicity of virtual delays.

## 5. Remaining sign

The unknown common normalization from $\lambda_i$ to $W_i$ cancels in the two ratios. Thus
$$
 \det D_{\log\alpha,\log m}(\log R,\log N)=
 4\chi\kappa^2\det(1,G(Q_i),F(Q_i))_{i=1}^3 .
$$
A sufficient condition for the desired sign is
$$
 \boxed{\quad G_Q>0,\qquad F_{QQ}G_Q-F_QG_{QQ}<0\quad(0<Q<1.70).\quad}                 \tag{7}
$$
Indeed then the samples in the $(G,F)$ plane lie on a strictly concave graph and the displayed determinant is negative. In the original positive $s=a-b$ coordinates $\det D_{h,s}(\alpha,m)<0$ directly from $\alpha_h>0,\ \alpha_s<0,\ m_h<0,\ m_s<0$. Thus (7) yields the desired **positive** fixed-ratio orientation.

The reduction does not prove (7), which requires additional control of the cap derivatives on this compact parameter range. Only signed divided differences at the three true samples are necessary. The endpoint faces $\chi=0$ and $\kappa=0$ may be used for limits but no uniform differentiability of the singularly scaled forms at either face is assumed above.

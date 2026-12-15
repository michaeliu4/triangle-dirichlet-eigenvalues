# Continuation at finite height to a 1:9 arm split

Regional result with substantive exact arithmetic, using the full welded arm pencil and the analytic two-speed Airy barrier.

## 1. Scope and contour assembly

Normalize a longest side to one. Write $a+b=1$ for the two base fractions with $b$ the shorter, $h$ for the altitude,
$$
 \omega=4h^2,\qquad u=\log\omega,\qquad T=\omega^{1/3},\qquad
 t=\frac{a-b}{\sqrt{ab}},\qquad R=\lambda_2/\lambda_1,\quad S=\lambda_3/\lambda_1.
$$
Throughout the closed rectangle
$$
                         .28\le T\le.45,\qquad 1.15\le t\le2.67                 \tag{1}
$$
the first three tones are simple and
$$
 (\log R)_u>.039,\qquad \det D_{u,t}(\log R,\log S)>.000034 .
                                                                                \tag{2}
$$
This includes $.10\le b\le.25$. On its lower-height edge $R<1.27$.

In particular this extends the entire fixed-first-ratio angular arc of the welded finite slab to $\tan\psi\ge\sqrt3/19$ whenever $R\ge1.27$. The independent nonacute first-ratio result, specifically (1) in the nonacute radial note, gives $R_h>0$ at fixed $b$ for $h^2\le ab$. Hence points with $.10\le b\le.25$ and $T<.28$ have $R<1.27$, by the edge bound. For **all** $R>1$ the same angular consequence follows if one also inputs strict orientation for $.10\le b\le.25,\ 0<\tau\le2/15$ in the finite thin coordinates, since $T=\pi^{2/3}\tau$ and $.28/\pi^{2/3}<2/15$. No coverage against partners in smaller-angle rays follows from these statements.

Here is the shape conversion, retaining the notation of §1 of the welded finite slab. On these rays $\tan\theta\le.8/\sqrt3$ and $a-b\le.8$, so $b\ge.10$. The existing broad and tall continuation through seven-fifths covers at least $\rho=.962$ in every direction. On the broad arm this was checked directly for the whole sector in that slab. On the tall arm the edge $(.962-.132w)\sqrt{1+w/3}$ is concave in $w$ and is at least $.962$ at both endpoints $0,2/3$. For larger $\rho$ one has $\delta^2\le19/981$ and
$$
 \tan\theta=\frac{(a-b)(1+\delta^2\tan^2\theta)}{\sqrt3(1-\delta^2)}
 \le\frac{(a-b)(1+\delta^2/3)}{\sqrt3(1-\delta^2)},\qquad
 \omega\le3\delta^2(1+\tan^2\theta)^2 .
$$
Consequently $\omega<.0872<.45^3$. If $b\ge.25$, the same bound gives $\omega<.06876<.069$, so the previous welded slab and comparable thin wedge give orientation there, including points that lie outside the original comparable **rays**. Otherwise use (1) or the stated lower-height argument. The signs match because $t$ is increasing in $a-b$ and the projections preserve orientation as in the welded slab. The independent strict radial order of $R$ then gives the continuous fixed-$R$ graphs with $S$ strictly increasing in $\theta$ across this entire angular arc. Thus equal first three tones within those rays force congruence in the indicated ranges.

## 2. Energy and true gap

From now on rescale to altitude one. On $X\oplus D$ of the welded arm note the mass is ordinary and the energy is
$$
 A(p,q)=\|p_y\|^2+\|q_y\|^2+P\big(\|p_x+tq_x\|^2+\|q_x\|^2\big),
 \qquad P=T^3(1+t^2/4).
$$
Here $b=(1-t/\sqrt{4+t^2})/2>.099$ and $a<.901$. Therefore the horizontal coefficient matrix has smallest eigenvalue $h^2/a^2>1/150$, and $h<.151$. The two-speed Airy note gives
$$
                           \lambda_4>\ell=9.86(1+.95T)^3.                       \tag{3}
$$
We have $0\le A_u\le A$ and $|A_t|\le1.5A$: indeed $P_t/P=2t/(4+t^2)\le1/2$, and the remaining cross term is bounded by the horizontal part of $A$.

## 3. One continuous polynomial family

The companion triangle_welded_one_ninth.py uses the graded arm spaces and seam flux of §3 of the welded wall extension. Its angular and radial indices satisfy $i\le17,j\le28,\ i+j+1\le36$, with the appended radial vector of index zero in $X$ only. Flux data degrees are $(21,35)$, with horizontal row weight $1/150$ and vertical weight one in forming the Gram. As in the finite slab the two dual bounds add in squares, and the $X$ residual includes horizontal seam contributions from both components.

Use
$$
                  T=.365+.085\xi,\qquad t=1.91+.76\chi .
$$
Chebyshev-root trial proposals for the retained pencil are aligned at $(.365,1.91)$, interpolated in bidegree $(10,11)$ and rounded to dyadic polynomial coefficients of denominator $2^{60}$. No factor is stripped from the second component. All nonproposal computations use integer balls of denominator $2^{117}$, signed 26-bit product limbs and exact integer moments as in the welded slab. The replay needs NumPy and SciPy with assertions enabled. Bernstein controls on the whole rectangle use native radial degree and angular degree at least 30. For vector derivatives the adjacent control differences cost the corresponding degree times $15/17$ or $25/38$ respectively, since $T/(6\cdot.085)\le15/17$. Scalar logarithmic inequalities are tested after clearing positive denominators.

Write $f=(p,q)$ for each proposed vector, $\alpha$ its proposed level, $(G,H)=B=(A-\alpha)f$ its weak residual, $g=\langle B,f\rangle$, $n=\|f\|^2-1$. The following strict bounds use the mass norm on each trial component and the flux majorant on each dual residual:
$$
 \begin{array}{c|ccc}
              &0&u&t\\\hline
 p,q&1.01&1.5&.75\\
 G,H&.00035&.0025&.00035\\
 |g|&.000001&.00001&.00001\\
 \alpha&-&9&.5
 \end{array}\qquad |n|<.00001 .
$$
Writing $a,b,c$ temporarily for the three trial levels, the scalar bounds are
$$
 \begin{gathered}
 12.3<a<15.1,\quad 15.6<b<21.1,\quad18.7<c<27.3,\qquad
 b-a>3.1,\quad c-b>2.9,\quad 21c<20\ell,\\
 X_i=\partial_u\log\alpha_i,\qquad Z_i=\partial_t\log\alpha_i,\quad
 |X_i|<.33,\quad |Z_i|<.03,\qquad
 |X_i-X_j|<.19,\quad |Z_i-Z_j|<.04,\\
 X_2-X_1,\ X_3-X_2>.04,\qquad \det[1,X,Z]>.00005 ,\qquad
 1.27a-b>.01\ \text{ at } T=.28 .
 \end{gathered}
$$

## 4. Transfer to the true levels

Let $\Delta=.0005$ be the full dual residual bound. Since $\Delta^2<.03^2(1-|n|)/(\alpha+.03)$ each trial has spectrum within $.03$. The intervals are disjoint and below (3), so they identify the true simple first three modes. The nontarget multipliers $\mu/|\mu-\alpha|$ are below 21 by §3 and (3). With aligned true mass-unit eigenvector $\phi$, error $e=\phi-f$, $l=\lambda-\alpha$, the same spectral decomposition as in the welded finite slab gives
$$
 \begin{aligned}
 \xi_0&=.51(.00001+21^2\Delta^2/12.2),&
 \|e\|_A&\le\eta=\sqrt{21^2\Delta^2+28\xi_0^2}<.01051,\\
 \|e\|&\le E=.29\eta,& |l|&\le d=1.011(.000001+21\Delta^2)<.0000064.
 \end{aligned}
$$
The edge test therefore gives the claimed $R<1.27$. For either derivative use the paired identity
$$
 l'=g'-2l\langle\phi,f'\rangle+2\langle e,B'\rangle+\langle e,(A'-\alpha')e\rangle .
$$
Consequently
$$
 \begin{aligned}
 |l_u|&\le.00001+4.4d+.0072\eta+\eta^2+9E^2<.00032,\\
 |l_t|&\le.00001+2.2d+.001\eta+1.5\eta^2+.5 E^2<.00021 .
 \end{aligned}
$$
Hence the changes in the logarithmic columns are below $.000027,.000018$ respectively, obtained by adding $.33d,.03d$ in the numerators and dividing by $12.2$. The loss in the determinant is below $3(.04\cdot.000027+.191\cdot.000018)<.000014$, proving (2).

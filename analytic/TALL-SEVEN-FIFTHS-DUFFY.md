# Seven-fifths continuation on the tall side by a doubly graded Duffy map

Regional result with substantive exact-arithmetic assistance. Inputs: the tall Jacobi barrier and the signed angular identity of the tall three-halves proof. Only the tall arm is addressed here. In contrast to the preceding proof, no second-order flux estimate is needed. The new coordinates flatten the oblique corners while keeping the scaled residual and the divergence lift polynomial.

## 1. Result and operator bounds

On $|x|<y<1$ write $A=-\operatorname{div}M\nabla=H+rV+\sigma U$ with Dirichlet boundary and
$$
 M=\frac9{4\pi^2}\begin{pmatrix}1+r&-\sigma/\sqrt3\\
 -\sigma/\sqrt3&(1-r)/3\end{pmatrix},\qquad
 .93\le s\le.962,\quad 0\le w\le2/3,\quad r=s-.132w,\quad \sigma=r\sqrt{w/3}.
$$
With $R=\lambda_2/\lambda_1,\ S=\lambda_3/\lambda_1$, all first three levels are simple here and
$$
 (\log R)_s<-1.19,\qquad
 \det D_{s,w}(\log R,\log S)>.016,\qquad R(.962,w)<7/5 .                         \tag{1}
$$
The first argument of $R$ in the last expression is $s$. This rectangle starts exactly at the previous three-halves outer edge and ends at $r=.962-.132w$ in the same sector, with $r=.874$ at the split $w=2/3$.

Use the tall Jacobi barrier: $A_0=H+rV$ satisfies $\lambda_{1,\rm odd}(A_0)>5.6$, and
$$
 \lambda_4(A)>\ell=37.36-35s,\quad M>D_0=\operatorname{diag}(1/18,1/710),
 \quad \rho^2=r^2+\sigma^2<.970^2,\quad \chi^2=\sigma^2/(1-r^2)<.85^2 .
$$
Thus $\sigma<.413$ (increasing in $w$), $0\le\sigma_s<.472$, $r^2/3<.309$,
$\|A^{-1/2}A_s A^{-1/2}\|<37$ and $\|A_0^{-1/2}U A_0^{-1/2}\|<3.68$.
The last two use $\sqrt{11/9}/(1-\rho)$ and $(1-r^2)^{-1/2}$ respectively.

## 2. Grading both variables

Use coordinates $-1<u<1,\ 0<z<1$,
$$
 v=(3u-u^3)/2,\quad d=v'=3(1-u^2)/2,\quad y=1-z^2,\quad x=yv,\quad J=2zyd.
$$
Here $J$ denotes absolute area Jacobian. The trial functions are
$$
 f=y A(u)B(z),\qquad A(u)=(1-u^2)^2 P_i^{(5,5)}(u),
 \qquad B(z)=z^2 B_j^*(z),
$$
where $B_j^*$ is the degree-$j$ orthogonal polynomial for $z^5(1-z^2)^3$ on $[0,1]$. Normalize $A,B$ separately in weights $d$ and $2zy^3$; the resulting products are orthonormal. Take $i\le24,\ j\le27,\ i+j\le38$. The local symbols $A(u),B(z)$ in this section do not denote the operator or a residual.

Define polynomials
$$
 E=A'/d,\quad F=E',\qquad H_1=-y B'/(2z),\quad L_1=-yH_1'/2 .
$$
The physical derivatives are $f_x=EB$ and $f_y=(A-vE)B+A H_1$. They are bounded, and the functions vanish on all edges including by continuity at the apex. Thus $f\in H^1_0$. Differentiating in the open triangle yields
$$
\begin{aligned}
 J f&=d A\,(2zy^2 B),\\
 -J f_{xx}&=-F\,(2zB),\\
 -J f_{yy}&=-v^2 F\,(2zB)+(2vd E-d A)(2z H_1)-d A\,(2 L_1),\\
 J f_{xy}&=d E\,(2z H_1)-v F\,(2z B).
\end{aligned}                                                               \tag{2}
$$
The unscaled second derivatives need not be square integrable. However, the displayed expressions are polynomials of bidegree at most $(p,q)=(30,34)$ whose trace at $z=0$ is divisible by $d$. This is precisely the constraint used below. Pairing by (2) with another trial function indeed gives the Dirichlet form: all the scaled products are integrable. Alternatively, first use compactly supported tests and then interior cutoffs of the other bounded-gradient trial vanishing on the boundary. Such cutoffs converge in $H^1_0$ and the scaled integrals converge by domination.

## 3. An exact dual lift on the graded triangle

Let $\mathcal W$ consist of all polynomials of those bidegrees with that divisibility constraint. Use their coefficients against the unweighted orthonormal Legendre products in $(u,z)$ except the two with indices $(p,0),(p-1,0)$. These coordinates are unisolvent: a missing linear combination that vanishes at $u=\pm1$ on $z=0$ is zero by opposite parity. The space has codimension two by the two independent endpoint constraints.

For a physical vector $G=(G_1,G_2)$ expressed in $(u,z)$, use bidegrees at most $(p+1,q-1)$ and $(p-2,q-1)$ respectively. Then
$$
 J\operatorname{div}G=2z\,\partial_u G_1-y d\,\partial_z G_2-2zv\,\partial_u G_2.       \tag{3}
$$
This takes values in $\mathcal W$ and is onto: match the trace at $z=0$ by taking $G_2$ linear in $z$, then integrate the remaining polynomial divided by $2z$ in $u$ to obtain $G_1$. For any residual $B$ from (2) this equality in the interior with right side $JB$ implies equality as elements of $H^{-1}$, by compactly supported testing and density. In particular there is no boundary regularity premise on the second derivatives.

Use separate product bases orthonormal for $d$ and $2zy$ on the two axes for each of the flux components. Write $X,Y$ for the row matrices of their maps (3), dropping the overall minus sign of the second component. For $b$ the retained coordinates of $JB$ and
$$
 \mathcal L=X^T X/18+Y^TY/710
$$
the minimum of $18\|G_1\|^2+710\|G_2\|^2$ over these lifts is $b^T\mathcal L^{-1}b$ by elementary least squares. It bounds $\|A^{-1/2}B\|^2$ and also $\|A_0^{-1/2}B\|^2$ since the two cometrics dominate $D_0$ (for $A_0$ take the average under reflection). The matrix splits in angular parity by (3). For each block the companion proves $\|\mathcal L Q-I\|_\infty<.001$ for a real symmetric dyadic proposal $Q$ with denominator $2^{61}$. The similar symmetric matrix $\mathcal L^{1/2} Q\mathcal L^{1/2}$ has all eigenvalues above $.999$. Thus
$$
 D(B)^2=\tfrac{1000}{999} b^T Q b
$$
is a certified upper bound, with both parities orthogonal.

## 4. Arithmetic and trial inputs

The self-contained triangle_tall_seven_fifths.py uses Python, NumPy and SciPy, assertions enabled, preferably OPENBLAS_NUM_THREADS=1. Floating point only proposes dyadics and prints diagnostics. As in the Jacobi barriers use integer balls and signed 26-bit limbs checked for the contracted dimension; here the ball denominator is $2^{130}$. The axes are integrated in integer monomials using the common moment denominator in the script, giving for normalized matrix entries the form $h/\sqrt{a b}$ with $a,b$ positive integers. Take the signed integer square root of $\lfloor h^2 2^{260}/(ab)\rfloor$ and radius one. The angular inner products are scaled together by two, which cancels in this ratio. For $B_j^*$ take shifted Jacobi $(3,5)$ and perform three Christoffel steps at $-1$; for the radial flux polynomial take shifted Jacobi $(1,1)$ and perform one step. Each step replaces successive polynomials $P_j,P_{j+1}$ by
$$
 \frac{P_{j+1}(z)P_j(-1)-P_j(z)P_{j+1}(-1)}{z+1}
$$
up to a constant. Orthogonality for the new weight follows by multiplying by $z+1$ and testing lower degrees. Angular flux uses Jacobi $(1,1)$. All these orthogonalities and the trial mass matrix are checked.

Write an approximate level as $a$, its vector $u_*=p+\sigma q$ with angularly even $p$, odd $q$, and $B=(A-a)u_*=P+\sigma Q_1$ with the corresponding parities. The letters $p,q$ now denote trial components, not degree bounds. Use polynomials of bidegree $(9,12)$ in the centered variables $s=.946+.016 X,\ w=(1+Y)/3$. The proposals are obtained at Chebyshev roots from the lowest three trial eigenvectors aligned at the axis $r=.946$, splitting off the odd factor $\sigma$, interpolating and rounding to denominator $2^{58}$. No assumption about the proposal spectrum, residual or orientation is made. The replay bounds the following triples (value, $s$ derivative, $w$ derivative) by Bernstein controls over the entire rectangle, using adjacent differences for derivatives, ordinary norm for $p,q$ and $D$ for $P,Q_1$:
$$
 \begin{array}{c|ccc}
  &1&2&3\\\hline
 p&(1.01,8.72,.69)&(1.01,17.2,.94)&(1.01,25.2,1.12)\\
 q&(.71,11.9,.95)&(1.16,23.8,1.45)&(1.53,40.1,1.90)\\
 P&(.00125,.067,.0045)&(.00104,.056,.0039)&(.00065,.059,.0028)\\
 Q_1&(.003,.132,.012)&(.00232,.121,.010)&(.00142,.142,.0082)\\
 (|a_s|,|a_w|)&(6.9,.18)&(17.5,.36)&(29.2,.50)
 \end{array}
$$
For $g=\langle B,u_*\rangle$ and $n_0=|\|u_*\|^2-1|$ we have $|g|<10^{-6}, |g_s|<10^{-4}, |g_w|<10^{-5}, n_0<10^{-5}$. For the three proposed levels $a,b,c$ the same controls give
$$
 1.79<a<2.05,\quad 2.49<b<3.05,\quad 3.17<c<4.06,\quad
 b-a,\ c-b>.67,\qquad 10c<9\ell .
$$
For $X_i=(\log a_i)_s,\ Z_i=(\log a_i)_w$ the scalar polynomial controls after clearing positive denominators give
$$
 \begin{gathered}
 |X_i|<9.5,\quad |Z_i|<.17,\qquad |X_i-X_j|<5.7,\quad |Z_i-Z_j|<.20,\\
 X_1-X_2>1.2,\quad X_2-X_3>.8,\quad
 \det[1,X,Z]>.028,\qquad 7a-5b>.04\quad\text{on }s=.962 .
 \end{gathered}
$$

## 5. True spectral transfer

Set $\delta^2=P^2+.413^2 Q_1^2$ using the upper bounds from §4. As $\delta^2<.03^2(1-n_0)/(a+.03)$, each proposed level $a$ has spectrum within $.03$: otherwise the multiplier $(\mu-a)^2/\mu$ in the squared inverse-energy residual contradicts this inequality. These intervals are disjoint and below $\ell$, proving the claimed simplicity and spectral labeling. On nontarget levels the multiplier $\mu/|\mu-a|$ is bounded respectively by $C=4.3,6,10$ by the gaps above: for the other first three the distance exceeds $.64$, and for the fourth and higher use the ordering and the same gaps for the first two rows and $10c<9\ell$ for the third.

Take the aligned unit eigenvector $\phi$ at the target $\lambda$, $e=\phi-u_*$ and $l=\lambda-a$. Write $d_1=|l|,\ E=\|e\|,\ \eta=\|e\|_A$. The elementary spectral estimates here are
$$
 \xi=.51(n_0+C^2\delta^2/1.76),\quad
 \eta^2\le C^2\delta^2+(a+.03)\xi^2,\quad E\le .76\eta,\qquad
 d_1\le 1.011(|g|+C\delta^2).
$$
Indeed the nontarget energy of $u_*$ is at most $C^2\delta^2$ and $\lambda_1>1.76$. Thus the squared target overlap exceeds $.99$ and the defect of the aligned scalar overlap is at most $\xi$. In $g$ the nontarget term is bounded in modulus by $C\delta^2$.

The signed angular calculation (3)–(4) of the tall three-halves proof is a form calculation and applies to the present dual residuals. Specifically the singular part of the paired identity for $l_w$ after keeping $g_w$ intact is
$$
 -\frac{r^2}{3}\left(T+l\|q\|^2\right),\qquad
 T=\langle e_-/\sigma,(A_0-\lambda)e_-/\sigma\rangle\ge0,
$$
where $-$ denotes odd part. The radial logarithms retain the strict order of the three trial rows below, so the $T$ term helps in rows 1 and 3. In the middle row the odd resolvent multiplier is at most $5.6/(5.6-3.08)<2.23$, and $\|e_+\|_{A_0}\le\eta/\sqrt{1-\chi^2}<1.90\,\eta$ by completing the parity square. Thus
$$
 T\le T_* =2.23(3.68\cdot1.90\,\eta+.76d_1 q+Q_1)^2
$$
in this row by the odd equation $(A_0-\lambda)e_-/\sigma=-Q_1-Ue_++lq$. Here $\lambda_1(A_0)>1.76$ also follows by averaging $A$ with its reflection. The calculations for positive shear extend to zero by simplicity and reflection.

In detail, with table entries denoting upper bounds and $h=.132$, the paired identity gives
$$
\begin{aligned}
 |l_s|&\le |g_s|+2d_1\sqrt{p_s^2+(.472q+.413q_s)^2}
 +2\eta\sqrt{P_s^2+(.472Q_1+.413(Q_1)_s)^2}+37\eta^2+|a_s|E^2,\\
 (-1)^{i-1}l_w&\le |g_w|+2d_1\sqrt{p_w^2+(h\cdot.472q+.413q_w)^2}
 +2\eta\sqrt{P_w^2+(h\cdot.472Q_1+.413(Q_1)_w)^2}\\
 &\hspace{12mm}+37h\eta^2+|a_w|E^2
 +.309(d_1 q^2+\mathbf1_{i=2}T_*).
\end{aligned}
$$
As before $\sigma_w=-h\sigma_s+r^2/(6\sigma)$. Direct substitution gives upper bounds, with hats for true logarithmic derivatives,
$$
 \begin{array}{c|ccccc}
 i&d_1&|l_s|&(-1)^{i-1}l_w&|\widehat X_i-X_i|&(-1)^{i-1}(\widehat Z_i-Z_i)\\\hline
 1&.000015&.0041&.00043&.0024&.00025\\
 2&.000014&.0054&.0032&.0023&.00130\\
 3&.000009&.0063&.00052&.0021&.00017
 \end{array}
$$
The last two columns use the unrounded preceding bounds with $9.5d_1$ and $.17d_1$ added to the numerator and the trial lower endpoint minus $.03$ in the denominator. In the determinant with columns $1,X,Z$, replacing first the radial column costs less than $.20\cdot.0068$, preserving strict order. The true radial differences have magnitude below $5.72$ and signs giving negative, positive, negative cofactors for the angular column, so its replacement costs at most $5.72\cdot.00172$. The total is below $.012$. The edge margin $.04$ survives the true-level errors. This proves (1).

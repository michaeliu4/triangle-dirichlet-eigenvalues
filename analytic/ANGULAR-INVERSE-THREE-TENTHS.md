# Angular order through radius 3/10: a moving orthogonal complement

The second Ritz test uses the exact linear splitting. separate global and omitted-source dual estimates at energy 3 (no splicing of noncommuting form bounds). This extends the radius-1/5 paired-residual result. The method uses real derivatives and a connection on the orthogonal complement of an approximate spectral subspace. All residual estimates are at the one equilateral reference operator; the accompanying integer enclosure replay evaluates fixed moments, not a grid of triangle spectra. The moment arithmetic is nontrivial and should be disclosed. This is not a global determination theorem.

## 1. Claim and notation

With $H_r=H+rW(\theta)$, $c=\cos(3\theta)$, $\mu=\lambda_2/\lambda_1$, $\nu=\lambda_3/\lambda_1$ and $\alpha=59049/(3200\pi^2)$ as in the previous notes, put
$$
S=\sqrt\mu+\sqrt\nu,\qquad P_{\log}=\log\nu/\log\mu.
$$
We obtain the four signs $S_r<0,\ S_c>0,\ (P_{\log})_r>0,\ (P_{\log})_c>0$ for $0<r\le3/10$, including the isosceles walls in the one-sided sense. By angular order through radius 1/5 it remains to handle $1/5\le r\le3/10$. Write $z=r/.3$, so $2/3\le z\le1$ there. We use the inherited high-sector form bound $H\pm W/2\ge7.552$ on $H\ge12$ and the ground compression bound $4/3$. We will also use the known separation $\lambda_3<7.552$ and $\lambda_4\ge(1-r)12$, so a continuously tracked ground and doublet cannot leave these three levels. The gap between levels 1 and 2 also follows directly from $(1\pm r)H$.

We indicate derivatives with a prime for $\partial_\theta$ and a dot for $r\partial_r$. For an operator $X$, a bound on its **jet** is a componentwise bound on its norm and those of $X',X'',\dot X$, in that order. The product of two nonnegative jet bounds is
$$
a*b=(a_0b_0,\ a_1b_0+a_0b_1,\ a_2b_0+2a_1b_1+a_0b_2,\ a_3b_0+a_0b_3).
$$
The analogous convention applies to covariant jets below.

## 2. The exact correction equation

For $E=3$ and $7$ separately, use $P,Q,D,J,A,B,C$ from §1 of the radius-1/5 note, in particular $D=|H_Q-E|$, $J=\operatorname{sgn}(H_Q-E)$. In form coordinates, the centered operator $L=H_r-E$ has blocks
$$
\begin{pmatrix}rA&rB^*D^{1/2}\\rD^{1/2}B&D^{1/2}(J+rC)D^{1/2}\end{pmatrix}.
$$
Compute the same invariant-graph recursion restricted to energies $\le342$, this time through order nine, to get $p$ (zero in the omitted modes). Write
$$
U=\binom{I}{D^{-1/2}p},\quad u=D^{-1}p,\quad
V=\binom{-u^*}{D^{-1/2}},\qquad M=U^*U,\quad N=V^*V=D^{-1}+uu^*,\quad m=M^{-1}.
$$
Thus $U^*V=0$. The columns of $U$ and the image of $V$ span the form domain. Define the centered matrix and residual
$$
K=rA+rB^*p,\quad LU-UK=\binom{0}{D^{1/2}R},\qquad
R=Jp+rB+rCp-uK .
$$
In particular $V^*LU=R$, and the retained part of $R$ begins in order ten. Put $H_c=V^*LV$ (subscript denotes the complement, not an angular derivative). In the chart $Um+Vy$ the exact invariant matrix $F$ and the graph correction $y$ obey
$$
F=K^*+R^*p\,m+R^*y,\qquad
\mathcal L_F y:=H_c y-NyF=-Rm .                                      \tag{1}
$$
These follow by left multiplication by $U^*$ and $V^*$. In particular the eigenvalues of $F$ are the exact eigenvalues minus $E$. The point is that even the derivative of the eigenvalue correction is obtained from a **paired** residual, not a first-power eigenvector error.

## 3. Finite moment inputs

Use Frobenius norms below unless otherwise indicated. Let $\Pi=1_{H\ge343}$, $R_l=(I-\Pi)R$, and $\Gamma=(\Pi W1_{H\le342})^*(\Pi W1_{H\le342})$. The jet of $\Pi R$ is bounded by that of the vectors
$$
T=r\Pi WU/\sqrt{343-E},
$$
meaning we bound the norms after each differentiation of $T$ itself, not derivatives of a norm. Let $B_l$ be the retained part of $B$. For $u_h+rB_{l,h}/6$, the $h$ restriction means retained energies above $E$. Each line lists bounds with the indicated common power of $z$ removed. All bounds in this table are valid on $[0,1]$ in $z$.

| $E$ | quantity | factor | identity | prime | second | dot |
|---|---|---|---:|---:|---:|---:|
|7|$p$|$z$|.712|.759|.943|.865|
|7|$u$|$z$|.127|.137|.164|.149|
|7|$u_h+rB_{l,h}/6$|$z$|.040| | | |
|7|$M-I$|$z^2$|.066|.049|.120|.152|
|7|$R_l$|$z^{10}$|.000062|.000185|.00069|.00061|
|7|$T$|$z$|.0313|.0348|.0507|.0427|
|7|$p^*R$|$z^{11}$|.0000101|.000031|.000164|.000113|
|3|$p$|$z$|.274|.289|.342|.312|
|3|$u$|$z$|.067|.072|.083|.077|
|3|$u_h+rB_{l,h}/6$|$z$|.030| | | |
|3|$M-I$|$z^2$|.018|.0058|.0175|.041|
|3|$R_l$|$z^{10}$|.0000014|.0000038|.000016|.000014|
|3|$T$|$z$|.0091|.0101|.0141|.0119|
|3|$p^*R$|$z^{11}$|.00000004|.00000006|.00000021|.00000041|

For the plane write $K=\left(\begin{smallmatrix}a+c_0&d_0-b\\d_0+b&a-c_0\end{smallmatrix}\right)$. Its operator norm is $\sqrt{a^2+b^2}+\sqrt{c_0^2+d_0^2}$ by the linear and antilinear decomposition on $\mathbb C$. The additional jet bounds, each times $z$, are:
$$
\begin{array}{c|rrrr}
(a,b)&.17080&.01838&.05534&.36042\\
(c_0,d_0)&.56711&.56923&.63617&.57041\\
b&.00611&.01834&.05508&.01656\\
K\ (E=3)&.06835&.00447&.01344&.14167 .
\end{array}
$$
For $E=7$ this gives the operator jet $(.574,.588,.692,.587)z$ for the traceless part $K^\circ$.

Use the spectral scalars
$$
\mathsf M=(\lambda_2+\lambda_3)/2-7\lambda_1/3,\quad
G=(\lambda_3-\lambda_2)^2/(4\alpha^2),\quad d=3-\lambda_1 .
$$
Their trial versions $\mathsf M_p,G_p,d_p$ use $K$ in place of $F$ in the trace formulas: $\operatorname{tr}K_7/2-7K_3/3,\operatorname{tr}((K_7^\circ)^2)/(2\alpha^2),-K_3$ respectively. The following are polynomial bounds on $2/3\le z\le1$:
$$
\begin{array}{c|ccc}
X& X/r^2& X_r/r& X_c/r^3\\
\mathsf M_p&[-.2023,-.0458]&[-.5687,-.0490]&[.2381,.2633]\\
G_p&[.9357,1.0223]&[1.7613,2.0565]&[.1283,.1460]\\
d_p&[.7220,.7594]&[1.4485,1.5741]&[.0537,.0553].
\end{array}                                                        \tag{2}
$$
Section 8 details how to obtain the tables by exact identities.

## 4. Real coercivity with a separate tail weight

Take $\|F\|\le\rho$, where $\rho=.75$ at 7 and $.071$ at 3. Put $C_h$ for compression to energies above $E$. The ground and high-sector estimates give
$$
\begin{array}{c|rrrr}
E&\|A\|&\|B\|&\|C\|&\|C_h\|\\
7&1.87&1.79&2.05&2\\
3&0&.86&1.334&1.334
\end{array}
$$
as upper bounds, also valid on rotating the direction by $\pi/2$. For 7 the ground-to-high block of $C$ has norm below $.319$ and the ground row of $B$ has norm below $.787$ as in the radius-1/5 proof.

On the space of graph columns define the positive row weight
$$
\Omega_7=\operatorname{diag}\bigl(.71,\ .993I-.75D_h^{-1}+rC_h\bigr),
\qquad\Omega_3=.996I-.071D^{-1}+r C .
$$
For both energies
$$
\langle Jy,\mathcal L_F y\rangle_F\ \ge\ \|\Omega^{1/2} y\|_F^2 .          \tag{3}
$$
Indeed the cross-blocks of $H_c$ vanish from its signed quadratic form. The $N$ term costs at most $\rho\langle y,(N+JNJ)y/2\rangle_F$ by Cauchy–Schwarz. In
$$
H_c=J+rC-r(Bu^*+uB^*)+r u A u^*
$$
the resulting additional cost on the upper-energy block is bounded by square completion:
$$
-r(B_hu_h^*+u_h B_h^*)-\delta u_hu_h^*
\ \ge\ -\frac{36}{12-\delta}(u_h+r B_h/6)(u_h+r B_h/6)^*,\qquad
\delta=\rho+r\|A\|.
$$
Here the high block includes the omitted modes with $u=0$. The tail contributes at most the first-order $T$ bound divided by 6 in the norm, orthogonally to the retained part. Thus the loss is below $.007$ at 7 and $.004$ at 3, using §3. On the negative ground row at 7 the lower bound $1-.75/4-2\cdot.3\cdot.787\cdot.127-(.75+.561).127^2>.71$ suffices. This proves (3).

We have $\Omega_E\ge a_E I$ with $(a_7,a_3)=(.243,.57)$ and, directly,
$
\Omega_7\ge .12(I-\Pi)+.68\Pi,\qquad \Omega_3\ge .68\Pi .
$
The latter comparison at 7 follows from $W\ge-H$ on energies above 7, giving $.693-(.75+2.1)/(H-7)$ there. At 3 use the same $W$ bound, giving $.696-(.071+.9)/(H-3)$, which is positive on all rows and above $.693$ on the omitted rows. These are alternative form estimates, not a pointwise maximum of noncommuting matrices. In particular the global $\Omega_3\ge.57I$ and the separate $\Omega_3\ge.68\Pi$ will be applied to different sources, using the triangle inequality.

Write $\|y\|_+=\|\Omega^{1/2}y\|_F$, $\|q\|_-=\|\Omega^{-1/2}q\|_F$. By (3), commutation of $\Omega$ with $J$, and coercive invertibility, $\mathcal L_F^{-1}$ has norm at most 1 from minus to plus. In particular
$$
\|N\|_{+\to-}\le (.25+\|u\|^2)/a_E =:n_E.
$$
The value bounds below give $\|R\|_-\le .038z,.0111z$ respectively. For each $F$ in the indicated ball solve the second equation (1) for $y$. Substituting back into its first equation maps the ball strictly into itself, since $\|m\|\le1$, $\|y\|_+\le\|R\|_-$ and $\|R^*y\|\le\|R\|_-^2$. The Lipschitz factor is at most $n_E\|R\|_-^2<.002$. This gives the required smooth invariant graph, continuously connected to the unperturbed one. The argument works on $0\le z\le1$ since the jet table there is uniform.

## 5. Parallel differentiation

For an angular derivative set $T_0=pm(u')^*$. It satisfies $NT_0=V^*V'$ and
$$
\nabla V=V'-VT_0=-U m (u')^*,\quad
\nabla y=y'+T_0 y,\quad \nabla R=R'-T_0^*R,\quad
\nabla H_c=H_c'-T_0^*H_c-H_cT_0,\quad \nabla N=0.
$$
Only the complement index carries the connection; products use the ordinary Leibniz rule with these assignments. For a dotted derivative use the same formulas with prime replaced by dot. We never differentiate the auxiliary weight $\Omega$: estimates are taken at the fixed point after each differentiation.

Two cancellations are important. First,
$$
\nabla R=R'-u'm p^*R,
$$
so all the connection corrections involve only the small retained residual. Second, with $\operatorname{sym}X=X+X^*$,
$$
\begin{aligned}
\nabla H_c&=V^*rW'V-\operatorname{sym}(u'm R^*),\\
\nabla^2 H_c&=-V^*rWV-\operatorname{sym}\bigl(
 u'm U^*rW'V+
 (u''m+u'm'-T_0^*u'm) R^*+u'm(\nabla R)^*
 \bigr).
\end{aligned}                                                       \tag{4}
$$
For a dot the first formula uses $W$ instead of $W'$. These follow by differentiating the compressed form, using $W''=-W$. No uncontrolled derivatives of the omitted spectral space occur.

For clarity we detail conservative constants for these estimates. In the order $7,3$, upper bounds on the operator norms of $rC',rC$ from plus to minus are respectively
$$
(t_C,h_C)=(1.064,2.491),\qquad (.449,.703).
$$
On the upper-energy block let $b=.843,.978$ respectively and $\ell=2,1.334$. For a unit vector the pair of quadratic forms of $(C_h,C_h')$ lies in the disk of radius $\ell$ since every rotated direction has the same bound. Thus the relative prime norm is at most $.3\ell/\sqrt{b^2-(.3\ell)^2}$, and the undifferentiated one at most $.3\ell/a_E$. At 7 take also the largest eigenvalue of the two-by-two comparison with this bound in the high diagonal, zero in the ground diagonal and $.3\cdot.319/\sqrt{.71\cdot.243}$ off diagonal. This proves the displayed bounds.

Suppose provisionally the operator jet of $F$ is bounded by
$$
(\rho,f_1,f_2,f_3)=(.75,.61,.76,.96),\qquad (.071,.006,.016,.145)
$$
respectively. The differentiated operators $\nabla\mathcal L_F,\nabla^2\mathcal L_F,\nabla_{\rm dot}\mathcal L_F$ have norms from plus to minus bounded by
$$
(t,v,w)=(2.42,5.50,4.30),\qquad (.61,.98,.94).                       \tag{5}
$$
Here are scalar formulas to reproduce them. Use $p_0,u_0,u_1,u_2,u_3$ for the corresponding norm bounds of $p,u,u',u'',\dot u$ from §3 without powers of $z$, and $m_1$ for the bound of $\|m'\|$. Set
$$
b_0=.3(2\|B\|u_0+\|A\|u_0^2),\qquad
b_1=.3(\|B\|+p_0\|C\|+(\|A\|+p_0\|B\|)u_0).
$$
These bound the form correction in $V^*rW'V-rC'$ (likewise for $W$) and $\|U^*rW'V\|$, respectively. Let $q,q_1$ bound $\|R\|_F,\|\nabla R\|_F$ by $(.032,.036),(.0092,.0102)$ from §3. By (4) the three bounds before rounding up are
$$
\begin{aligned}
&t_C+(b_0+2u_1q)/a_E+n_E f_1,\\
&h_C+\{b_0+2[u_1b_1+(u_2+u_1(m_1+p_0u_1))q+u_1 q_1]\}/a_E+n_E f_2,\\
&h_C+(b_0+2u_3q)/a_E+n_E f_3 .
\end{aligned}
$$

## 6. Paired residual error bounds

From $m=(U^*U)^{-1}$ and §3 take ordinary operator jets
$$
I_7=(1,.049,.125,.152),\qquad I_3=(1,.0058,.0176,.041)
$$
for $m$. For $R$ use the following covariant minus-norm jet bounds times $z$:
$$
j_7=(.038,.0423,.0616,.0519),\qquad
j_3=(.0111,.0123,.0172,.0145).
$$
To verify these, let $Z$ and $T$ be the rows of §3 for $R_l$ and the omitted jet, and $D_0$ the row of $p^*R$ multiplied by $1.42$ at 7 or $1$ at 3 to bound its nuclear jet. Suppress common powers of $z$ other than one. Adjust $Z$ by adding
$$
(0,\ u_1(D_0)_0,\
(u_2+u_1(m_1+p_0u_1))(D_0)_0+2u_1(D_0)_1+u_1p_0Z_1,\
u_3(D_0)_0).
$$
This is conservative by differentiating $\nabla R=R'-u'm p^*R$. The adjustment is retained since $u$ and its derivatives are retained. After adjustment take $\sqrt{Z_i^2/.12+T_i^2/.68}$ entrywise at 7. At 3 use $Z_i/\sqrt{.57}+T_i/\sqrt{.68}$ by the triangle inequality. Indeed $\Omega_3\ge.68\Pi$ implies $\|\Omega_3^{-1/2}q\|_F\le \|q\|_F/\sqrt{.68}$ when $q=\Pi q$, by duality against the form norm. These bounds also verify $q,q_1$ above by omitting the weights.

Now put $a=j*I$. Differentiating the second equation of (1) and using (5) gives a covariant plus-norm jet for $y$ bounded by $zY$ where
$$Y=(a_0,\ a_1+t a_0,\ a_2+2t(a_1+t a_0)+v a_0,\ a_3+w a_0).$$
Consequently the **ordinary nuclear jet** of $\Delta=F-K^*$ is bounded by $z^2(j*Y+D_0*I)$, using $z^{11}\le z^2$ in the retained residual and the Frobenius product inequality in the paired term. This gives the following upper bounds, times $z^2$:
$$
\Delta_7:\ (.00146,.00683,.0498,.01054),\qquad
\Delta_3:\ (.000124,.000350,.00124,.000444).                          \tag{6}
$$
Adding §3's operator bounds for $K$ strictly improves the provisional bounds for $F$ in §5. By continuity from $z=0$ none can be reached for the first time; the bounds are proved. Differentiability throughout follows from the strict contraction in §4 and the implicit function theorem.

For the trace formulas we may use (6) directly. For $G-G_p$, use
$$
\bigl(\operatorname{tr}[(K^\circ)^*\Delta]+\operatorname{tr}[(\Delta^\circ)^2]/2\bigr)/\alpha^2,
$$
since the trace of a square is unchanged by transposition. Use operator-nuclear duality for the first term and Frobenius contraction of the traceless projection for the second. The resulting jet is bounded by
$$
(.000241,.001371,.01081,.001982)z^3,
$$
by multiplying the §3 jet of $K^\circ$ plus half the first jet of (6) by that first jet of (6), and dividing by $1.869^2$.

## 7. From angular derivatives to global order in the collar

Each scalar error is invariant under the dihedral symmetry. If $|X'|\le b$, $|X''|\le h$, reflection gives zero first derivative on either wall. With $\eta$ the distance to the nearer wall in $3\theta$, we have
$$
|X_c|\le\frac{\min(b,h\eta/3)}{3\sin\eta}\le
\frac{h}{9(1-\eta_*^2/6)},\qquad \eta_*=\min(\pi/2,3b/h).
$$
This uses increase of $\eta/\sin\eta$ and decrease of $1/\sin\eta$ on $[0,\pi/2]$, then $\sin\eta\ge\eta-\eta^3/6$. The endpoint values are read by continuity. Applying this to the trace errors and gap error above, using $z^2/r^3\le1.5/.3^3$ and $z^3/r^3=1/.3^3$, gives
$$
|\operatorname{tr}(\Delta_7)_c|/r^3<.317,\quad
|(\Delta_3)_c|/r^3<.0087,\quad
|(G-G_p)_c|/r^3<.046 .
$$
In particular $|(\mathsf M-\mathsf M_p)_c|/r^3<.179$. Together with (2), ordinary value and dotted bounds give
$$
\begin{aligned}
-.214&<\mathsf M/r^2<-.034,&\mathsf M_r/r&<.022,& .059&<\mathsf M_c/r^3<.443,\\
.933&<G/r^2<1.026,&G_r/r&>1.738,&.082&<G_c/r^3<.1921,\\
0&<d/r^2<.761,&d_r/r&>1.443,&.045&<d_c/r^3<.065.
\end{aligned}
$$
Let $s=3/(3-d)$, $m_0=7+s\mathsf M$, $J_0=s^2G$, $u_0=\alpha\sqrt{J_0}$ (now a scalar). Then $1\le s<1.024$, $6.98<m_0<7$, $0<u_0<.584$, and
$$
(m_0)_r/r<.023,\qquad .057<(m_0)_c/r^3<.454,\quad
(J_0)_r/r>1.738,\qquad .082<(J_0)_c/r^3<.206.
$$
As in the radius-1/5 proof, $\mu,\nu=(m_0\mp u_0)/3$, and the sign of a derivative of $S$ is that of
$$
dm_0-\frac{\alpha^2}{2(m_0+\sqrt{m_0^2-u_0^2})}\,dJ_0 .
$$
The coefficient lies between $.124$ and $.126$. For $P_{\log}$ the sign is that of $dJ_0-C_0dm_0$, where
$$C_0=\frac{2u_0}{\alpha^2}\frac{\nu\log\nu-\mu\log\mu}{\nu\log\nu+\mu\log\mu}\in(0,.063)$$
by $2.13<\mu<\nu<2.53$. The claimed four signs follow.

These are exactly the two invariants used through radius 1/5. Thus if two shapes of radii at most $.30$ have equal $P_{\log}$ and $c_2>c_1$, then $r_2<r_1$ and consequently $S_2>S_1$. Equal $c$ gives equal $r$. Only the equilateral shape in this disk has an unsplit doublet, and equality of the first tone fixes scale. There is no conclusion here about possible partners outside this disk.

## 8. Equilateral identities and arithmetic replay

Use the normalized cosine/sine modes and the coordinates $u=2\pi x/3$, $v=2\pi y/\sqrt3$ of §1 of the radial tangent note, revision 2. In this fixed basis no odd sign convention is required: a reversal of any odd basis vector conjugates all blocks. The retained energies $m^2+mn+n^2\le342$ give 188 real basis vectors. Use
$$
W=V_0\cos\theta+V_1\sin\theta,\qquad
V_0=(-\partial_{uu}+3\partial_{vv})/4,\qquad
V_1=-(\sqrt3/2)\partial_{uv}.
$$
On a term of frequency $(k,l)$, $V_0$ multiplies by $(k^2-3l^2)/4$. The operator $V_1$ sends $\cos(ku)\sin(lv)$ to $(\sqrt3/2)kl\sin(ku)\cos(lv)$ and $\sin(ku)\sin(lv)$ to $-(\sqrt3/2)kl\cos(ku)\cos(lv)$. Use product-to-sum, the cosine-cosine integral of the radial note and the additional probability-measure identity
$$
\langle \cos(ku)\sin(lv)\rangle=
\begin{cases}
0&l=0,\\
2/(\pi l)&k=0,\ l\ne0,\\
(-1)^{l+1}/(\pi l)& |k|=3|l|\ne0,\\
54l\sin(k\pi/3)/(\pi^2 k(9l^2-k^2))&\text{otherwise}.
\end{cases}
$$
These are for the same-parity frequencies in the products. They follow by integrating first over $|u|<(\pi-v)/3$. For the jet of the tail use the full joint Gram of the columns $\Pi V_0,\Pi V_1$ on the retained space: take the direct products and subtract the products of the retained projections. The coefficient vector tested on this fixed Gram is $r[\cos\theta\,U;\sin\theta\,U]$, divided by $\sqrt{343-E}$. This includes the mixed products needed after differentiation.

Every graph coefficient of degree $n$ in $z$ is homogeneous of degree $n$ in $(\cos\theta,\sin\theta)$. For a polynomial array with entries indexed by the exponent $i$ of $\sin\theta$, angular differentiation has rule $a'_i=(i+1)a_{i+1}-(n-i+1)a_{i-1}$ with missing entries zero. Dotted differentiation multiplies by $n$. Square the appropriate Frobenius norms, or use the joint Gram for the tail. The scalar coefficients are invariant under the dihedral symmetry. Odd powers of $\sin\theta$ disappear by reflection, and only multiples of three survive in the cosine expansion. Substitute $\sin^2\theta=1-\cos^2\theta$ and
$$
\cos^k\theta=2^{-k}\sum_{j=0}^k\binom kj\cos((k-2j)\theta).
$$
This gives Chebyshev polynomials in $c=\cos3\theta$, denoted by $T_j(c)$ in this paragraph. For (2), differentiate with $T'_k=\sum_{j=k-1,k-3,\ldots\ge0}k(2-\mathbf1_{j=0})T_j$.

After removing the indicated common powers, bound a scalar series $\sum_{j,k}b_{jk}z^jT_k(c)$ by the convex hull of its Bernstein rows in $z$, taking the constant entry of each row plus or minus the sum of absolute values of the remaining Chebyshev coefficients. On $[0,1]$ the row $i$ of the degree-$n$ Bernstein expansion of $z^j$ is $\binom ij/\binom nj$ for $i\ge j$, zero otherwise. For (2) first put $z=(2+t)/3$. This verifies the tables by finite products with no angular sampling.

The accompanying replay uses integer balls of scale $2^{256}$, a Machin alternating-series bound for $\pi$, and integer square roots. It prints the upper rows of §3 in units $10^{-9}$ and (2) in units $10^{-7}$. Its arrays use Python integers throughout. Labels p, u, high, M, F, z, t respectively mean $p,u,u_h+rB_{l,h}/6,M-I,p^*R,R_l,T$; the three k rows at 7 correspond to $(a,b),(c_0,d_0),b$. This replay is an arithmetic verification aid; it does not verify the analytic estimates in §§4–7 or replace the independent high-sector estimates on the infinite complement.

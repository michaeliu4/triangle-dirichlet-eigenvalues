# A crossing-safe tall sector by paired cluster differentiation

Regional proof. The file triangle_tall_cluster.py provides a substantive exact-arithmetic certificate for polynomial inequalities on the **whole** sector. This is a regional result with computer assistance; not a solution of the global triangle problem.

## 1. Sector and geometric idea

Adopt the tall-sector note's units and chart:
$$
 A=H+rV+\sigma U_s,\quad A_0=H+rV,\qquad
 \boxed{\, .50\le r\le .70,\quad 0\le w=3\sigma^2/r^2\le2/3,\quad\sigma\ge0\,}.
$$
Here $U_s=-2\partial_{xy}/(16\pi^2/9)$ on the unit-base equilateral reference before pullback. The subscript avoids confusion with a trial frame below. As before $z=\sigma^2$, $\rho=r\sqrt{1+w/3}$, $\theta=\arctan\sqrt{w/3}$ from the tall wall, and $R=\lambda_2/\lambda_1,\ S=\lambda_3/\lambda_1$. Subscript $r$ holds $w$ fixed; subscript $z$ means $(3/r^2)\partial_w$ at fixed $r$.

We obtain
$$
 (\log R)_r<-.38,\qquad (\log R)_z<-.34,\qquad
 \boxed{\quad \det D_{r,z}(\log R,\log S)>.03\quad}                    \tag{1}
$$
where the determinant is asserted for $\sigma>0$. Levels 1 and 2 are simple throughout, level 3 is simple throughout the open-angle part, and the pair of levels 3 and 4 is separated from the others everywhere. There is no reliance on a positive third-to-fourth gap. On the symmetry axis the third level may switch parity and (1) does not assign it a derivative at a crossing.

The key is that, on the $R$-level curve, the two cluster members move in *opposite* directions. Put
$$
 \widehat t=(\lambda_3+\lambda_4)/2,\qquad
 \widehat d=(\lambda_4-\lambda_3)^2/4,\qquad
 \mathcal D=(\log R)_r\,\partial_z-(\log R)_z\,\partial_r .
$$
Both cluster invariants are analytic, including at a crossing in squared-shear coordinates. We will prove
$$
 \mathcal N=-\lambda_1^2\mathcal D(\widehat d/\lambda_1^2)>.95,\qquad
 |\mathcal M|=|\lambda_1\mathcal D(\widehat t/\lambda_1)|<.32,\qquad
 \widehat d<.641 .                                                      \tag{2}
$$
An interior zero of $\widehat d$ would have zero gradient by nonnegativity, impossible by (2). This argument also works at open-angle rectangle edges by local cluster separation in an open neighborhood. Thus
$$
 \lambda_1\mathcal D S=\mathcal M+\mathcal N/(2\sqrt{\widehat d})>.27 .
$$
As $\lambda_3\le\widehat t<8.28$, this proves (1); changing the plus sign to minus gives strict decrease for $\lambda_4/\lambda_1$ in the same direction. The determinant with the first derivative taken at fixed $z$ would be the same by column shear. Its sign in $(\rho,\psi)$, $\psi=\pi/3-\theta$ from broad to tall, is negative.

This supplies a tall arm for the connected-boundary lemma of the trans-seam note. On this outer edge $r=.70$ the first ratio decreases strictly toward the angular split $w=2/3$. The split is inside the trans-seam chart: there $r_b/r=(1+\sqrt{2/3})/2$ and $t_b=(3-\sqrt{2/3})/(\sqrt3(1+\sqrt{2/3}))\in(.57,.71)$. Together with the previous inner and broad results, the radial cutoff in angle $\theta$ is $.70/\cos\theta$ on the tall side and $.66/\cos(\pi/3-\theta)$ on the broad side, keeping the larger cutoff at $\theta=\arctan(\sqrt2/3)$. The two cutoffs need not agree. Indeed the tall chart up to $r=.5$ and broad trans-seam rectangle starting at $r_b=.45$ overlap throughout the angular wedge between this split and $\pi/6$, since $r_b/r\ge(1+\sqrt{2/3})/2>.90$ there. The arm above $r=.50$ requires only (1), not any assertion of differentiability of $S$ at the wall crossing. No partner outside the resulting region is excluded by this argument.

## 2. Uniform lower comparison, trial frame and residual inequalities

Use the equilateral Schur test in the tall-sector note, retaining all energies at most 144 and using a common penalty $20LL^*$ of rank at most four, from rounded Ritz columns at $(r,\sigma)=(.60,.19)$. At the four vertices
$$
 (r,\sigma)=(.50,0),(.50,.24),(.70,0),(.70,.33)
$$
use the positive core $\alpha H+rV+\sigma U_s$ with $\alpha=.51,.56,.71,.78$, respectively. The penalty test gives the affine lower bound, by interpolation on this convex hull containing the sector,
$$
 \lambda_5>17.2-11r-3.5\sigma\ \ge\ \ell=17.2-11r-r(.826+1.25w)>8.33 .  \tag{3}
$$
Indeed $.826+1.25w\ge(3.5/\sqrt3)\sqrt w$ by the quadratic discriminant. Write $\ell$ for the simpler polynomial lower bound.

For all residual tests pull back to $|x|<y<1$ as in the tall-sector note, with $k=9/(4\pi^2)$. The form density is
$$
 k[(1+r)X^2+(1-r)Y^2/3-2\sigma XY/\sqrt3]\ge X^2/8+Y^2/72
$$
by checking the four vertices. Use the broad-sector note's polynomial flux with fixed dyadic curl correction, now with
$$
 D(F)^2=8(\|f_x(F)\|^2+9\|f_y(F)\|^2),\qquad \operatorname{div} f(F)=F.
$$
Here $f_x,f_y$ denote components, not derivatives. Integration by parts bounds the $A^{-1/2}$ and $A_0^{-1/2}$ norms of $F$ by $D(F)$. The prescribed primitive of $x^iy^j$ has first component $x^{i+1}y^j/(i+1)$. Keep only curl potentials of $x$-parity opposite to $i$ in its correction. This gives orthogonality of the fluxes of opposite-parity residuals even after rounding. Other useful bounds are
$$
 A_0\le1.86 A,\quad
 \|A_0^{-1/2}U_s A_0^{-1/2}\|\le1/\sqrt{1-r^2}<1.401,\quad
 \|A^{-1/2}A_r A^{-1/2}\|\le\frac{\sqrt{11/9}}{1-.70\sqrt{11/9}}<4.9 ,
                                                                         \tag{4}
$$
using $\sigma<.33$, $\sigma_r\le\sqrt2/3<.472$.

For the two lower targets take trial levels $a,b$ and columns $u_i=p_i+\sigma q_i$ of assigned even parity for $p_i$, opposite for $q_i$. For the cluster use the two-column frame and **symmetric** matrix
$$
 U=(u_3,u_4),\quad u_i=p_i+\sigma q_i,\quad
 C=\begin{pmatrix}p&\sigma c\\\sigma c&q\end{pmatrix},
 \qquad t=(p+q)/2,\qquad d=(p-q)^2/4+zc^2.
$$
Assign $p_3$ odd, $p_4$ even, with $q_i$ opposite to $p_i$. For each block (scalar $a$, scalar $b$, or the cluster $C$) write
$$
 B=AU-UC,\qquad G=U^*B,\qquad\Gamma=U^*U .
$$
The same symbols mean a single column and scalar in the scalar cases. Write $B_i=P_i+\sigma Q_i$ with $P_i$ of assigned parity, $Q_i$ opposite. All quantities without an explicit odd factor in the trial data are polynomials in $10r-6,3w-1$. In particular the off-diagonals of $G,\Gamma$ carry a factor $\sigma$.

The following strict controls use triples (value, $r$ derivative, $w$ derivative). Bounds on function-valued derivatives mean the norms of those derivatives. In the second table diagonal and off-diagonal bounds are entrywise.
$$
\begin{array}{c|c|c|c}
 &i=1,2&i=3&i=4\\ \hline
 \|p_i\|&(1.01,2.3,.13)&(1.01,2.8,.321)&(1.01,2.8,.321)\\
 \|q_i\|&(1.04,1.92,.12)&(1.1,8.12,.631)&(1.1,8.12,.631)\\
 D(P_i)&(.00053,.0081,.0016)&(.0015,.020,.0042)&(.00072,.0105,.0020)\\
 D(Q_i)&(.0016,.0223,.0037)&(.0045,.054,.0095)&(.0022,.029,.0045)
\end{array}                                                            \tag{5}
$$
$$
\begin{array}{c|c|c|c}
 &i=1,2&\text{cluster diagonal}&\text{cluster off-diagonal divided by }\sigma\\ \hline
 G&(10^{-8},.0000021,4\cdot10^{-8})&(.0000011,.00025,.000014)&(.0000022,.00052,.00003)\\
 \Gamma-I&(10^{-7},.000011,.0000003)&(.000008,.0012,.000044)&(.000017,.0023,.000081)
\end{array}                                                            \tag{6}
$$
Additional polynomial comparisons:
$$
\begin{gathered}
 2.45<a<2.80,\quad4.27<b<5.58,\qquad 6.77<t<8.27,\quad d<.64,\qquad
 \max(6.19,1.30 b+.04)<t-\sqrt d\le t+\sqrt d<8\ell/9,\\
 p(r,0),q(r,0)>7.1,\qquad |c|<1.65,\\
 (|a_r|,|b_r|,|p_r|,|q_r|,|c_r|)<(2.1,6.8,5.5,12.4,1.91),\\
 (|a_w|,|b_w|,|p_w|,|q_w|,|c_w|)<(.17,.59,.66,.88,.10),\quad
 |d_r|<6.7,\quad |d_z|<3.2 .
\end{gathered}                                                          \tag{7}
$$
Here and in (5)–(6) tuple inequalities are componentwise. The two-sided cluster comparisons check positive distances from $t$ and their squares minus $d$; no square-root approximation is made.

## 3. Counting and the two lower scalar levels

Write $\|\,\cdot\,\|_A$ for the energy norm and $\|\,\cdot\,\|_{A^{-1}}$ for its dual, and similarly for $A_0$. For collections of columns or finite matrices use Frobenius norm unless marked op. From (5) the two scalar residuals have dual norms $<.00075$; the cluster residual has Frobenius dual norm $<.0025$. These bounds apply for either form.

The intervals $a\pm.01,b\pm.01$ each contain a level by the scalar residual test in the tall-sector note. Let $P$ project onto the interval
$$
 (t-\sqrt d-.03,\ t+\sqrt d+.03).
$$
It contains at least two levels counting multiplicity. Indeed diagonalize $C$ orthogonally and use spectral expansion outside the interval to give
$$
 \|(I-P)U\|\le \sqrt{9.10}\,\|B\|_{A^{-1}}/.03<.26,
$$
since $\sqrt\mu/|\mu-\alpha|$ is maximized just outside $\alpha\pm.03$ for each trial eigenvalue $\alpha\le9.07$. By (6), $PU$ has rank two. The windows are disjoint and below (3). Thus they contain exactly levels 1, 2, and the pair 3, 4, respectively. At $\sigma=0$ the scalar tests identify two even lower modes. In the cluster $PU$ gives one nonzero column of each parity. The spectral projection is analytic locally by separation, regardless of equality within the pair.

For either lower mode with trial value $a_i=a,b$, the multipliers $\mu/|\mu-a_i|$ on nontarget levels are at most $4.4$ by (7). For the opposite wall parity the multipliers $\mu/|\mu-\lambda_i|$ are at most 5, since its first level exceeds $7.07$ and $\lambda_i<5.59$. With $\phi$ the aligned normalized scalar eigenfunction and $e=\phi-u_i$, the scalar projection argument from the tall-sector note gives
$$
 \|e\|_A<.0034,\quad\|e\|<.0022,\quad\|e\|_{A_0}<.0047,\quad
 |\lambda_i-a_i|\le1.011(10^{-8}+4.4\cdot.00075^2)<.0000026 .
$$
Here the orthogonal energy norm is at most $4.4\cdot.00075$ and the overlap error at most $.51(10^{-7}+(4.4\cdot.00075)^2/2.44)$. The divided opposite-parity bound is
$$
 \|e_{\rm opp}\|_{A_0}/\sigma\le5(1.401\cdot.0047+.0000026\cdot1.04/1.56+.0016)<.041 .
$$
Now $\|(u_i)_r\|<3.43,\ D((B_i)_r)<.0163$. The paired scalar identity (6) of the tall-sector note gives
$$
\begin{aligned}
 |(\lambda_i-a_i)_r|&<.0000021+2\cdot.0000026\cdot3.43+2\cdot.0034\cdot.0163+
  4.9\cdot.0034^2+6.8\cdot.0022^2<.00023,\\
 |(\lambda_i-a_i)_z|&<12[4\cdot10^{-8}+2\cdot.0000026(.13+.33\cdot.12)
   +2\cdot.0034(.0016+.33\cdot.0037)+.59\cdot.0022^2]\\
 &\quad+.0000026\cdot1.04(1.04+.041/1.56)+.041\cdot.0016+
       1.401\cdot.0047\cdot.041<.00064 .
\end{aligned}                                                           \tag{8}
$$
The analytic even scalar levels extend these estimates to the wall.

## 4. Cluster projection and opposite parity

In the cluster notation put
$$
 Y=PU,\quad E=U-Y,\quad M=Y^*Y=\Gamma-E^*E,\quad
 F=M^{-1}Y^*AY=C+L,\qquad ML=G-E^*B.
$$
Then $AY=YF$, and $F$ need not be symmetric, but $MF=F^*M$. Its invariants are $\widehat t=\operatorname{tr}F/2$ and $\widehat d=\operatorname{tr}(F-\widehat t I)^2/2$, the latter meaning half the trace of the **matrix square**. There is no division by the gap of $F$.

For either eigenvalue $\alpha$ of $C$ and a level $\mu$ outside $P$, the bounds in (3),(7) give $\mu/|\mu-\alpha|\le9$ and $\sqrt\mu/|\mu-\alpha|\le3.12$. In the upper tail use $9/\sqrt{8.33}$; for the lower tail $\mu\le b+.01$. After diagonalizing the trial matrix,
$$
 \|E\|_A<.0225,\quad\|E\|<.008,\quad\|E\|_{A_0}<.031 .
$$
Equations (5),(6) imply $\|\Gamma-I\|<.000014,\ \|G\|<.000002$. Consequently
$$
 \|M-I\|<.00008,\quad\|M^{-1}\|_{\rm op}<1.001,\quad
 \|Y\|_{\rm op}<1.001,\quad
 \|L\|<1.001(.000002+.0225\cdot.0025)<.000059.                         \tag{9}
$$
Thus $|\widehat t-t|<.00006$ and $|\widehat d-d|<.00007$ by expanding the trace square and using $\|C-tI\|=\sqrt{2d}$.

For a two-column function define its subscript $o$ to mean the **opposite** parity components of its two columns, divided by $\sigma$. For a $2\times2$ matrix this means its off-diagonal part divided by $\sigma$. Subscript $e$ keeps the assigned or diagonal part without division. Products respect this parity: for instance $(YL)_o=Y_e L_o+Y_o L_e$. We use
$$
                         T_o=\|E_o\|_{A_0}<.65 .                         \tag{10}
$$
Here is a derivation. First $\|M_o\|\le .000025+.0103T_o$ by (6) and $\|E_o\|\le T_o/1.56$. Taking the off-diagonal part in (9)'s defining equation, with $\|B_o\|_{A_0^{-1}}<.0051$ from (5),
$$
 \|L_o\|\le1.001[.0000032+.0025T_o+.031\cdot.0051+
       (.000025+.0103T_o)\cdot.000059]<.000163+.00251T_o.
$$
Here the diagonal part of $M$ has inverse norm below 1.001. Thus
$$
 \|(YL)_o\|_{A_0^{-1}}
 \le[1.001(.000163+.00251T_o)+(1.56+T_o/1.56)\cdot.000059]/1.56
 <.000165+.00165T_o .
$$
Let $P_0$ be the wall cluster projection at the same $r$. Taking opposite parity in $AE=EC+B-YL$ gives
$$
 A_0E_o-E_o C_e=-U_s E_e+E_e C_o+B_o-(YL)_o .
$$
On $I-P_0$ the wall resolvent multiplier for either diagonal entry of $C$ is at most 10: lower levels are below 5.59 and the diagonal entries exceed 6.19; upper levels exceed $17.2-11r$ and the entries are below $8\ell/9$. Hence
$$
 \|(I-P_0)E_o\|_{A_0}
 <10[1.401\cdot.031+.008\cdot1.65/1.56+.0051+.000165+.00165T_o]
 <.572+.0165T_o.                                                        \tag{11}
$$

If $\sigma\ge.06$, (10) already follows from $.031/\sigma$. Otherwise use $U^*E=E^*E$. In the wall cluster let $\phi_j^0$ be the unit mode of parity $j=3,4$ with
$$
 p_j(r,0)=\alpha_j\phi_j^0+E_j(r,0),\qquad \alpha_j>.999
$$
after sign alignment; this follows from (9). Pair $E_i$ with the column $u_j$ for $j\ne i$. After dividing the pairing by $\sigma$, the terms other than $\alpha_j\langle\phi_j^0,(E_o)_i\rangle$ are bounded as follows. The $q_j$ term costs $1.1\|E_i\|$. The difference $p_j(r,w)-p_j(r,0)$ costs $.321\cdot12\sigma\|E_i\|$ since $w\le12\sigma^2$. The wall error contributes at most $.008\|(E_o)_i\|$ by its definite parity. Finally the off-diagonal of $E^*E$ divided by $\sigma$ has Frobenius norm at most $2\cdot.008\|E_o\|$. Only the one opposite-parity wall mode contributes for each column. Taking the Euclidean sum over columns and using $\lambda_4(r,0)<9.10$ gives
$$
 \|P_0E_o\|_{A_0}\le\frac{\sqrt{9.10}}{.999}
 \big[(1.1+.321\cdot12\cdot.06)\cdot.008+3\cdot.008T_o/1.56\big]
 <.033+.047T_o .
$$
Adding (11) proves (10). In particular $\|M_o\|<.0068$ and $\|L_o\|<.00181$.

## 5. Paired differentiation without a cluster gap

Take $W=I/2$ for the half-trace or $W=F-\widehat t I$ for the discriminant. Let $W_*$ denote $I/2$ or $C-tI$, respectively. Then $J=WM^{-1}$ is symmetric and $FJ=JF^*$. For either derivative (prime), the exact invariant derivative is $\operatorname{tr}(W F')$. We claim
$$
\begin{aligned}
 \operatorname{tr}(W F')={}&\operatorname{tr}(W C')\\
 &+\operatorname{tr}J\left\{G'-\Gamma'L-E^*B'-B'^*E+2E^*U'L
                         -C'E^*E+E^*A'E\right\}.
\end{aligned}                                                           \tag{12}
$$
In particular **no derivative of $E$** needs estimating.

To prove (12), differentiate $AY=YF$, multiply by $Y^*$ and take the trace against $J$; the two terms with $Y'$ cancel by $FJ=JF^*$. Thus the derivative is $\operatorname{tr}(JY^*A'Y)$. Use
$$
 A'U=B'+U'C+UC'-AU',\qquad
 U^*A'E=B'^*E+C U'^*E+C'E^*E-U'^*(EC+B-YL).
$$
In $Y^*A'Y=Y^*A'U-U^*A'E+E^*A'E$ replace $Y^*B'$ by $G'-U'^*B-E^*B'$. The leftover connection terms apart from those displayed on the right of (12) are accounted for by
$$
 Y^*U'C-F^*Y^*U'+U'^*E C-CU'^*E-U'^*Y L .
$$
Inside the weighted trace the first difference becomes $-Y^*U'L$ and the second becomes $-U'^*EL+L^*U'^*E$. By symmetry of $J$ their sum with the last term gives $-\Gamma'L+2E^*U'L$ inside that trace, proving the identity.

### Quantitative transfer

From (9),(10) and $\|C-tI\|_{\rm op}=\sqrt d$,
$$
 \|J\|_{\rm op}<.801,\quad \|J\|<1.14,\quad \|J_o\|<2.36,\quad
 \|W-W_*\|<.000059,\quad \|(W-W_*)_o\|<.00181 .
$$
For example $\|(M^{-1})_o\|\le1.001^2\|M_o\|$ by the two-by-two inverse, and $\|W_o\|\le\sqrt2\cdot1.65+.00181$.

Split the $z$ derivative of each **trial** quantity into its regular part $(3/r^2)\partial_w$ with explicit odd factors $\sigma$ held fixed (but differentiating all polynomial $z=r^2w/3$ terms) and its singular part from replacing those explicit factors by $1/(2\sigma)$. This is applied to the already formed $B,G,\Gamma$ as well as $U,C$; no product rule between the two parts separately is assumed. In this splitting $A'_{{z,\rm reg}}=0,\ A'_{{z,\rm sing}}=U_s/(2\sigma)$. The following are direct consequences of (4)–(7); $A'$ uses the operator norm in relative form coordinates.
$$
\begin{array}{c|rrrrrr}
 &\|C'\|&\|U'\|&\|B'\|_{\rm dual}&\|G'\|&\|\Gamma'\|&\|A'\|_{\rm rel}\\\hline
 r &13.8&8.5&.046&.00044&.0022&4.9\\
 z,\ {\rm reg}&13.3&9.1&.10&.00030&.00090&0\\
 \sigma\cdot(z,\ {\rm sing})&1.17&.78&.00255&.0000016&.0000121&1.401/2
\end{array}                                                            \tag{13}
$$
The first two rows use $A$-based norms and the last $A_0$-based norms. For example the radial residual is bounded by
$\sqrt{.020^2+.0105^2}+.472\cdot.0051+.33\sqrt{.054^2+.029^2}<.046$;
the regular $z$ residual costs at most
$12[\sqrt{.0042^2+.0020^2}+.33\sqrt{.0095^2+.0045^2}]<.10$.
The factor $\sigma$ in the last row multiplies the derivatives, not the underlying quantities.

Subtract $\operatorname{tr}(W_* C')$ from (12). For either of the first two rows with entries $(c_1,u_1,b_1,g_1,m_1,a_1)$ the absolute error is bounded by
$$
 .000059c_1+1.14(g_1+m_1\cdot.000059)+.801[
   2\cdot.0225 b_1+2\cdot.008u_1\cdot.000059+c_1\cdot.008^2+a_1\cdot.0225^2]<.006 .
$$
For the singular row each trace containing a factor of opposite parity or off-diagonal type must pick up at least one other such factor. More precisely, if $K$ is a matrix and $V_o$ consists of opposite-parity columns, then
$$
 |\operatorname{tr}(K E^*V_o)/\sigma|
 \le(\|K\|_{\rm op}\|E_o\|+\|K_o\|\|E\|)\|V_o\|
$$
with compatible energy and dual norms as needed, by splitting the two parities. The analogous estimate for off-diagonal matrices is just the diagonal/off-diagonal product rule. Put $L_c=.801\cdot.00181+2.36\cdot.000059$, bounding $\|(LJ)_o\|$. Applying (10) to the six types of terms in the order $(W-W_*)C'$, $G',\Gamma'L$, the $B'$ pair, $U'$, $C'E^*E$ and $E^*A'E$, gives the following upper bound for the singular contribution:
$$
\begin{aligned}
 &.00181\cdot1.17 + 2.36\cdot.0000016+.0000121 L_c\\
 &+2(.801\cdot.65+2.36\cdot.031)\cdot.00255
  +2(.801\cdot.000059\cdot.65/1.56+L_c\cdot.008)\cdot.78\\
 &+1.17(.801\cdot2\cdot.008\cdot.65/1.56+2.36\cdot.008^2)\\
 &+1.401(.801\cdot.65\cdot.031+2.36\cdot.031^2/2)<.037 .
\end{aligned}
$$
In the last line the diagonal of $E^*U_s E$ pairs assigned with opposite components, while its off-diagonal is paired with $J_o$. We conclude, for either $f=t,d$,
$$
              |\widehat f_r-f_r|<.01,\qquad |\widehat f_z-f_z|<.05 .      \tag{14}
$$
At the wall the unordered invariant pair is analytic and even by reflection. The estimates extend in $z$ by continuity.

## 6. Final signed polynomial comparisons

Put $x=(\log a)_r,\ y=(\log a)_z,\ X=(\log(b/a))_r,\ Z=(\log(b/a))_z$, and $D_*=X\partial_z-Z\partial_r$. Hats on $x,y,X,Z$ indicate the actual levels. The replay gives
$$
\begin{gathered}
 |x|<.84,\quad |y|<.42,\quad |x+X|<1.59,\quad|y+Z|<.85,\\
 -.76<X<-.39,\qquad -.44<Z<-.35,\\
 |D_*t-t(Xy-Zx)|<.26,\qquad -D_*d+2d(Xy-Zx)>1.02 .
\end{gathered}                                                          \tag{15}
$$
All tests clear positive denominators. In particular the common denominator of the final line is $ab r^2/3$, and the numerator for $D_*f-jf(Xy-Zx)$ is
$$
 (b_ra-ba_r)f_w-(b_wa-ba_w)f_r-jf(b_ra_w-b_wa_r).
$$

By (8), single log-level derivative errors are smaller than $.0001,.00027$ in $r,z$. Thus $|\widehat X-X|<.0002,\ |\widehat Z-Z|<.00054$, proving the two radial and shear signs of (1). Also the error of $Xy-Zx$ is below $.00082$ and its true absolute value below $.70$. From (7), $|t_r|,|t_z|,|d_r|,|d_z|<9.3$. Thus for either $f=t,d$ the error between $\mathcal D\widehat f$ and $D_* f$ is below
$$
 .761\cdot.05+.441\cdot.01+(.0002+.00054)\cdot9.3<.05.
$$
The normalization term adds less than $.008$ for the half-trace and $.002$ for the discriminant by (9). This proves (2) and hence the crossing-safe orientation in (1).

## 7. Reproduction

Use NumPy with assertions enabled, preferably OPENBLAS_NUM_THREADS=1, and run triangle_tall_cluster.py. The trigonometric Gram, integer enclosure and convex-control mechanisms are the ones of the tall- and broad-sector notes. Relevant differences:

* The scalar scale is $2^{360}$, with the same 100-term alternating Machin sums (the omitted term is smaller than $2^{-360}$). The equilateral constraint now uses four columns, four vertices and cutoff 144. No equality decision between Ritz values is used.
* Bubble degree parameter 16 gives 153 normalized functions, total degree at most 19. The strong residual monomial space has degree at most 19. Vector primitives have degree at most 20 and curl potentials at most 21. The ordinary moment common denominator uses $M=\operatorname{lcm}(1,\ldots,43)$ as in the previous replay ($M^2$ for products of components before primitive denominators). The curl Gram weights the second component by 9. The inverse seed is rounded at scale $2^{105}$ and refined by four Newton steps; only the center with the parity mask is used in the direct Gram, so neither inverse accuracy nor parity of a floating eigensolver is assumed.
* The trial bidegree is $(9,9)$ with variables $10r-6,3w-1$. Trial columns are proposed by Ritz vectors at 10 by 10 tensor Chebyshev roots. For the cluster use the polar alignment with the columns at $(.60,0)$: if $Z$ is the sampled pair and $Z_0$ the reference, align by the orthogonal polar factor of $Z^*Z_0$ and rotate the two-by-two trial matrix by that same factor. In this way the sampled *subspace*, not a labeling of the two levels through a crossing, is interpolated. The opposite components and off-diagonal entry are divided by the nonzero sample $\sigma$ before interpolation. Exact dyadic rounding at $2^{-42}$ and parity projection give the witnesses. The scalar and matrix residual identities and inequalities are recomputed from these witnesses alone.
* The Bernstein derivative controls in each variable now multiply adjacent differences by $5n$ or $3n/2$ for degree $n$ in the differentiated variable. The script checks (5)–(7) and (15), using a single bivariate comparison on the whole rectangle rather than a spectral scan.

The practical scope is the star-shaped union described in §1, conditional only on the separately established earlier sector and inner-disk results for its other pieces. The proof above does not establish injectivity of the unrestricted map.

# Fixed-tip angular transport at finite height

Regional result with substantive exact arithmetic. This verifies the spectral hypotheses of **The fixed-tip quarter threshold** using one continuous trial family. It uses the analytical two-speed Airy barrier and the graded polynomial flux of the tall seven-fifths proof.

## 1. Chart and claim

On $|x|<y<1$ take the linear map
$$
 (x,y)\ \longmapsto\ (k x+k^2s y,\ y+ksx),
 \qquad u=\log k,\quad w=s^2,\quad T=k^{1/3},\quad s\ge0 .
$$
The tip has angle $2\arctan k$ and the two adjacent side lengths are $\sqrt{1+k^2}(1\pm ks)$. We prove on
$$
                  .333\le T\le.435,\qquad 0\le w\le1.60                          \tag{1}
$$
that the first three Dirichlet tones are simple. For $R=\lambda_2/\lambda_1,\ S=\lambda_3/\lambda_1,\ X=(\log R)_u,\ Z=(\log R)_w$ the bounds are
$$
 0<X<.211,\quad |Z|<.010,\qquad kX>1.27|Z|,\qquad
 \det D_{u,w}(\log R,\log S)<-.000009,\qquad
 R(T=.3451,w=1.5376)<1.249 .                                                  \tag{2}
$$
The smooth even derivative at $s=0$ is included.

Multiply all pulled-back eigenvalues by $k^2(1-k^2s^2)^2$. The resulting mass is ordinary and the form $A$ has coefficient matrix
$$
 M=\begin{pmatrix}1+k^4w&-ks(1+k^2)\\-ks(1+k^2)&k^2(1+w)\end{pmatrix}.
$$
Write $A=A_0+sU$ for the diagonal and mixed parts, so $U=2k(1+k^2)\partial_{xy}$ in the interior. The diagonal part preserves parity in $x$ and the mixed part interchanges it. Throughout (1),
$$
 M>\operatorname{diag}(1/4,1/1750),\qquad |A_u|\le2.75 A,\qquad
 0\le (A_0)_w\le1.04 A .                                                      \tag{3}
$$
Indeed $.00136<k^2<.007$. The first difference determinant is at least $k^2(.35-2wk^2)-.751/1750>0$. For the second bound the relative derivative matrix $M^{-1}M_u$ has trace $2-4k^2 w/(1-k^2w)\in(0,2]$ and determinant
$w[8k^4(1+w)-(1+3k^2)^2]/(1-k^2w)^2>-1.72$. For the last bound the determinant of $M-\nu\operatorname{diag}(k^4,k^2)$ divided by $k^2$, at $\nu=1/1.04$, is $1-\nu-2wk^2+k^4[(w-\nu)^2-\nu]>0$.

## 2. Fourth-tone comparison

The physical altitude when the longer adjacent side is scaled to one equals $h=2k(1-ks)/[(1+k^2)(1+ks)]$, so $h\le 2\cdot.435^3<.165$. The base fractions $a,b$ are in the assembly note, with $0<b<1/2$. If $\lambda$ denotes a level in form $A$, then the corresponding altitude-one level is $4\lambda/[(1+k^2)(1+ks)^2]$. By the two-speed Airy barrier,
$$
 \lambda_4>\ell=\frac{9.86}4\left(1+2.38T^2+.16k^2+\frac{kw}4\right)^3.        \tag{4}
$$
To see this, after extracting the factor $(9.86/4)^{1/3}$ the lower bound on $\lambda_4^{1/3}$ is, with $z=ks\le.105$, $c=.945\cdot16^{1/3}$,
$$
 (1+k^2)^{1/3}(1+z)^{2/3}+c T^2(1-z)^{2/3}/(1+k^2)^{1/3}.
$$
Here $c>2.38$, $c T^2<.451$. At $z=0$ use $(1+k^2)^{1/3}\ge1+.33k^2$ and $(1+k^2)^{-1/3}\ge1-k^2/3$. Its $z$ derivative is greater than $(2/3)(.967-.451\cdot1.038)>.32$, and $.32 s\ge w/4$. This proves (4).

## 3. Trial field and integer tests

The companion triangle_fixed_tip_quarters.py uses the doubly graded Duffy lift of the tall seven-fifths note §§2–4. The trial indices now satisfy $i\le34,\ j\le39,\ i+j\le54$ and the scaled bulk residual has bidegree at most $(40,46)$ in the Duffy coordinates, with the same two omitted moments. The stiffness and bulk blocks use the three operators $-\partial_{xx},-\partial_{yy},2\partial_{xy}$ directly without the equilateral prefactor. The horizontal and vertical flux weights are $1/4,1/1750$ by (3). Each parity Gram $\mathcal L$ is tested with a symmetric dyadic proposal $Q_0$ of denominator $2^{61}$, checking $\|\mathcal L Q_0-I\|_\infty<.01$. Thus $(100/99)Q_0$ is an upper inverse as before. Denote the associated dual majorant by $D$. It controls form dual norms both for $A$ and for each block of $A_0$; even and odd estimates add in squares in this majorant.

Use centered variables $T=.384+.051\xi,\ w=.8(1+\chi)$, each new variable in $[-1,1]$. Proposals at product Chebyshev roots use the retained levels and eigenvectors aligned at $k=.060,s=0$. For each row use a trial level $\alpha$, and write
$$
 f=p+s q,\qquad B=(A-\alpha)f=P+sQ,\qquad
 g=\langle f,B\rangle,\qquad n=\|f\|^2-1 ,
$$
with $p,P$ even and $q,Q$ odd. Interpolate $\alpha,p,q$ in bidegree $(11,12)$ and round coefficients to denominator $2^{58}$. No spectral assumption about the proposal is made. Bernstein controls use angular degree at least 36 and native radial degree. Controls of vector derivatives use adjacent differences times degree with factors $145/102$ and $5/8$ respectively, since $T/(6\cdot.051)\le145/102$. To bound a vector times $F(w)=1-w/4$, use the exact Bernstein product with endpoint values $1,3/5$; the same product is applied to the image under the upper inverse Gram. The replay uses integer balls of denominator $2^{130}$ and signed 26-bit product limbs, as in the predecessor. Run with NumPy and SciPy and assertions enabled, preferably with OPENBLAS_NUM_THREADS=1.

The following bounds hold for mass norms on $p,q$, $D$ on residuals, and the corresponding derivatives. The fourth column is needed only in the **third row** of the spectrum.
$$
 \begin{array}{c|rrrr}
 &0&u&w&\text{times } F(w)\\\hline
 p&1.05&2.9&.37&-\\
 q&.45&1&.19&-\\
 P&.00046&.0028&.00072&.00025\\
 Q&.00037&.0024&.00051&.00020
 \end{array}
$$
We have $|g|<.000002,\ |g_u|,|g_w|<.00002,\ |n|<.000015,\ 0<\alpha_w<.27$ and $|\alpha_u|<1.7,3.4,5.1$ in order. For the three trial levels temporarily called $a,b,c$,
$$
 \begin{gathered}
 3.31<a<4.32,\quad4.08<b<6,\quad4.82<c<7.67,\\
 b>1.21a+.03,\qquad c>1.169b+.03,\qquad
 (45-11.5w)(\ell-c)>\ell .
 \end{gathered}
$$
Put $x_i=\partial_u\log\alpha_i,\ z_i=\partial_w\log\alpha_i$. Scalar controls after clearing positive denominators give
$$
 \begin{gathered}
 |x_i|<.68,\quad |z_i|<.054,\quad x_2-x_1,\ x_3-x_2>.075,\quad
 \det[1,x,z]<-.000043,\\
 |x_i-x_j|<(.35,.21,.16),\qquad |z_i-z_j|<(.018,.009,.011)
                  \quad\text{for } (i,j)=(1,3),(2,1),(3,2) \text{ respectively},\\
 k(x_2-x_1)>1.27|z_2-z_1|+.001 .
 \end{gathered}
$$
At $(\xi,\chi)=(-389/510,461/500)$, i.e. $T=.3451,w=1.5376$, the test is $1.2485a-b>.001$.

## 4. Transfer at the moving pole

Write $\Delta=\sqrt{.00046^2+1.60\cdot.00037^2}$. Each interval $|\mu-\alpha|<.03$ contains spectrum since otherwise the squared inverse-energy residual would exceed $.03^2(1-|n|)/(\alpha+.03)>\Delta^2$. They are disjoint and below (4); simplicity and labeling follow. In particular the nontarget multipliers $\mu/|\mu-\alpha|$ are bounded in order by
$$
                   5.8,\qquad 7,\qquad 45 F(w).
$$
For the upper poles in rows 1 and 2 use $1.21/.21$ and $1.169/.169$. The lower poles in rows 2 and 3 are controlled directly by the same trial gaps and $|\mu-\alpha_j|<.03$ for lower rows. For the remaining upper poles use $45-11.5w\le45F(w)$.

With aligned mass-unit eigenvector $\phi$, let $e=\phi-f,\ l=\lambda-\alpha$. Put $C=5.8,7,45$ respectively and $\Gamma=\Delta$ except in row 3 where $\Gamma=\sqrt{.00025^2+1.60\cdot.00020^2}$. The multiplier times the residual norm is at most $C\Gamma$, since §3 bounds $F(w)D(B)$ in the third row. Thus by the same spectral decomposition as in the tall predecessor
$$
 \begin{gathered}
 \xi_0=.51(.000015+C^2\Gamma^2/3.28),\qquad
 \|e\|_A\le\eta=\sqrt{C^2\Gamma^2+8\xi_0^2},\qquad
 \|e\|\le E=.56\eta,\\
 |l|\le d=1.011(.000002+C\Gamma\Delta).
 \end{gathered}
$$
This gives the last test in (2) by the endpoint margin in §3.

For the angular derivative use the signed paired identity from the tall proof:
$$
 l'=g'-2l\langle\phi,f'\rangle+2\langle e,B'\rangle+
            \langle e,(A'-\alpha')e\rangle.
$$
Keep $g_w$ intact. Differentiating the explicit $s=\sqrt w$ factors on the right in $f,B,A$ contributes
$$
   -l\|q\|^2-J,\qquad
   J=\langle e_-/s,(A_{0,-}-\lambda)e_-/s\rangle\ge0 ,
$$
by the odd equation $(A_{0,-}-\lambda)e_-/s=-Q-Ue_++lq$. Indeed every odd diagonal level is at least $\pi^2$ by the one-dimensional Dirichlet bound on $0<x<y$ in each slice and the coefficient of $-\partial_{xx}$ is at least one.

Only in the first two rows do we need an upper bound on $J$. Their odd multipliers are below $\pi^2/(\pi^2-6.03)<2.6$. For the mixed form, relative to the diagonal energies the norm of $U$ is bounded by
$$
             \kappa=\frac{1+k^2}{\sqrt{(1+k^4w)(1+w)}} .
$$
Completing the parity square gives $\|e_+\|_{A_0}\le\eta/\sqrt{1-w\kappa^2}$. Thus the cost of $Ue_+$ in the odd dual norm is at most $(1+k^2)\eta/(1-k^2w)<1.025\eta$. Consequently
$$
                 J\le J_*=2.6(.00037+1.025\eta+.56d\cdot.45)^2
$$
in rows 1 and 2 by the odd equation. All estimates extend to $w=0$ by reflection and analytic simplicity.

Set $\Delta_u=\sqrt{.0028^2+1.60\cdot.0024^2}$, $\Delta_w=\sqrt{.00072^2+1.60\cdot.00051^2}$. The nonsingular field derivative norms are below $3.3,.5$ respectively. Using (3) and $0<\alpha_w<.27$ gives
$$
 \begin{aligned}
 |l_u|&\le .00002+6.6d+2\eta\Delta_u+2.75\eta^2+|\alpha_u| E^2,\\
 l_w&\le .00002+d+2\eta\Delta_w+.45^2d+1.04\eta^2,\\
 -l_w&\le .00002+d+2\eta\Delta_w+.45^2d+J_*+.27E^2\qquad(i=1,2).
 \end{aligned}
$$
Here the factors $3.3,.5$ follow by adding the $p$ and $s q$ estimates in squares. With hats for the true logarithmic columns one obtains
$$
 \begin{array}{c|ccccc}
 i&d&|l_u|&l_w^*&|\widehat x_i-x_i|&(\widehat z_i-z_i)^*\\\hline
 1&.0000046&.000130&.000082&.000042&.000026\\
 2&.0000051&.000173&.000105&.000045&.000027\\
 3&.0000127&.001350&.000333&.000285&.000071
 \end{array}
$$
The star denotes absolute value in rows 1 and 2 but only an upper bound in row 3. The last columns add $.68d,.054d$ to the respective unrounded derivative bounds and divide by $3.28,4.05,4.79$ in order. Thus the first-ratio estimates of (2) follow by §3; for the strict contrast inequality the extra cost is below $.083(.000042+.000045)+1.27(.000026+.000027)<.001$. In the determinant, first replace the radial column. The true radial entries retain their strict order so the third angular cofactor is positive. The total upward error is below
$$
 .011\cdot.000042+.018\cdot.000045+.009\cdot.000285+
 .161\cdot.000026+.351\cdot.000027+.211\cdot.000071<.000033 .
$$
This proves (2).

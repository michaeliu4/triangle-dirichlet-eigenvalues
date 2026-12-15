# Tilted continuation of the tall cluster arm

Regional extension, using the analytic identities of the paired tall-cluster note and a further exact-arithmetic certificate in triangle_tall_tilted.py. This is not an unrestricted solution. The geometric choice is to tilt the outer edge rather than pay the conditioning loss at an irrelevant far corner of an axial rectangle.

## 1. Chart, signs and attachment

Retain the notation $A=H+rV+\sigma U_s$, $A_0=H+rV$, $w=3\sigma^2/r^2$, $z=\sigma^2$, $\sigma\ge0$, $R=\lambda_2/\lambda_1$, $S=\lambda_3/\lambda_1$. Set
$$
 s=r+.09w,\qquad
 \boxed{\qquad .70\le r\le .78-.09w,\quad 0\le w\le2/3.\qquad}           \tag{1}
$$
The additional sector lies in the trial rectangle $.70\le s\le.78,\ 0\le w\le2/3$. Only (1) is needed for the analytic estimates. Use subscripts $s$ and $\zeta$ to denote $\partial_s|_w$ and $(3/r^2)\partial_w|_s$. Thus $\partial_s=\partial_r|_w$ is radial and $\partial_\zeta$ is the old $\partial_z|_r$ **minus** $(.27/r^2)\partial_s$. This column shear preserves the determinant. We obtain
$$
 (\log R)_s<-.54,\qquad
 \det D_{s,\zeta}(\log R,\log S)>.014\quad(\sigma>0).
$$
On the outer edge $s=.78$ only, $(\log R)_\zeta<-.019$, and at the tall wall $R_t(.78)<1.74$. No sign for $(\log R)_\zeta$ is needed in the rest of the region.

The previous arm ends at $r=.70$ for $0\le w\le2/3$; the new arm therefore leaves no radial gap. At the split $w=2/3$, $r=.72$ maps to broad radius $.72(1+\sqrt{2/3})/2<.66$. The broad cutoff is larger, and the same trans-seam bridge and connected-boundary proof apply. Specifically, with $\psi$ measured from broad to tall and $\theta=\pi/3-\psi$, retain $.66/\cos\psi$ through the split and thereafter use the cutoff
$$
                    \frac{.78-.27\tan^2\theta}{\cos\theta}.
$$
The outer trace decreases toward the split on the broad side as before and increases away from it on the tall side by the outer-edge sign just stated. The maximum is still the broad wall value while the broad arm is unchanged. A future broad extension could replace the broad cutoff if its own boundary and interior signs or complete fixed-level coverage are established; none is assumed here.

## 2. Fifth-level test and uniform estimates

Use the same rank-four Schur test as in the paired cluster note, now with rounded Ritz columns at $(r,\sigma)=(.72,.21)$. In units of hundredths the six triples $(r,\sigma,\alpha)$ for the vertex test are
$$
 (64,0,65),\ (64,31,72),\ (72,34,80),\
 (75,27,80),\ (78,11,79),\ (78,0,79).
$$
Here the positive comparison core is $\alpha H+rV+\sigma U_s$. The convex hull of these vertices contains (1): up to $r=.72$, use $\sigma\le(\sqrt2/3)r$ and compare with the first slanted edge at both its ends. Thereafter use the concave upper curve $f(r)=r\sqrt{(.78-r)/.27}$. The tangent at $.72$ is below the edge from $(.72,.34)$ to $(.75,.27)$, and the tangent at $.76$ has values $.94\sqrt{2/27}$ and $.40\sqrt{2/27}$ at $.75$ and $.78$, below the final slanted edge. The affine test and a quadratic majorant give
$$
 \lambda_5>16-10r-2.2\sigma\ \ge\ \ell=16-10r-r(.4+1.01w)>7.88 ,
$$
since $.4+1.01w\ge(2.2/\sqrt3)\sqrt w$.

With $k=9/(4\pi^2)$ the transformed form density obeys
$$
 k[(1+r)X^2+(1-r)Y^2/3-2\sigma XY/\sqrt3]\ge X^2/10+Y^2/80
$$
at all six vertices, hence throughout. The new weighted dual flux is $D(F)^2=10(\|f_x\|^2+8\|f_y\|^2)$, using the same parity mask. We have
$$
 A_0\le2A,\quad\|A_0^{-1/2}U_s A_0^{-1/2}\|_{\rm op}<1.6,\quad
 \|A^{-1/2}A_s A^{-1/2}\|_{\rm op}<5.5 .
$$
Indeed $r^2(1+4w/3)\le.72^2(1+8/9)<1$ and $r^2(1+w/3)\le.72^2(1+2/9)$ by increasing the two expressions along $r=.78-.09w$. Thus $\sigma/\sqrt{1-r^2}<1/2$ and the axial multiplier is at most $\sqrt{11/9}/(1-.72\sqrt{11/9})$. Further,
$$
 \sigma<.34,\quad \sigma_s<.472,\qquad
 3/r^2<6.13,\quad \sigma_\zeta=1/(2\sigma)-.27\sigma/r^3 .
$$
The last term has magnitude at most $.27$, since $\sigma/r\le\sqrt2/3$ and $r\ge.70$. For the regular/singular split of the cluster identity the **regular** derivative now includes $-.27\sigma/r^3$ on explicit odd factors and $A_{\zeta,\rm reg}=-(.27/r^2)A_s$, of relative norm below 3.1. The singular row is unchanged in form.

## 3. Polynomial inequalities and scalar transfer

Use the paired-cluster definitions of $p_i,q_i,P_i,Q_i$, scalar levels $a,b$, trial frame $U$, cluster matrix $C$ with entries $p,\sigma c,q$, $t,d$ and $B,G,\Gamma$. In the following triples derivatives are **$s,w$**, each at fixed other rectangle variable. The controls are strict.
$$
\begin{array}{c|c|c|c}
 &1,2&3&4\\\hline
 \|p_i\|&(1.01,2.73,.212)&(1.01,3.81,.40)&(1.01,3.81,.40)\\
 \|q_i\|&(.84,2.14,.15)&(1.21,11.65,.49)&(.86,4.03,.49)\\
 D(P_i)&(.00077,.0115,.00153)&(.00211,.0244,.0041)&(.00095,.0127,.0020)\\
 D(Q_i)&(.00225,.0307,.00683)&(.00616,.0635,.0181)&(.0028,.034,.0099)
\end{array}
$$
$$
\begin{array}{c|c|c|c}
 &1,2&\text{cluster diagonal}&\text{cluster off-diagonal}/\sigma\\\hline
 G&(10^{-9},10^{-8},10^{-9})&(2.5\cdot10^{-8},.000015,1.1\cdot10^{-7})&
 (8\cdot10^{-8},.000046,3.5\cdot10^{-7})\\
 \Gamma-I&(10^{-9},5\cdot10^{-8},10^{-9})&(2.3\cdot10^{-7},.000086,8.6\cdot10^{-7})&
 (2.3\cdot10^{-7},.000074,.0000021)
\end{array}
$$
$$
\begin{gathered}
 2.41<a<2.57,\quad4.13<b<4.66,\quad 6.59<t<7.26,\quad6.23<p,q<7.30,\\
 d<.391,\qquad\max(5.95,1.32b+.04)<t-\sqrt d\le t+\sqrt d<10\ell/11,\\
 |c|<1.78,\quad (|a_s|,|b_s|,|p_s|,|q_s|,|c_s|)<(2.21,7.14,6.8,13.01,4.07),\\
 (|a_w|,|b_w|,|p_w|,|q_w|,|c_w|)<(.026,.142,.49,.27,.252),\quad
 |d_s|<4.22,\quad |d_\zeta|<2.45 .
\end{gathered}
$$

The scalar and cluster dual bounds are $.0011$ and $.0033$, respectively. The same intervals $a_i\pm.01$ and $(t-\sqrt d-.03,t+\sqrt d+.03)$ give levels 1, 2 and the pair 3, 4: for the cluster the out-of-window ordinary norm is below $\sqrt{7.92}\cdot.0033/.03<.31$. Thus $\lambda_1>2.40$. For either scalar mode, the nontarget multiplier and the opposite wall multiplier are both at most 4.2, by the pointwise lower gap and the wall's first odd level $>6.20$ against $\lambda_2<4.67$. As before both lower wall modes are even. The aligned errors satisfy
$$
 \|e\|_A<.0047,\quad \|e\|<.0031,\quad \|e\|_{A_0}<.0067,\qquad
 |\lambda-a_i|<1.011(10^{-9}+4.2\cdot.0011^2)<.0000055 ,
$$
and $\|e_{\rm opp}\|_{A_0}/\sigma<4.2(1.6\cdot.0067+.0000055\cdot.84/1.54+.00225)<.055$.
The regular columns $(\|(u_i)'\|,D(B_i'))$ are bounded by $(3.86,.0231)$ and $(1.84,.0243)$ respectively. For example the second dual bound is $6.13(.00153+.34\cdot.00683)+.27\cdot.00225<.0243$. The paired scalar formula yields
$$
\begin{aligned}
 |(\lambda-a_i)_s|&<10^{-8}+2\cdot.0000055\cdot3.86+2\cdot.0047\cdot.0231+
  5.5\cdot.0047^2+7.14\cdot.0031^2<.00046,\\
 |(\lambda-a_i)_\zeta|&<6.13\cdot10^{-9}+2\cdot.0000055\cdot1.84+
 2\cdot.0047\cdot.0243+3.1\cdot.0047^2+6.13\cdot.142\cdot.0031^2\\
 &\quad+.0000055\cdot.84(.84+.055/1.54)+.055\cdot.00225+
 1.6\cdot.0067\cdot.055<.00108 .
\end{aligned}                                                           \tag{2}
$$

## 4. Transfer for the cluster

Continue with the earlier notation $Y,E,M,F,L$ and opposite-parity subscript $o$ (opposite components or off-diagonal entries **divided by $\sigma$**). The two nontarget multipliers are bounded by 11 and $11/\sqrt{7.88}$: the upper tail uses $\ell$, the lower tail uses $1.32b+.04$. This gives
$$
 \|E\|_A<.037,\quad \|E\|<.013,\quad \|E\|_{A_0}<.052,\quad
 \|M-I\|<.00017,\quad \|L\|<.000124 .
$$
Indeed $\|\Gamma-I\|<.0000004$ and $\|G\|<.00000006$. In particular $|\widehat t-t|<.000124$ and $|\widehat d-d|<.00012$ by trace expansion.

For clarity, repeat the divided opposite estimates with the new parameters. Put $T_o=\|E_o\|_{A_0}$. Then
$$
\begin{aligned}
 \|M_o\|&<.0000004+.0169 T_o,\\
 \|L_o\|&<1.001[.00000013+.0033T_o+.052\cdot.0068+
   (.0000004+.0169T_o)\cdot.000124]<.000355+.00331T_o,\\
 \|(YL)_o\|_{A_0^{-1}}
 &\le[1.001(.000355+.00331T_o)+(1.57+T_o/1.54)\cdot.000124]/1.54
 <.00036+.00221T_o .
\end{aligned}
$$
Here $\|B_o\|_{A_0^{-1}}<.0068$. The opposite equation compares at the **same $r$**, not the same $s$. For the wall modes outside $P_0$ the multiplier relative to $p,q$ is at most $9.2$, since the wall fifth level exceeds $16-10r\ge8.2$ and $6.23<p,q<7.30$. Thus
$$
 \|(I-P_0)E_o\|_{A_0}
 <9.2[1.6\cdot.052+.013\cdot1.78/1.54+.0068+.00036+.00221T_o]
 <.970+.0204T_o.
$$
If $\sigma\ge.05$, then $T_o<.052/.05$. Otherwise the full comparison from $w$ to 0 at fixed $r$ stays in (1), and the bound for the variation of $p_j$ uses $.40+.09\cdot3.81$ instead of its fixed-$s$ derivative alone. As in the paired cluster note,
$$
 \|P_0E_o\|_{A_0}\le\frac{\sqrt{7.92}}{.999}
   \left[((.40+.09\cdot3.81)\cdot6.13\cdot.05+1.21)\cdot.013+
    3\cdot.013T_o/1.54\right]<.053+.0714 T_o .
$$
Adding proves $T_o<1.15$. In particular $\|L_o\|<.0042$ and $\|M_o\|<.020$.

Apply the paired trace identity (12) from the preceding cluster note, without changing its $W,W_*,J$. We have $\|J\|_{\rm op}<.63,\ \|J\|<1,\ \|J_o\|<2.55$ from the preceding bounds and $\sqrt d<.626$. The norms of $W-W_*$ and $(W-W_*)_o$ are below $.000124$ and $.0042$. The counterpart of that note's derivative table (13) is
$$
\begin{array}{c|rrrrrr}
 &\|C'\|&\|U'\|&\|B'\|_{\rm dual}&\|G'\|&\|\Gamma'\|&\|A'\|_{\rm rel}\\\hline
 s &15.1&12&.056&.00005&.00017&5.5\\
 \zeta,\ {\rm reg}&5&5.4&.075&.000003&.00002&3.1\\
 \sigma\cdot(\zeta,\ {\rm sing})&1.26&.78&.0034&.00000006&.00000017&1.6/2
\end{array}
$$
Here, for example, the regular $\zeta$ residual uses
$6.13[\sqrt{.0041^2+.0020^2}+.34\sqrt{.0181^2+.0099^2}]+.27\cdot.0068<.075$.
The $U'$ singular row uses $\sqrt{1.21^2+.86^2}/2<.78$.

For either of the first two rows $(c_1,u_1,b_1,g_1,m_1,a_1)$ the derivative error of either invariant is bounded by
$$
 .000124c_1+g_1+m_1\cdot.000124+.63[2\cdot.037b_1+2\cdot.013u_1\cdot.000124+
       c_1\cdot.013^2+a_1\cdot.037^2]<.011 .
$$
For the last row put $L_c=.63\cdot.0042+2.55\cdot.000124$. The extra contribution is bounded by
$$
\begin{aligned}
 &.0042\cdot1.26+2.55\cdot.00000006+.00000017 L_c\\
 &+2(.63\cdot1.15+2.55\cdot.052)\cdot.0034
  +2(.63\cdot.000124\cdot1.15/1.54+L_c\cdot.013)\cdot.78\\
 &+1.26(.63\cdot2\cdot.013\cdot1.15/1.54+2.55\cdot.013^2)\\
 &+1.6(.63\cdot1.15\cdot.052+2.55\cdot.052^2/2)<.094 .
\end{aligned}
$$
For $f=t,d$ this gives
$$
             |\widehat f_s-f_s|<.013,\qquad|\widehat f_\zeta-f_\zeta|<.106 .
$$

## 5. Sign and replay

For $x=(\log a)_s,\ y=(\log a)_\zeta,\ X=(\log(b/a))_s,\ Z=(\log(b/a))_\zeta$ let $D_*=X\partial_\zeta-Z\partial_s$. The cleared polynomial tests are
$$
\begin{gathered}
 |x|<.92,\quad |y|<.08,\quad |x+X|<1.73,\quad |y+Z|<.17,\\
 -.82<X<-.55,\quad |Z|<.13,\quad
 |D_*t-t(Xy-Zx)|<.332,\quad -D_*d+2d(Xy-Zx)>.81,\\
 Z|_{s=.78}<-.02,\qquad (1.74a-b)|_{s=.78,w=0}>.0001 .
\end{gathered}
$$
By (2) the errors in the individual log derivatives are below $.0002,.00046$ respectively. Hence the asserted radial and boundary signs follow, as does the wall ratio bound. The errors in $X,Z$ are below $.0004,.00092$, and that in $Xy-Zx$ is below $.0013$, with true magnitude below $.20$. For $f=t,d$ the directional derivative error is less than
$$
 .821\cdot.106+.131\cdot.013+.0004\cdot2.45+.00092\cdot9.91<.10.
$$
We used $\max(|t_s|,|d_s|)<9.91$ and $\max(|t_\zeta|,|d_\zeta|)<2.45$. The additional normalization errors are less than $.010$ and $.002$, respectively. Thus the actual invariants of the preceding note satisfy
$$
 \mathcal N>.70,\qquad |\mathcal M|<.45,\qquad \widehat d<.392 .
$$
At positive shear, an interior zero of $\widehat d$ is impossible by nonnegativity and $\mathcal N>0$; separation of the pair from the rest permits the same argument at edges. The determinant in (1)'s chart is greater than
$(.70/(2\sqrt{.392})-.45)/7.27>.014$ as claimed.

Run triangle_tall_tilted.py with Python, NumPy, assertions enabled, preferably OPENBLAS_NUM_THREADS=1. The script uses the paired-cluster replay's same integer-ball scale, total-degree 19 bubble trial functions, full residual flux and parity convention, and tensor powers through bidegree $(9,9)$. The only parameter change for interpolation is $s=.74+.04x,\ w=(1+y)/3,\ r=s-.09w$, with the polar alignment made against the pair at $(r,\sigma)=(.72,0)$ in the order odd, even. Derivative controls use factors $25n/2$ and $3n/2$. Equality of a reference Ritz ordering is never assumed in the verification: the sampled pair only proposes dyadic coefficients. The sign checks use the full bivariate Bernstein controls except that the final two use the upper $s$ edge and its wall endpoint.

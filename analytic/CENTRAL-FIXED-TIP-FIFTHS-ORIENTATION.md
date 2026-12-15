# Actual central pointed sector through the first-ratio threshold 6/5

Regional result using a continuous trial polynomial and substantive exact arithmetic. The proof extends **Fixed-tip angular transport at finite height** (the quarter chart), with the same notation and the same two-speed Airy fourth-tone bound. It does **not** on its own give an all-angle inverse theorem at $6/5$.

## 1. New chart

Write $u=\log k$, $T=k^{1/3}$ and $w=s^2$ as in the quarter chart, with $s\ge0$, tip angle $2\arctan k$ and true ratios $R=\lambda_2/\lambda_1,\ S=\lambda_3/\lambda_1$. On
$$
                   .300\le T\le.334,\qquad 0\le w\le1.20                         \tag{1}
$$
the three tones are simple and
$$
 \begin{gathered}
   (\log R)_u>.074,\qquad k(\log R)_u>1.27|(\log R)_w|,\qquad
   \det D_{u,w}(\log R,\log S)<-.000003,\\
                   R(T=.300,w)<1.19\quad(0\le w\le1.20).
 \end{gathered}                                                                \tag{2}
$$
The smooth one-sided angular convention includes $s=0$.

On the pulled-back reference triangle $|x|<y<1$ the form $A=A_0+sU$ has matrix
$$
 M=\begin{pmatrix}1+k^4w&-ks(1+k^2)\\-ks(1+k^2)&k^2(1+w)\end{pmatrix}.
$$
Here $.000729\le k^2<.0014$. We have $M>\operatorname{diag}(1/4,1/2800)$, since the difference determinant is at least
$k^2(.45-2.01wk^2)-.751/2800>0$. The same derivative bounds
$|A_u|\le2.75A,\ 0\le(A_0)_w\le1.04A$ follow by the trace and determinant computations of the quarter chart; only the upper bounds on $k,w$ enter those derivative tests. The same fourth-tone bound
$$
        \lambda_4>\ell=\frac{9.86}4\left(1+2.38T^2+.16k^2+\frac{kw}4\right)^3
$$
holds by its §2 since $T\le.435$ and $w\le1.60$.

## 2. Integer tests on the continuous chart

The companion triangle_fixed_tip_fifths.py uses the quarter replay with trial indices $i\le34,\ j\le38,\ i+j\le54$ and scaled residual bidegree at most $(40,45)$; the same two endpoint moments are removed. The graded dual flux uses weights $1/4,1/2800$ and the same verified inverse construction. The proposal center is $k=.032,s=0$, and the interpolant of the trial level $\alpha$, even part $p$ and odd coefficient $q$ of $f=p+s q$ has bidegree $(7,11)$ in $\xi,\chi$ where
$$
                 T=.317+.017\xi,\qquad w=.60(1+\chi) .
$$
The signed arithmetic, proposal rounding, and Bernstein controls are as in §3 of the quarter proof. For vector derivatives the adjacent-difference factors multiplying the degree are now $334/102$ and $5/6$ by $T/(6\cdot.017)\le334/102$ and $1/1.20=5/6$. For $F=1-w/4$ the two Bernstein endpoint values are $1,.70$.

Write $B=(A-\alpha)f=P+sQ$, $g=\langle f,B\rangle$, $n=\|f\|^2-1$. In the mass norm on $p,q$ and the dual majorant on $P,Q$ the tape verifies
$$
 \begin{array}{c|rrrr}
 &0&u&w&\text{times }F\text{ (third row only)}\\\hline
 p&1.05&2.6&.29&-\\
 q&.32&.8&.12&-\\
 P&.00029&.0017&.00055&.00021\\
 Q&.00026&.0014&.00045&.00019
 \end{array}
$$
Also $|g|<.000001,\ |g_u|,|g_w|<.00001,\ |n|<.000010,\ 0<\alpha_w<.11$ and $|\alpha_u|<.8,1.5,2.2$ respectively. For the three trial levels $a,b,c$,
$$
 \begin{gathered}
 3.14<a<3.41,\quad 3.73<b<4.21,\quad 4.28<c<4.96,\\
 b>1.18a+.01,\qquad c>1.14b+.01,\qquad
 (45-11.5w)(\ell-c)>\ell .
 \end{gathered}
$$
With $x_i=\partial_u\log\alpha_i,\ z_i=\partial_w\log\alpha_i$, the remaining tests give
$$
 \begin{gathered}
 |x_i|<.46,\quad |z_i|<.03,\quad x_2-x_1,\ x_3-x_2>.075,\quad
 \det[1,x,z]<-.000016,\\
 |x_i-x_j|<(.25,.14,.11),\qquad |z_i-z_j|<(.003,.0016,.0016)
             \quad\text{for }(i,j)=(1,3),(2,1),(3,2)\text{ respectively},\\
 k(x_2-x_1)>1.27|z_2-z_1|+.0005 .
 \end{gathered}
$$
At $\xi=-1$ the tape verifies $1.19a-b>.003$ for all $\chi$.

## 3. Transfer to the true spectrum

Let $H(x,y)=\sqrt{x^2+1.20y^2}$ and put
$$
 \Delta=H(.00029,.00026),\quad
 \Delta_u=H(.0017,.0014),\qquad\Delta_w=H(.00055,.00045).
$$
As in the quarter proof, each interval $|\lambda-\alpha|<.01$ contains spectrum because
$.01^2(1-|n|)/(\alpha+.01)>\Delta^2$. The intervals are disjoint and below $\ell$. Hence the tones are simple and the nontarget multipliers $\mu/|\mu-\alpha|$ are bounded by $6.6,8.2,45F$ respectively (upper poles in the first two rows use $1.18/.18$ and $1.14/.14$).

Put $C=6.6,8.2,45$ respectively and $\Gamma=\Delta$ except in the third row where $\Gamma=H(.00021,.00019)$. With aligned mass-unit eigenvector $\phi$, $e=\phi-f,\ l=\lambda-\alpha$, the spectral transfer is
$$
 \begin{gathered}
 \xi_0=.51(.000010+C^2\Gamma^2/3.12),\qquad
 \|e\|_A\le\eta=\sqrt{C^2\Gamma^2+5.1\xi_0^2},\qquad
 \|e\|\le E=.57\eta,\\
 |l|\le d=1.011(.000001+C\Gamma\Delta).
 \end{gathered}
$$
For clarity, the squared mass component off $\phi$ is at most $C^2\Gamma^2/3.12$, hence the loss on the aligned component is at most $\xi_0$. Pairing $B$ with $f$ gives the bound on $l$ after subtracting the off-target sum bounded by $C\Gamma\Delta$.

The odd diagonal lower bound is $\pi^2$; for the first two rows the odd pole multiplier is at most $\pi^2/(\pi^2-4.22)<1.8$. The mixed cost in the odd dual norm is at most $(1+k^2)\eta/(1-k^2w)<1.01\eta$. Hence use
$$
             J_*=1.8(.00026+1.01\eta+.57d\cdot.32)^2
$$
in rows 1 and 2. The signed paired identity and odd completion of §4 of the quarter proof, with $2H(2.6,.8)<5.6,\ 2H(.29,.12)<.64$, now read
$$
 \begin{aligned}
 |l_u|&\le .00001+5.6d+2\eta\Delta_u+2.75\eta^2+|\alpha_u| E^2,\\
 l_w&\le .00001+.64d+2\eta\Delta_w+.32^2d+1.04\eta^2,\\
 -l_w&\le .00001+.64d+2\eta\Delta_w+.32^2d+J_*+.11E^2\quad(i=1,2).
 \end{aligned}
$$
Writing hats for the true logarithmic slopes gives
$$
 \begin{array}{c|ccccc}
 i&d&|l_u|&l_w^*&|\widehat x_i-x_i|&(\widehat z_i-z_i)^*\\\hline
 1&.0000022&.000056&.000032&.000019&.000011\\
 2&.0000024&.000075&.000041&.000021&.000012\\
 3&.0000065&.000721&.000219&.000171&.000052
 \end{array}
$$
As before, stars denote absolute bounds except in row 3, where they are upper bounds. The last columns add $.46d,.03d$ to the respective unrounded derivative errors and divide by $3.12,3.71,4.26$. Replace the radial column first; its entries retain strict order so only the upper angular error is needed in row 3. The total upward determinant error is below
$$
 .0016\cdot.000019+.003\cdot.000021+.0016\cdot.000171+
 .111\cdot.000011+.251\cdot.000012+.141\cdot.000052<.000012 .
$$
The endpoint and first-ratio claims follow immediately by the level and slope errors, proving (2).

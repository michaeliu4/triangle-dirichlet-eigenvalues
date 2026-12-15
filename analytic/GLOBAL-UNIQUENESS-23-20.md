# Two continuous continuations and the first-ratio threshold 23/20

## 1. Central chart

With $u=\log k,\ T=k^{1/3},\ w=s^2$ in the central chart, the first three true tones are simple and
$$
 \det D_{u,w}(\log R,\log S)<-7\cdot10^{-7},
 \quad R|_{T=.266}<1.15
 \qquad (.266\le T\le.301,\ 0\le w\le1.14).                                     \tag{1}
$$
The squared angular variable includes $s=0$. Use **A shorter virtual-sector comparison for the fourth tone** for
$$
          \lambda_4>2.466(1+2.65T^2)^3(1-.508k)=\ell .
$$
The quarter-chart scaled form satisfies $M>\operatorname{diag}(1/4,1/6000)$, $|A_u|\le2.6A$, $0\le(A_0)_w\le1.04A$. Indeed $.000354<k^2<.00075$; the first difference determinant is at least $k^2(.465-2.01wk^2)-.751/6000>0$, and the relative $u$-derivative has trace in $[0,2]$ and determinant greater than $-1.16$ by the quarter proof. The remaining estimate follows from the same determinant bound there.

### Continuous checks

The companion triangle_fixed_tip_fifteen.py uses the fixed-tip fifths method with trial indices $i\le38,\ j\le40,\ i+j\le56$, bulk bidegrees $(44,47)$ and the corresponding horizontal and vertical flux weights above. The proposal centered at $k=.023,s=0$ uses bidegree $(7,11)$ in $\xi,\chi$ with $T=.2835+.0175\xi,\ w=.57(1+\chi)$. The adjacent Bernstein difference factors multiplying degree are $301/105$ and $50/57$. All other arithmetic conventions are unchanged; the unused weighted fourth output column is not needed.

Write the trial $f=p+s q$ and residual $B=(A-\alpha)f=P+sQ$, $\alpha$ the trial level. For $g=\langle f,B\rangle,\ n=\|f\|^2-1$ the exact tests give
$$
 \begin{array}{c|rrr}
         &0&u&w\\\hline
 p&1.05&2.60&.25\\
 q&.27&.66&.09\\
 P&.00025&.00135&.00045\\
 Q&.00024&.00125&.00035\\
 |g|&10^{-8}&10^{-7}&10^{-7}
 \end{array}
 \quad |n|<10^{-6},\quad
 |\alpha_u|<(.57,1.1,1.6),\quad 0<\alpha_w<.074 .
$$
The first two field rows are in mass and the next two in the dual flux majorant. For trial levels $a,b,c$ and $x_i=\partial_u\log\alpha_i,\ z_i=\partial_w\log\alpha_i$:
$$
 \begin{gathered}
 2.98<a<3.21,\quad3.42<b<3.81,\quad3.82<c<4.37,\\
 b>1.14a+.005,\qquad c>1.11b+.005,\qquad 19c<18\ell,\\
 |x_i|<.46,\quad|z_i|<.03,\quad x_2-x_1,\ x_3-x_2>.06,\quad
 \det[1,x,z]<-5.1\cdot10^{-6},\\
 |x_i-x_j|<(.199,.111,.088),\qquad |z_i-z_j|<(.0018,.001,.0009)
                  \quad ((i,j)=(1,3),(2,1),(3,2)),\\
                    1.15a-b>.005\qquad(T=.266).
 \end{gathered}
$$

### Transfer

Put $H(x,y)=\sqrt{x^2+1.14y^2}$ and
$\Delta=H(.00025,.00024),\ \Delta_u=H(.00135,.00125),\ \Delta_w=H(.00045,.00035)$.
Since $\Delta^2<.005^2(1-|n|)/(\alpha+.005)$ each trial has spectrum within $.005$. The intervals are disjoint and below the fourth barrier, so the levels are simple, and the nontarget multipliers $\mu/|\mu-\alpha|$ are at most $C=8.2,10.1,19$ in order by the trial gaps. For aligned true mass-unit $\phi$, write $e=\phi-f,\ l=\lambda-\alpha$. As in the fifths proof,
$$
 \xi_0=.51(10^{-6}+C^2\Delta^2/2.97),\quad
 \|e\|_A\le\eta=\sqrt{C^2\Delta^2+4.4\xi_0^2},\quad
 \|e\|\le E=.59\eta,\quad |l|\le d=1.011(10^{-8}+C\Delta^2).
$$
For the first two rows $\pi^2/(\pi^2-3.815)<1.64$ and $(1+k^2)/(1-k^2 w)<1.01$, so the odd completion uses $J_*=1.64(.00024+1.01\eta+.59d\cdot.27)^2$. Since $2H(2.6,.66)<5.6$ and $2H(.25,.09)+.27^2<.62$, the signed transfer from the quarter proof gives
$$
 \begin{aligned}
 |l_u|&\le 10^{-7}+5.6d+2\eta\Delta_u+2.6\eta^2+|\alpha_u|E^2,\\
 l_w&\le 10^{-7}+.62d+2\eta\Delta_w+1.04\eta^2,\\
 -l_w&\le 10^{-7}+.62d+2\eta\Delta_w+J_*+.074 E^2\quad (i=1,2).
 \end{aligned}
$$
The true log errors (hats), in units $10^{-6}$ for the entire table, are bounded by
$$
 \begin{array}{c|ccccc}
 i&d&|l_u|&l_w^*&|\widehat x_i-x_i|&(\widehat z_i-z_i)^*\\\hline
 1&1.08&42&22&15&7.3\\
 2&1.32&61&31&18&9\\
 3&2.48&186&58&50&15.3
 \end{array}
$$
The stars are absolute except for an upper bound in row 3. The last columns add $.46d,.03d$ to the unrounded derivative errors and divide by $2.97,3.41,3.81$. The radial entries keep their strict order, hence after replacing that column the third angular cofactor is positive. The total upward determinant error in the same units is at most
$$
        .0009(15)+.0018(18)+.001(50)+.089(7.3)+.200(9)+.112(15.3)<4.3 .
$$
This gives (1), including the endpoint claim by the level errors.

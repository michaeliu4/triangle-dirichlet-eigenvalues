# Broad arm to seven-fifths: a shear-weighted flux estimate

Regional result with substantive exact-arithmetic assistance. Uses the Duffy broad and three-halves notes, and the separate Jacobi fourth-tone test on the region below. Not a stand-alone result against arbitrary partners.

## 1. Sector and scope

Use the preceding broad coordinates, $A=H-rV+\sigma U$, $A_0=H-rV$, $R=\lambda_2/\lambda_1$, $S=\lambda_3/\lambda_1$ and
$$
 \boxed{\quad .93\le s\le.962,\qquad 0\le w\le1.47,\qquad
 r=s f(w),\quad f=1-.16w+.027w^2,\quad \sigma=r\sqrt{w/3}.\quad}      \tag{1}
$$
The external lower spectral input is exactly
$$
                  \lambda_4> \ell=26.9-24s .                         \tag{2}
$$
Assuming (2), throughout the sector the first three levels are simple,
$$
 \det D_{s,w}(\log R,\log S)<-.006,\qquad
                          R(.962,w)<7/5 .                           \tag{3}
$$
As before the sign is also negative in the radial and broad-to-tall angular coordinates at positive shear. This starts at the outer edge of the broad three-halves result and preserves its full angular extent through the split $w_t=2/3$ in the tall chart.

The first part of triangle_duffy_seven_fifths.py uses degree-24 Bernstein controls in $u=\sqrt{w/3}$ on $[0,.7]$ at the two endpoints in $s$. By convexity it gives
$$
 .765<r\le.962,\qquad \sigma<.555,\qquad
 \rho=\sqrt{r^2+\sigma^2}<.97,\qquad
 \frac{\sigma}{\sqrt{1-r^2}}<.91,\qquad
 A,A_0\ge\int(v_x^2/220+v_y^2/120).
$$
Consequently $\|v\|_{A_0}\le3.34\|v\|_A$, $\|A_0^{-1/2}UA_0^{-1/2}\|<3.67$, $\|A^{-1/2}A_s A^{-1/2}\|<34$ since $\rho/s\le.97/.962$. In the angular formula (5) of the Duffy broad proof use $|s f'/f|<.154$, $|\sigma_s|\le.7$ and $r^2/3<.31$.

## 2. Controlling the divided opposite residual without overcharging at the wall

Use the same trial $u=p+\sigma q$ with opposite components of assigned parities, scalar level $a$ and residual $(A-a)u=P+\sigma Q$, as in the Duffy broad certificate. Its form-dual norm $D$ is now constructed with flux costs 220,120. Although the divided residual $Q$ is large at zero shear, the undivided output there is zero. A single weighted estimate captures this compensation on the whole interval.

For a vector polynomial $F$ with tensor Bernstein controls $F_{ij}$ of bidegree $(m,n)$ in the two normalized coordinates on $[0,1]$, set $y=w/1.47$. By convexity of the squared norm and $y B^n_j(y)=(j+1)B^{n+1}_{j+1}(y)/(n+1)$, we have
$$
 \sup D(\sqrt{w/3}\,F)^2
          \le .49\max_{i,j}\frac{j+1}{n+1}D(F_{ij})^2.              \tag{4}
$$
This applies also to $F=Q_s,Q_w$, not to derivatives of the square root itself. Write $T,T_s,T_w$ for the resulting three upper bounds **after taking square roots**, in that order. In particular $T_s,T_w$ do not denote derivatives of $T$. Use $Q$ also to denote an unweighted bound on $D(Q)$.

The corner-resolving trial modes $y A_i(v)B_j(z)$ of the Duffy proof (here $y$ is the triangle coordinate) have $i\le35$, $j\le25$, $i+j\le40$. Accordingly the scaled residual has bidegree at most $(37,30)$ and the first flux component at most $(38,30)$. The proposal power arrays have bidegree $(9,13)$ in $(s-.946)/.016,(w-.735)/.735$. To reduce roundoff in *proposing* these columns the replay performs two inverse iterations with orthogonalization and three-dimensional Ritz projection. Every accepted bound uses only the resulting rounded dyadics. For $P,Q$ elevate the Bernstein controls to bidegree $(20,52)$ before estimating norms and taking the derivative differences. This uses the same power-to-Bernstein matrix as before with zero padding of higher powers. Derivative factors are degree times $31.25$ and $100/147$, respectively. The integer Ball scale is $2^{195}$.

With the conventions of the earlier notes the strict controls are
$$
\begin{array}{c|ccc}
 &1&2&3\\\hline
 p&(1.01,5.8,.93)&(1.01,11.5,1.56)&(1.01,15.5,1.97)\\
 q&(1.66,22.3,1.63)&(2.62,38.3,2.50)&(2.81,50.3,3.70)\\
 P&(.00010,.012,.0043)&(.00003,.0034,.0013)&(.00012,.014,.0055)\\
 Q&.00066&.00034&.00092\\
 (T,T_s,T_w)&(.000066,.0077,.0034)&(.000035,.0045,.0013)&(.000090,.0107,.0042)\\
 (|a_s|,|a_w|)&(6.1,.14)&(15.8,.29)&(26.4,.43)
\end{array}                                                           \tag{5}
$$
In every row $|g|<10^{-7}$, $|g_s|<.0001$, $|g_w|<.00001$, $n_0<10^{-6}$, with $g=\langle(A-a)u,u\rangle$ and $n_0=|\|u\|^2-1|$. As before write $X_i=(\log a_i)_s,\ Z_i=(\log a_i)_w$. The remaining tests give
$$
\begin{gathered}
 1.87<a_1<2.14,\quad 2.57<a_2<3.19,\quad 3.26<a_3<4.14,\\
 a_2-a_1>.70,\quad a_3-a_2>.69,\quad 16a_3<15\ell,\\
 |X_i|<10,\quad |Z_i|<.15,\quad
 |X_i-X_j|<7,\quad |Z_i-Z_j|<.10,\quad X_1-X_2>1,\\
 (X_2-X_1)(Z_3-Z_1)-(X_3-X_1)(Z_2-Z_1)<-.010,\quad
 7a_1-5a_2>.03\quad(s=.962).
\end{gathered}                                                         \tag{6}
$$

## 3. The two energy regimes

For $\sigma\le b$, put
$$
 \delta(b)=\sqrt{P^2+\min(bQ,.962 T)^2}.
$$
This bounds the dual norm of the residual for either form by the parity orthogonality and (4). Each $\delta(.555)<.00015$, so the windows $a_i\pm.01$ contain spectrum by the previous dual residual argument. They are disjoint and below (2), proving simplicity and index identification. Use nontarget multipliers $C=4.2,5.8,16$ respectively, by (6). As in equation (11) of the Duffy broad note, let
$$
 \xi(b)=.51(n_0+(.74 C\delta(b))^2),\qquad
 E(b)=\sqrt{C^2\delta(b)^2+4.2\,\xi(b)^2},\qquad
 d=1.011(|g|+C\delta(.555)^2).
$$
These control the aligned energy error $\|e\|_A$, with $e=\phi-u$ for the exact normalized mode $\phi$, and $|\lambda-a|$, respectively. Use $E=E(.555)$ and $E_0=E(.08)$.

For $\sigma\le.08$ we have $w<.033$, $s-r<.0051$ and
$$
 .997 A(s,0)\le A_0(r)\le1.135 A(s,0),\qquad
 \|v\|_{A_0}\le1.2\|v\|_A.
$$
The opposite wall parity excludes the corresponding target index because the wall levels are simple and of assigned parity at $s$, and simple down to $r\ge.93-.0051$ by the broad three-halves proof and the present windows. The opposite wall multipliers $\mu/|\mu-\lambda|$ are below 20:
* For row 1 use $\mu>.997\cdot2.56$ and $\lambda<2.15$.
* For row 2 the wall ground level is at most $1.135(a_1+.14\cdot.033+.01)$ while the third is at least $.997(a_3-.43\cdot.033-.01)$. By (6) these are separated from $\lambda_2$ by more than $.37$ and $.64$, respectively.
* For row 3 the second wall level is at most $1.135(a_2+.29\cdot.033+.01)<a_3-.23$ by (6). Upper levels satisfy $\mu>.997\ell$ while $\lambda_3<15\ell/16+.01$, with $\ell\ge3.812$.

Thus at respectively larger and smaller shear, upper bounds for $\|e_{\rm opp}\|_{A_0}/\sigma$ are
$$
 O_1=3.34 E/.08,\qquad
 O_2=20(3.67\cdot1.2 E_0+.74d q+Q).
$$
The second is the preceding note's divided opposite equation. Use $O=\max(O_1,O_2)$ and $\|e_{\rm opp}\|/\sigma\le.74 O$ by the same split, since $\lambda_1>1.86$ and at small shear $\lambda_1(A_0)>.997\cdot1.86$.

## 4. Paired directional transfer

In the preceding scalar identity for $(\lambda-a)'$, (4) gives
$$
 D(\sigma_s Q)\le T,\quad D(\sigma Q_s)\le.962 T_s,\quad
 D((s f'/f)\sigma_s Q)\le.154 T,\quad D(\sigma Q_w)\le.962 T_w .
$$
The remaining singular term from $Q$ uses the undivided bound in (5) and the opposite error $O$. In the singular $U$ contribution pair the large-shear factor $O_1$ with $3.34 E$ and the small-shear $O_2$ with $1.2 E_0$. The absolute derivative errors are therefore bounded by
$$
\begin{aligned}
 B_s&=|g_s|+2d(p_s+.7q+.555q_s)
          +2E(P_s+T+.962T_s)+34E^2+|a_s|(.74 E)^2,\\
 B_w&=|g_w|+2d(p_w+.108q+.555q_w)
          +2E(P_w+.154T+.962T_w)+5.24E^2+|a_w|(.74 E)^2\\
 &\quad+.31\Big[d q(q+.74 O)+OQ+3.67\max(3.34 E O_1,1.2 E_0 O_2)\Big].
\end{aligned}
$$
Here $34\cdot.154<5.24$, $.7\cdot.154<.108$. As before these estimates pass to the wall by reflection. For log derivatives use $(B_s+10d)/h$ and $(B_w+.15d)/h$ with $h=1.86,2.56,3.25$, respectively. Substitution yields the upward bounds
$$
\begin{array}{c|cccccc}
 i&E&d&O_1&O_2&|\Delta X|&|\Delta Z|\\\hline
 1&.000498&.00000017&.021&.056&.000075&.000039\\
 2&.000262&.00000012&.011&.028&.000046&.000011\\
 3&.00237&.00000046&.099&.217&.000165&.000322 .
\end{array}
$$
Consequently the ratio rows have errors bounded by $(.000121,.000050)$ and $(.000240,.000361)$ respectively. The trial determinant in (6) loses at most
$$
 .10(.000121+.000240)+7(.000050+.000361)
       +.000121\cdot.000361+.000050\cdot.000240<.003,
$$
and the edge inequality loses less than $.001$. This proves (3) subject to (2). Run the companion script with Python, NumPy, SciPy, assertions enabled, preferably OPENBLAS_NUM_THREADS=1.

A complementary tall arm is required for any all-partner spectral threshold, as in the preceding spectral-ceiling construction. This note alone assumes neither such an arm nor any comparison at smaller ratios.

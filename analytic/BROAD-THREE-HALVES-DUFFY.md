# Three-halves continuation on the broad side

Regional result with substantive exact-arithmetic assistance. This extends the Duffy broad certificate, using the same corner coordinates and full form-dual norm. No assertion below the resulting first-ratio threshold is needed.

## 1. The annular arm

Retain the definitions and normalization of BROAD-EIGHT-FIFTHS-DUFFY.md. On
$$
 \boxed{\quad .89\le s\le.93,\quad 0\le w\le1.47,\quad
       r=s f(w),\qquad f(w)=1-.16 w+.027 w^2,\quad \sigma=r\sqrt{w/3}\quad} \tag{1}
$$
the first three levels are simple and
$$
 \det D_{s,w}(\log R,\log S)<-.003,\qquad R(.93,w)<3/2 .                \tag{2}
$$
Here $R=\lambda_2/\lambda_1,\ S=\lambda_3/\lambda_1$ and $(.93,w)$ uses $s$ as the first coordinate. The negative sign is also the sign in $(\rho,\psi)$ at open angles. The sector starts at the previous arm's outer edge, with the entire angular interval unchanged.

Use the same Schur test as before, applied to degree-ten Bernstein controls in $u=\sqrt{w/3}\in[0,.7]$ at each endpoint of $s$. The first replay, triangle_duffy_three_halves_schur.py, retains equilateral energies through 324 and proposes the common three-column penalty at $(r,\sigma)=(.86,.29)$. The trigonometric integer envelope is unchanged: the mode sums or differences have absolute indices at most 72 and 42, so each polynomial factor $k^2-3l^2$ in the Gram is below $10^4$ in absolute value. The affine tests, by the same convex hull argument and restriction to the penalty kernel, give
$$
 \lambda_4>\ell:=25-22 s,\qquad
 .732<r\le.93,\quad \sigma<.536,\quad \rho<.937,\quad
 \sigma/\sqrt{1-r^2}<.84,\qquad
 A,A_0\ge \int(v_x^2/120+v_y^2/60).                                 \tag{3}
$$
In particular $\|v\|_{A_0}\le2.5\|v\|_A$, $\|A_0^{-1/2}UA_0^{-1/2}\|\le2.73$, $\|A^{-1/2} A_s A^{-1/2}\|<16.1$, using $\rho/s<.937/.93$ in the last bound. In the earlier angular formula (5) use $|s f'/f|<.149$, $|\sigma_s|\le.7$ and $r^2/3<.289$.

## 2. Whole-arm polynomial bounds

The replay triangle_duffy_three_halves.py uses the preceding Duffy proof's equations (6)–(7) with the two flux costs 120 and 60 instead of 80 and 30. The corrected corner space $yA_i(v)B_j(z)$ has $i\le27,j\le23,i+j\le33$, hence the scaled residual has degrees through $(29,28)$, and the first flux component through $(30,28)$. This enrichment is useful because the divided opposite residual can be much larger than the residual on the wall. Power-array degrees for the slope proposals are $(8,11)$ in $X=(s-.91)/.02$, $Y=(w-.735)/.735$. Both scripts use integer scale $2^{195}$, with the same rules as the Duffy broad script. As before the actual bounds use only the proposed dyadic coefficients and full Bernstein controls, not any interpolated sign, quadrature approximation or assumed eigenvector parity.

Use exactly the symbols in §§3–5 of the Duffy broad proof, with its convention for triples (value, $s$ derivative, $w$ derivative). The strict replay bounds are
$$
\begin{array}{c|ccc}
 &1&2&3\\\hline
 p&(1.01,2.81,.56)&(1.01,5.90,.93)&(1.01,8.41,1.12)\\
 q&(1.31,9.7,.79)&(2.11,16.8,1.2)&(2.16,21.2,1.72)\\
 P&(.00011,.008,.0027)&(.00011,.008,.0027)&(.00030,.024,.010)\\
 Q&(.0004,.030,.011)&(.0004,.030,.011)&(.0013,.10,.040)\\
 |g|&(2\,10^{-7},.0002,.00001)&(2\,10^{-7},.0002,.00001)&(8\,10^{-7},.0008,.00004)\\
 n_0&2\,10^{-7}&2\,10^{-7}&8\,10^{-7}\\
 (|a_s|,|a_w|)&(4.2,.12)&(11.4,.22)&(19.5,.31)
\end{array}                                                          \tag{4}
$$
Further, with $X_i=(\log a_i)_s,\ Z_i=(\log a_i)_w$,
$$
\begin{gathered}
 2.03<a_1<2.26,\quad2.99<a_2<3.56,\quad3.98<a_3<4.76,\\
 a_2-a_1>.96,\qquad a_3-a_2>.94,\qquad 13 a_3<12\ell,\\
 |X_i|<6,\quad |Z_i|<.10,\quad
 |X_i-X_j|<4,\quad |Z_i-Z_j|<.10,\quad X_1-X_2>1,\\
 (X_2-X_1)(Z_3-Z_1)-(X_3-X_1)(Z_2-Z_1)<-.010,\qquad
 3a_1-2a_2>.03\quad(s=.93).
\end{gathered}                                                          \tag{5}
$$

## 3. Transfer to true levels

As before $\delta(b)=(P^2+b^2 Q^2)^{1/2}$ bounds both residual dual norms for $\sigma\le b$. All $\delta(.536)<.00076$. Hence each trial window of radius $.01$ contains spectrum, since $.01^2(1-n_0)/(a_i+.01)>\delta(.536)^2$. The windows are disjoint and below (3), giving simplicity and ordering. Nontarget multipliers $\mu/|\mu-a_i|$ may be taken as $C=3.4,5,13$, respectively, using (5). The bounds from the preceding proof become
$$
 \xi(b)=.51(n_0+(.71 C\delta(b))^2),\quad
 E(b)=\sqrt{C^2\delta(b)^2+4.8\,\xi(b)^2},\quad
 d=1.011(|g|+C\delta(.536)^2).
$$
Thus $E(b)$ controls $\|e\|_A$ for $\sigma\le b$, $d$ bounds $|\lambda-a|$, and $\|e\|\le .71\|e\|_A$.

For $\sigma\le.10$ one has $w<.056$, $s-r<.00834$ and
$$
 .995 A(s,0)\le A_0(r)\le1.12 A(s,0),\qquad \|v\|_{A_0}\le1.18\|v\|_A .
$$
The same wall parity identification holds throughout the needed range: $r\ge.89-.00834>.88$ here, so use the preceding Duffy result up to $.89$ and the new simple windows thereafter. The opposite wall multiplier $\mu/|\mu-\lambda|$ is at most 15. For row 1 use $\mu>.995\cdot2.98$ and $\lambda<2.27$. For row 2 use $\mu<1.12\cdot2.27$ or $\mu>.995\cdot3.97$, with $2.98<\lambda<3.57$. For row 3 the upper levels satisfy $\mu>.995\ell$ while $\lambda<12\ell/13+.01$ and $\ell\ge4.54$. The second wall level is at most $1.12(a_2(s,w)+.22\cdot.056+.01)<a_3(s,w)-.48$ by the same pointwise trial gap. Finally $1/\sqrt{\lambda_1(A_0)}<.71$ at small shear. Thus, putting $E=E(.536)$, use
$$
 O_*=\max\{25E,\ 15(2.73\cdot1.18 E(.10)+.71 d q+Q)\}
$$
for $\|e_{\rm opp}\|_{A_0}/\sigma$, and $.71 O_*$ for $\|e_{\rm opp}\|/\sigma$. The first entry applies at $\sigma\ge.10$ without a resolvent. The second is the divided opposite equation at smaller shear.

For absolute derivative errors, the paired estimates of the preceding proof give
$$
\begin{aligned}
 B_s&= |g_s|+2d(p_s+.7 q+.536 q_s)+2E(P_s+.7 Q+.536 Q_s)
                    +16.1E^2+|a_s|(.71 E)^2,\\
 B_w&= |g_w|+2d(p_w+.105 q+.536 q_w)+2E(P_w+.105 Q+.536 Q_w)
                    +2.4E^2+|a_w|(.71 E)^2\\
 &\quad+.289[d q(q+.71 O_*)+O_* Q+2.73 O_*\cdot 2.5 E].
\end{aligned}
$$
Here $16.1\cdot.149<2.4$ and $.149\cdot.7<.105$. For log derivatives use $(B_s+6d)/h$ and $(B_w+.10d)/h$ with $h=2.02,2.98,3.97$ respectively. Substituting (4) gives upward bounds
$$
 \begin{array}{c|ccccc}
 i&E&d&O_*&|\Delta X|&|\Delta Z|\\\hline
 1&.000820&.00000041&.026&.000131&.000036\\
 2&.00121&.00000050&.035&.000105&.000042\\
 3&.00987&.0000084&.247&.00134&.00148
 \end{array}
$$
The ratio rows have respective error bounds $(.000236,.000078)$ and $(.001471,.001516)$. Thus the determinant in (5) loses less than
$$
 .10(.000236+.001471)+4(.000078+.001516)
        +.000236\cdot.001516+.000078\cdot.001471<.007 .
$$
The edge loses less than $.001$. This proves (2). Run each companion script with Python, NumPy and assertions enabled, preferably OPENBLAS_NUM_THREADS=1.

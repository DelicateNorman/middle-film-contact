# Can the middle film disappear in finite time?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal proposers. Results for review, 19 December 2026 UTC.

## 1. A specific test of a predicted rupture

Three immiscible viscous liquids drain inside a vertical cylindrical tube. The air core has radius $R_1$. The other interfaces have radii $R_2,R_3$, and the wall radius is $a$. We ask about the continuum long-wave system in §§2–3 for the cosine experiment of Traore and Halpern [1, Eq. (5.1), Fig. 14]. Their simulation indicates a loss of the middle layer, with other layers still present. Does the differential equation actually reach contact in finite time?

Take axial period $L=30\pi$, $a=6.25$, and
$$
        R(z,0)=(4.312,4.781,5.25)^t
                          +0.01\cos(2z/15)(1,1,1)^t.
$$
All decimal inputs are exact in this test. Set $H=R_3-R_2$.

**Open problem.** Does there exist a finite $T>0$ and a smooth periodic solution of the system below, on every closed subinterval of $[0,T)$, with these data and
$$
 \begin{aligned}
      &0<R_1<R_2<R_3<a\quad (t<T),\\
      &\inf_{z,\ 0\le t<T}\min(R_1,R_2-R_1,a-R_3)>0,\\
      &\liminf_{t\uparrow T}\min_z H(z,t)=0 ?
 \end{aligned} \tag{1}
$$
The use of a lower limit allows intermittent thinning. No extension beyond $T$ is required. A negative answer can exclude (1) without proving global smoothness after some different breakdown.

The problem concerns this reduced system only. The numerical stopping rule in [1, p. 21] uses a small thickness or core radius threshold of $10^{-4}$ and also allows classification from time histories if integration stops earlier. Crossing any fixed threshold does not imply (1). We have not assumed a particular similarity law or inferred which signs were used in the simulations.

\newpage

# 2. Explicit equations and signs

Write $s_i=R_i^2/2$, $R_4=a$ and define a radial weight $m(r)$ with values $(1/2,2,1)$ on the three intervals $(R_j,R_{j+1})$, respectively. All radii in a radial integral are evaluated at the same $(z,t)$. Define
$$
 \psi_i(r)=(r^2/2-s_i)_+,\qquad
 M_{ij}=\int_{R_1}^a\psi_i(r)\psi_j(r)\,\frac{m(r)}{r}\,dr,
 \qquad (b)_+=\max(b,0).
$$
Let $e_1=(1,0,0)^t$, $c=(25,5/2,5/2)^t$ and set
$$
 d_i=c_i\left(\frac{\partial_z R_i}{R_i^2}+\partial_z^3 R_i\right).
$$
The entire evolution law is
$$
                   s_t=\partial_z Q,\qquad Q=M(e_1-d).           \tag{2}
$$
Here $Q_i$ is the flux of liquid **outside** radius $R_i$, in the axial coordinate of [1, §4.1] after rescaling. This accounts for the sign of (2). In particular $\int s_i\,dz$ are conserved. The two tensions relevant to the middle layer agree, $c_2=c_3$.

The pressure jumps in [1, Eqs. (4.14)–(4.16)] have the successive form
$$
                     p_i-p_{i-1}=-c_i(1/R_i-R_i'')
$$
with constant atmospheric $p_0$ and primes denoting $z$ derivatives. The parameters are $C=0.4$, $\sigma_1=0.1$, $\sigma_2=1$. Thus $p'_j=\sum_{i\le j}d_i$. The plus signs in $d_i$ are part of the definition here.

For a perturbation proportional to $e^{ikz}$ at constant radii, the pressure gradient **increment** at every interface is $i k c_i(1/R_i^2-k^2)$ times its radius perturbation. This differs from the minus in front of the parentheses in (4.40)–(4.41) of v1. We use the nonlinear jumps, not those two linearized displays. The distinction affects even the sign of short-wave growth (§10).

\newpage

# 3. Recovering the fluxes independently

At fixed axial position, take piecewise axial drives $b_j=1-p'_j$ (gravity minus pressure gradient). In each annulus integrate
$$
       (r w_r/m_j)_r=-r b_j
$$
with free shear at $R_1$, continuity of speed $w$ and shear $w_r/m$ at the two liquid interfaces and $w(a)=0$. Then
$$
       w(r)=\int_r^a\frac{m(u)}{u}
                         \int_{R_1}^u v b(v)\,dv\,du .
$$
The inner integral is $\psi_1(u)-\sum_i d_i\psi_i(u)$. Reversing integration in $Q_i=\int_{R_i}^a r w(r)\,dr$ gives (2).

One can check the coefficient table of [1, Appendix B] directly without relying on an intermediate velocity formula. On an annulus with squared endpoints $x,y$ where both factors are active, its contribution to $M_{ij}$ is
$$
 \frac{m}{16}\left[
  y^2-x^2-2(R_i^2+R_j^2)(y-x)
                    +4 R_i^2R_j^2\log\sqrt{y/x}\right].
$$
For the lower triangular matrix $E_{ij}=\mathbf 1_{j\le i}$, $p'=Ed$. The program **verify.py** transcribes the nine coefficients $\mathcal A$ and three gravitational terms $\mathcal G$ in (B4)–(B17) independently and checks exactly
$$
                      \mathcal A E=-M,\qquad \mathcal G=M e_1 .
$$
The three annular logarithms are treated as formal variables. It tests the signs by reversing the second and third pressure increments and by flipping individual entries.

The integral representation exhibits a Gram matrix. For strictly ordered radii the three functions are linearly independent: restrict a vanishing combination first to the innermost interval, then the middle one, then the outermost. Thus $M$ is positive definite. Its entries extend smoothly from the ordered side when $R_3=R_2>0$ by the displayed elementary formula, but the matrix itself loses rank.

\newpage

# 4. The direction losing mobility

Work on the compact region $R_1,R_2-R_1,a-R_3\ge\delta>0$, $H\ge0$. Define
$$
 X=(s_1,(s_2+s_3)/2)^t,\qquad h=s_3-s_2=S H,\qquad
 S=(R_2+R_3)/2.
$$
The middle cross-section per radian is $h$. Write $(X,h)^t$ in block notation for the transformed vector $B s$, with
$$
 B=\begin{pmatrix}1&0&0\\0&1/2&1/2\\0&-1&1\end{pmatrix},\qquad
             B M B^t=\begin{pmatrix}A&h b\\h b^t&h^2 d_0\end{pmatrix}.
$$
Here $A$ is a two-by-two matrix, $b$ a column and $d_0$ scalar. The rescaled matrix
$$
                   N=\begin{pmatrix}A&b\\b^t&d_0\end{pmatrix}
$$
is the Gram matrix of $\psi_1,(\psi_2+\psi_3)/2,(\psi_3-\psi_2)/h$. The last function ranges from zero to $-1$ across the middle layer and is $-1$ outside $R_3$. At contact $R_2=R_3=R$ the functions converge almost everywhere to
$$
            \psi_1,\qquad (r^2-R^2)_+/2,\qquad -\mathbf 1_{r>R}.
$$
Dominated convergence applies, including the weight. These limits remain independent: the first is nonzero between $R_1$ and $R$, and the last two are independent beyond $R$. Thus $N$ is uniformly positive definite by compactness.

All blocks of $N$ are smooth up to contact. Indeed the unscaled entries are analytic by §3. The corresponding numerators vanish to order at least one and two in $h$ by the bounded Gram representation; use the analytic coordinates $(X,h)$ and divide out these powers. In particular both $A^{-1}$ and
$$
                    \kappa=d_0-b^t A^{-1} b
$$
are smooth, and $\kappa$ has a strictly positive minimum. Eliminating the two other fluxes leaves exactly a quadratic factor $h^2\kappa$.

\newpage

# 5. A necessary condition for isolated rupture

**Theorem for review.** Suppose a smooth ordered solution on $[0,T)$, $T<\infty$, has the three positive margins of §4, and starts strictly separated. Write
$$
           K=1+\max_i\|R_i''\|_\infty,\qquad
           J=\|\partial_t X\|_\infty
$$
with norms over the periodic axis at each time. If
$$
                         \int_0^T (K^2+J)\,dt<\infty ,          \tag{3}
$$
then $\inf_{z,t<T}H(z,t)>0$. The same conclusion holds if $J$ in (3) is replaced by $\|R_1''''\|_\infty+\|S''''\|_\infty$. These are two alternative tests. Neither assumes control of $H''''$ at contact.

We give the proof in §§5–9. Denote the first two components of $B Q$ by $F$ and the last by $q_h$. Then $X_t=F'$ and $h_t=q_h'$. Put
$$
 \binom{P}{p}=B^{-t}(d-e_1),\qquad
 P=\binom{d_1-1}{d_2+d_3},\qquad
 p=(d_3-d_2)/2 .
$$
Since $B Q=-(B M B^t)(P,p)^t$, solving the first two equations for $P$ gives
$$
 \begin{aligned}
 q_h&=h b^t A^{-1} F-h^2\kappa p,\\
 p&=\frac54(H'''+D),\qquad
             D=R_3'/R_3^2-R_2'/R_2^2.
 \end{aligned}                                                   \tag{4}
$$
Equivalently without eliminating $P$, $q_h=-h b^t P-h^2 d_0 p$. In either case
$$
             h_t=(h V-h^2 W(H'''+D))',                          \tag{5}
$$
where $(V,W)=(b^t A^{-1}F,5\kappa/4)$ or $(-b^t P,5d_0/4)$ respectively. Both versions have smooth bounded $W$ as a function of the radii. The first gives the interpretation after the other two fluxes are fixed; it need not be equal to the coefficient obtained by holding their driving forces fixed.

\newpage

# 6. Spatial energy and flux control

Constants below may depend on the margins, geometry and parameters. The bounded radii and Taylor's formula on the periodic lift give
$$
     \|R_i'\|_\infty\le C\sqrt K,\quad
     \|h''\|_\infty\le C K,\quad |h'|^2\le C K h .              \tag{6}
$$
For the last inequality evaluate the upper Taylor bound for the nonnegative $h$ at displacement $-h'/\|h''\|_\infty$, with the constant case obvious. In particular $h'$ is small where the layer is thin, relative to the curvature scale.

Define
$$
                   E=\frac12\sum_i c_i\int R_i(R_i')^2\,dz.
$$
We do not assume an exact gradient-flow identity for the truncated curvature. The variational derivative with respect to $s_i$ is
$$
                \mu_i=-c_i\left(R_i''+\frac{(R_i')^2}{2R_i}\right).
$$
Let $B_0=\mu'+d$. Then
$$
 (B_0)_i=c_i\left(\frac{R_i'}{R_i^2}
                -\frac{R_i'R_i''}{R_i}
                +\frac{(R_i')^3}{2R_i^2}\right),\qquad
          \|B_0\|_2^2\le C K^2 E .
$$
Here we used (6) and $R_i\ge\delta$. By periodicity and (2),
$$
 E'_{\rm time}=-\int (\mu')^t Q\,dz
       =-\int(d-e_1)^t M(d-e_1)\,dz
                    +\int(B_0-e_1)^t M(d-e_1)\,dz .
$$
Use matrix Cauchy–Schwarz and boundedness of $M$. Thus
$$
 \frac{dE}{dt}+\frac12\int(d-e_1)^t M(d-e_1)\,dz
                                    \le C(1+K^2 E).
$$
When $K^2$ is time integrable, Gronwall bounds $\sup E$. Also $\int_0^T\|Q\|_2^2\,dt<\infty$, since $M^2\le C M$ as quadratic forms. This does not use a positive lower bound on the smallest eigenvalue of $M$.

\newpage

# 7. Bounding the compression of the middle layer

In the first representation of (5),
$$
                \|V'\|_\infty\le C(J+\sqrt K\|F\|_\infty)
$$
because $F'=X_t$. Write $U=\|F\|_2$. The elementary one-dimensional estimate
$$
                     \|F\|_\infty\le C(U+U^{2/3}J^{1/3})
$$
follows by averaging over a segment of length $\min(L,(U/J)^{2/3})$ and using the derivative bound, with the constant case interpreted separately. By §6, $U\in L^2(0,T)$. Under (3), the three factors $K^{1/2}$, $U^{2/3}$, $J^{1/3}$ have integrability exponents $4,3,3$, respectively. Their product is integrable on a finite interval since $1/4+1/3+1/3<1$. Thus
$$
                       \int_0^T\|V'\|_\infty\,dt<\infty .         \tag{7}
$$

For the second representation put $J_4=\|R_1''''\|_\infty+\|S''''\|_\infty$. By equality of the two liquid-interface coefficients,
$$
 d_2+d_3=\tfrac52(R_2'/R_2^2+R_3'/R_3^2+2S''').
$$
Consequently
$$
 \|P'\|_\infty\le C(K+J_4),\qquad
 \|P\|_\infty\le C(\sqrt K+\sqrt{K J_4}).
$$
For the second estimate apply $\|f'\|_\infty^2\le C\|f\|_\infty\|f''\|_\infty$ to $R_1''$ and $S''$. It follows that
$$
    \|V'\|_\infty\le C(\|P'\|_\infty+\sqrt K\|P\|_\infty)
                      \le C(K^2+J_4).
$$
This proves (7) under the alternative assumption as well. All these estimates concern the continuum fields up to, but not including, the possible time of contact.

\newpage

# 8. Inverse area estimate

For any fixed $p>0$, write $N_p=\int h^{-p}\,dz$. This uses $p$ as an exponent, not the pressure combination of §5. All calculations may first be made strictly before $T$, where the layer has a positive minimum on the time interval of integration. By (5) and periodicity,
$$
 \frac{dN_p}{dt}
     =-(p+1)\int h^{-p} V'\,dz
      +p(p+1)\int h^{-p}h' W(H'''+D)\,dz .
$$
Integrating the third derivative by parts, the contribution inside the second integral from $H'''$ becomes
$$
        -\int h^{-p}
      \left[W h''+W'h'-p W\frac{(h')^2}{h}\right]H''\,dz .
$$
Each term in brackets is bounded in absolute value by $C_p K$, using (6), smoothness of $W$ and $\|W'\|_\infty\le C\sqrt K$. Moreover $\|D\|_\infty\le C\sqrt K$ and $\|H''\|_\infty\le 2K$. We obtain
$$
            \frac{dN_p}{dt}\le C_p(\|V'\|_\infty+K^2)N_p .       \tag{8}
$$
The exponent of the mobility matters: a strictly smaller power in place of $h^2$ would introduce an extra negative power of $h$ in this calculation.

Take $p=4$. By §6, $D_1=1+\|h'\|_2\le C(1+E)^{1/2}$. If $h$ takes its minimum $m_*$ at $z_*$ then
$$
                    h(z_*+l)\le m_*+D_1\sqrt l\qquad(0\le l\le L).
$$
Up to distance $\min(L,(m_*/D_1)^2)$ on one side the value is at most $2m_*$. Thus
$$
                    N_4\ge\frac{\min(L,(m_*/D_1)^2)}{16m_*^4}.
$$
Uniform bounds on $E,N_4$ preclude $m_*\to0$ along any sequence. Since $h=S H$ and $S\le a$, this proves the theorem.

\newpage

# 9. A lower bound on the cost of a power law

Under the positive margins of §4 alone, at each $t<T$ we have
$$
 \log^+\frac{1}{\min_z H(z,t)}
            \le C_0+C_1\int_0^t (K^2+J_4)\,ds .                 \tag{9}
$$
Here $\log^+ x=\max(\log x,0)$. Constants are independent of the smallest gap attained, but can depend on the initial data and margins. Indeed when $m_*<\sqrt L$ the estimate at the end of §8 gives $m_*^{-2}\le16D_1^2 N_4$. For larger $m_*$ a fixed bound suffices. Use §6 to bound $\log(1+E)$, and (8) with the second estimate of §7 to bound $\log N_4$. This gives (9), even if the integral up to $T$ is infinite.

For example, suppose the minimum thickness is at most $C(T-t)^\alpha$ for some $\alpha>0$ along a sequence of times approaching $T$. Then along that sequence
$$
   \int_0^t (K^2+J_4)\,ds\ \ge\
                        c\alpha\log\frac1{T-t}-C'.
$$
If $J_4$ is integrable, this excludes even $K=o((T-t)^{-1/2})$ for that power-law scenario. A finite-time algebraic decay of the minimum with uniformly bounded quadratic curvature and regular common motion is therefore impossible. This conclusion does not assume the shrinking region is symmetric or that its center is stationary.

An independent consequence of the first version of the theorem is that, if both $K$ and the time derivatives of the other areas remain bounded, concentration of higher spatial derivatives of the gap alone cannot cause contact. Neither result rules out a coupled singularity. In particular, bounded neighboring **thicknesses** need not provide any of these derivative estimates. The numerical plots in [1] do not by themselves decide the conditions of the theorem.

\newpage

# 10. The linearized benchmark

At the constant reference radii $\bar R=(4.312,4.781,5.25)^t$, put $J_g=\partial_s(M e_1)$ and evaluate all coefficients there. For integer harmonic $j$, $k=j/15$, the matrix acting on the perturbation of the **areas** is
$$
       L(k)=ik J_g-k^2 M D(k),\qquad
 D(k)_{ii}=\frac{c_i}{\bar R_i}(k^2-1/\bar R_i^2),              \tag{10}
$$
where $D(k)$ is diagonal. This follows by differentiating (2); the conversion of a radius perturbation to area multiplies it by $\bar R_i$. The spatial mean is conserved and negative harmonics have conjugate spectra.

If one instead uses the signs printed in [1, (4.40)–(4.41)], then $D$ in (10) is replaced by $D\operatorname{diag}(1,-1,-1)$. After division by $k^4$ and taking $k\to\infty$, that generator tends to minus a positive-definite matrix times a diagonal matrix of signs $(+,-,-)$ with positive magnitudes. By similarity using the positive square root of $M$ and inertia under congruence, the limit has two positive eigenvalues. Thus this alternate linearization would have unbounded high-frequency growth. We make no inference about numerical implementations from the printed discrepancy.

For (10) the following statements hold:

- At $j=1,2,3$ there are two eigenvalues with positive real part per harmonic, and at $j=4,\ldots,10$ one. All the other eigenvalues at positive harmonics have strictly negative real parts.
- The largest real part occurs at $|j|=2$ and lies strictly between $0.04326504$ and $0.04326506$. All other growth rates are below $0.037$, apart from the conjugate copy.
- The cosine perturbation excites this fastest instability. Even without linearizing the initial-area conversion the coefficient at $j=2$ is precisely $0.005\bar R$: the square of the cosine only adds the mean and fourth harmonic.

This is linear instability of a reference state, not a certificate that the specified nonlinear trajectory reaches contact.

\newpage

# 11. Certifying the mode count

First, **verify.py** checks $M>0.03 I$ by the leading principal minors, and $\|J_g\|_F<5$ by the sum of squared entries. The expressions are evaluated with 144-bit Arb arithmetic. The log derivatives include both moving limits, for example
$$
             \partial_{s_1}\log(R_2/R_1)=-1/R_1^2.
$$

For $k\ge12$, the diagonal entries of $D(k)$ lie between $0.45(k^2-1)$ and $6k^2$. Hence $\|D^{1/2}\|\|D^{-1/2}\|<4$ in Euclidean operator norm. After conjugation by $D^{1/2}$ the dissipative matrix is symmetric, so
$$
       \max\operatorname{Re}\operatorname{spec} L(k)
                \le 20 k-0.03\cdot0.45 k^2(k^2-1)<0 .
$$
The remaining positive harmonics are $1\le j\le179$. Write their characteristic polynomial as
$$
  f(\lambda)=\lambda^3-b\lambda^2+c\lambda-d,\quad
  b=\operatorname{tr}L,\quad c=\tfrac12(b^2-\operatorname{tr}L^2),
                      \quad d=\det L .
$$
For each of three numerical centers $v$ the code checks, with $r=10^{-9}$,
$$
                   r |f'(v)|>|f(v)|+r^2|3v-b|+r^3 .
$$
Comparison with the linear term on the circle proves there is exactly one root inside. The three disks are checked disjoint and separated from the imaginary axis. All 537 checks use interval coefficients. Floating-point eigenvalues followed by a Newton refinement supply centers only.

Finally at $j=2$, with $\lambda$ in the fastest root disk, the first coordinate of
$$
                   (L^2+(\lambda-b)L+(\lambda^2-b\lambda+c)I)\bar R
$$
excludes zero by interval arithmetic on an enclosing square. At the root this expression is $f'(\lambda)$ times the spectral projection applied to $\bar R$, by polynomial division and distinctness of the three roots. This proves excitation as claimed.

\newpage

# 12. Independent radial check

![](layers.png){width=100%}

Left: the reduced coefficient $\kappa$ of §4 along the indicated path of radii. The horizontal axis is logarithmic. Here $h$ is middle area per radian, while the horizontal variable is the radial thickness $H$. Right: modes of the constant reference state; the vertical scale is linear near zero and logarithmic in either tail. These are local calculations, not time histories.

For this check, **audit.py** solves for six integration constants using
$$
           w_i=-m_i b_i r^2/4+u_i\log r+v_i
$$
with the six wall, shear and continuity conditions of §3, for separate unit drives in the pressure-increment basis. It then uses 40-point Gauss–Legendre integration on each annulus. It also differentiates the gravitational drainage by complex steps, checks against centered real differences, and diagonalizes in the radius coordinates. There is no use of the coefficient table or the analytic formula for $M$ in this calculation.

At the reference state, the two derivative estimates in radius coordinates differ by less than $10^{-8}$ entrywise. At harmonic 60 the largest real part is approximately $-5.09$, compared with $+97.15$ using the alternate signs of §10. Along the path on the left the normalized mobility is about $0.01827$ for $H=10^{-5}$. These are floating-point cross-checks. Positivity at contact of the normalized coefficient follows from the limiting functions in §4, not from resolving a subtraction of nearly equal mobilities numerically.

\newpage

# 13. Sources and scope

[1] A. Traore and D. Halpern, [Stability and nonlinear dynamics of three-layer viscous films inside a vertical cylindrical tube](https://arxiv.org/abs/2608.19417v1), 19 August 2026. See pp. 16–19 for pressures and long-wave evolution, pp. 33–34 for coefficients, p. 21 for initial data and numerical classification, §5.2.2 and Figs. 14–15 for middle-layer thinning. The closing discussion on pp. 31–32 explicitly raises asymptotic structure and scaling questions. We take their nonlinear jumps and Appendix B as the definition after the axial rescaling and ask a separate yes/no question about actual contact for the specified data.

[2] B. Hilder and J. Jansen, [Finite-time rupture for the thin-film equation for $0<n<1$](https://arxiv.org/abs/2612.11577v1), 7 December 2026, and [Positivity of solutions to the thin-film equation for $n\ge87/38$](https://arxiv.org/abs/2612.22845v1), 14 December 2026. These analyze the scalar law $u_t+(u^n u''')'=0$. The exponent two in §4 falls between those ranges. Moreover the other fluxes, radial factors and the lower-order terms in §5 cannot be dropped just because the gap is small. See also their discussion of J. King and M. Bowen, [Touchdown-singularity formation and criticality in the thin-film equation](https://doi.org/10.1098/rsta.2023.0375).

[3] G. Bruell and R. Granero-Belinchón, [arXiv:1802.05509v2](https://arxiv.org/abs/1802.05509v2), analyze two-phase thin-film Muskat and Stokes systems. G. Kitavtsev, [arXiv:2407.12477v2](https://arxiv.org/abs/2407.12477v2), treats bilayer stationary profiles with an intermolecular potential. J. D. Shemilt et al., [arXiv:2304.01415v3](https://arxiv.org/abs/2304.01415v3), consider a viscoplastic coating with surfactant. These are not the fixed three-interface evolution here.

The evolution on the full time interval in (1) remains to be decided. See the accompanying log for search limits. OpenAI Codex (gpt-6.3-astra xhigh) assisted literature research, calculations, code and writing. Original text and data: CC BY 4.0. Original code: Apache-2.0.

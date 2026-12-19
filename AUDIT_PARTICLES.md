# Independent audit of the magnetic hovering proof

19 December 2026, UTC. Reviewed the problem, [solution](PROOF.md), C++ sources and [final enclosures](verified/root.log). I find no gap in the equality proof. The end of this note derives a further consequence, the sharp growth exponent of the size of any finite near-optimal base.

## 1. Checks on the argument and implementation

The [audit script](audit_particles.py) performs separate symbolic checks using SymPy and a replay of the scalar bounds using 168-bit Arb, reading the displayed intervals with extra padding. The [log](audit_particles.log) is from the local run. It does not repeat the four integrations or make the integral outputs independent of the C++ enclosure method.

* In the moving meridional frame let $N=q^5K_z$ and $h=q^2$. Then $q^7 L_d=5(u+z)N-hN'$ and $q^9 T_d/v=7(u+z)q^7 L_d-h(q^7 L_d)'$. These give precisely the two polynomials in the implementation. The check reduces the divided differences, the formulas for small $z$ and the separate near-plane expression modulo $q^2-h$. The two tangential Jacobian implementations agree because the Gram determinant in the weighted frame is $w^2$ times the product of the two unweighted determinants. The explicit derivatives of $s$, $d F_d$ and $d L_d$ in §7 have the indicated signs.
* I checked the normalization $J=6puy^2$, the positivity needed by the clipped enclosures, the Gauss error factor $1/5-1/9=4/45$ and the two-direction error addition. The bisection endpoints are dyadic within the depth guard. Integration tolerances and priority scores influence the final partition alone. On the cells touching a possible zero, the angular estimate for $J/|V|$ is sufficient. One minor literal correction in §6 would be to say that the placeholder has width at least $0.99\times10^{33}$. The binary64 value of `1.e33` lies just below $10^{33}$. Even using $2\pi>6$, one such remaining box adds width above $70000$. In the Jacobian pass this violates the magnitude guard of $10^4$, and in the local pass the integrand enclosures have nonnegative lower endpoint. There is no effect on the argument. Both consecutive binary64 bounds for $\pi$ pass an exact rational Machin-series test.
* The preconditioner is nonsingular independently of the contraction test. The replay gives scaled displacements plus row sums below $0.00837$, $0.03618$, $0.01912$. At the two contact parameters $p_c,p_*$ the Taylor remainder for changing the displacement is bounded by $4\pi|\Delta d|^2/(1+\min(d_c,d_*))^2$ from (1). Substitution in the **opposite** supports gives the two bounds in §7. Replaying them after expanding the displayed moment and Jacobian endpoints by $10^{-11}$ gives lower slack above $2.3059\times10^{-8}$ and upper lift below $8.932795696$. The second enclosure is for the upper-bound expression, not a new estimate of its accuracy.
* The local comparison varies $d$ while fixing $a,k$, hence $b$ must change. The averaged displacement derivative is $36k(F-L)/d$ at the moving height. Inequality (7) follows from the tangent to the norm squared inside the square root at the positive multiple $(1+ce)V$. The linear contribution cancels against the varying constraint factor up to
$$
    eG\left(b_e-\frac{bs}{s+e}\right)
    =-Gb e^2\left(\frac{36}{d_e}-\frac1{s+e}\right).
$$
The lower bound on the coefficient being subtracted exceeds $0.22521$, the curvature cost is below $0.089422$, and the twelve residual bounds are below $0.105$. The outside tests have endpoint slack at least $0.00002434$ in the support comparison. These computations require neither a global duality assertion nor an interchange of the two optimizations.
* Replaying all 80 sample lines with extra endpoint error $10^{-9}$ and the second-derivative interpolation losses gives a maximum drop below $21.22150$ outside $[25,40]$ on the checked grid spans, curvature above $0.0009592$ on $[25,40]$ and below $0.0031113$ on $[30,32]$. The sample indices are heights in $10^{-4}$ units for drops and integer heights for curvatures. The grid spans meet exactly.
* Near the plane one has $-aS_r>9.04$. The absolute unweighted transverse component is at most $6+36a+k(1+4/29^3)/29<30$. Together with the radial lower bound $2$ and $|e_r+e_z|\le\sqrt 2 w$, this gives the claimed $32|y|$ estimate. Only the difference of the two fields of the constant half-space is integrated, so no nonabsolute exchange at infinity is needed. The inner and outer errors sum to $1.76\pi<6$.
* At infinity the limiting sign is fixed by $k_*>1$. The integrand for the limiting lift after multiplying by the displacement is $-12u^3/|P|$. The direction error and missing triangle each cost at most the stated multiple of $\int_0^\infty6z/(1+z^2)^2\,dz=3$. Their combined contribution at $t=400000$ is already less than $0.383$, below the magnitude floor $1/2$.
* The directional derivative of $\Phi-D$ is strictly positive on the patch in §5. Away from that neighborhood of the worst displacement one needs only a uniform **upper** bound on the old drops. This allows the unbounded negative tail. Shifting and cutting in that order gives the right moment limits. At heights below $\gamma R$ the omitted drop costs $O((1+t)/R)$, whereas for $t\ge\gamma R$ the retained field is bounded and the retained field at one tends to negative infinity. The two estimates are uniform for fixed $\gamma>0$. The final cone both fills the offset on bounded intervals and dominates the complete far tail. The support stays strictly below the plane.

## 2. Consequence for all near-optimal sequences

Write $\Delta=H-G$ for a strictly stable finite base. Omit stars only on quantities of that finite base, and put $s=G/(2C)$. For sufficiently small $\Delta$, the outside tests force $2.36<s<2.40$. The proof of (6)–(8) yields a quantitative bound
$$
       0.025(s-s_*)^2\le \eta_e\Delta\le\Delta,\qquad e=s-s_* .
$$
Let $d\omega=2\pi\,du\,dv$, $b_*=k_*/d_*$ and $\eta_*=1-2b_*s_*$. Exact subtraction of the stationary support gives
$$
 \int |V_*|(1-M\cdot M_*)\,d\omega
   + b_*\left[sG-B(1)+B(t_*)\right]
  =\eta_*\Delta + b_*G(s-s_*)^2/s .                                    \tag{A}
$$
Every term on the left is nonnegative. This also holds for an azimuthal part in $M$, with the meridional vector $M_*$ understood as a three-vector having zero azimuthal part. For such bases
$$
 \int |V_*|\,|M-M_*|^2\,d\omega=O(\Delta),\qquad
 B(t_*)=O(\Delta),\qquad 0<sG-B(1)=O(\Delta).
$$
Thus $\Delta>0$ for every finite stable base. Along any sequence approaching $H$ the field at one tends to $s_*H$, the lift and curvature converge to their stationary values, and the unique limiting direction profile is $M_*$ in the displayed weighted sense. The lateral stiffness necessarily vanishes in the limit. The unresolved integrals of individual infinite-profile fields do not enter (A).


## 3. A sharp size law

Define the finite-base cost for a tolerated lift deficit $d_0>0$ as the infimum of the cost in question over all strictly stable bases with $G\ge H-d_0$. The following three costs all have order
$$
                    \Theta\!\left(d_0^{-\alpha}\right)
                 \quad\text{as }d_0\downarrow0 :
$$

1. the maximal horizontal radius of the support,
2. its maximal depth below the plane,
3. the cube root of $\int|M|\,d^3y$.

The same order holds for the radius about $e_z$ or the cube root of the support volume. The constants in the upper bounds may be very large. All costs use the normalized units in the question. The exponent is
$$
 \begin{aligned}
 A&=\int_0^1|K|\,du=1+\frac{\operatorname{arsinh}\sqrt3}{2\sqrt3},\\
 J_0&=-\int_0^1 M_\infty\cdot K\,du
   =\int_0^1\frac{4u^3\,du}{\sqrt{1-2u^2+5u^4}}
   =\frac25+\frac{2}{5\sqrt5}\left(\operatorname{arsinh}2+
                                     \operatorname{arsinh}(1/2)\right),\\
 \alpha&=1+J_0/A=1.5392998948455395\ldots .
 \end{aligned}                                                        \tag{B}
$$
For the second integral use $x=u^2$ and complete the square in $1-2x+5x^2$.

### Lower bound

Put $r=|y-e_z|=1/v$. In $r\le 1/\Delta$, the field at one of the actual finite magnetization differs from the truncated field of $M_*$ by $O(1)$. Indeed Cauchy–Schwarz and (A) give the squared error bound
$$
 O(\Delta)\int_{v\ge\Delta}\frac{|K|^2}{v^2|V_*|}\,d\omega=O(1).
$$
For sufficiently small $v$, $|V_*|$ is bounded away from zero by §4. On every remaining compact $v$ interval away from zero, §6 gives integrability of $1/|V_*|$ against $d\omega$, including at the polar boundary. By the direction estimate at infinity and the omitted strip $u<v$, the field contribution of the inner part is therefore
$$
                 -2\pi J_0\log(1/\Delta)+O(1).                          \tag{C}
$$
It must be compensated by the outer part because $B(1)>0$.

Let $L$ be any of the three costs of the base. The field contribution from $1/\Delta<r\le L$ is at most $2\pi A\max(0,\log(L\Delta))$. The absolute contribution from $r>\max(1/\Delta,L)$ is bounded by a universal constant. For the third cost this follows from $2L^{-3}\int |M|=2$. For the horizontal radius, integrate the kernel bound $2/\max(L,z)^3$ in the distance $z=1-y_z$ over $z>0$ and the horizontal disk of area $\pi L^2$. This costs at most $3\pi$. For maximum depth the range of $z$ has length at most $L$, and the integral in each horizontal plane of $2/r^3$ restricted to $r>L$ is at most $4\pi/L$. Combining with (C) proves
$$
              L\ge c\,\Delta^{-1-J_0/A}\ge c\,d_0^{-\alpha}
$$
for a constant $c>0$ and sufficiently small $d_0$.

### Matching finite bases

In the mixture of §5 choose a fixed patch $M'$ and write $M_\epsilon=(1-\epsilon)M_*+\epsilon M'$. There are constants $c_1,c_2>0$ and a fixed bounded open interval $I$ about $t_*$, with closure contained in $(0,\infty)$, such that, writing $\Phi_\epsilon=\Phi(M_\epsilon)$,
$$
 \begin{array}{ll}
   D_{t-1}(M_\epsilon)\le\Phi_\epsilon-c_1\epsilon & (t>0),\\
   D_{t-1}(M_\epsilon)\le\Phi_\epsilon-c_2 & (t\notin I)
 \end{array}                                                         \tag{D}
$$
for all sufficiently small $\epsilon>0$. The derivative proof of (10) gives the first on a neighborhood of $t_*$. Its complement has a fixed gap and the mixture keeps at least half that gap for small $\epsilon$. This yields (D) with a suitable interval.

Choose $R=C_0/\epsilon$ with $C_0$ a sufficiently large **fixed** constant. Truncate $M_\epsilon$ to $r\le R$ and shift it down by $\delta=\epsilon^2$. Add two disjoint sources depending on a parameter $L>2R$.

* On $2R<r<L$ and $y_z\le-1$, take the magnetization aligned with the field kernel at height one, $K/|K|$. Here $u\ge 2v$, so this annulus remains strictly separated from the plane.
* Add the cone of §5 at depths from $2L$ to $2L\exp(\sqrt2\,b_c/\pi)$, with a large fixed positive constant $b_c$. This source has field at one $b_c+O(1/L)$.

The constants can be chosen in the order below. Statements for all $L>2R$ are uniform in that parameter.

First, the total moments $G,C$ differ from those of $M_\epsilon$ by $O(\delta+1/R)$. The new sources and the omitted tail are all at distances at least $R$ from $e_z$, up to the harmless shift. Integrating the derivative bounds proves this estimate independently of their extent. Since $C_*>0$, the same error applies to $\Phi$. For $0<t\le\gamma R$ the full drop differs from
$$
       D_{t+\delta-1}(M_\epsilon)-D_\delta(M_\epsilon)
$$
by at most $C_3(1+t)/R$ for an absolute $C_3$. Indeed, on any radial tail $r\ge R\ge2$ and along the whole height change the source distances remain at least $r-1\ge r/2$. The first derivative bound integrates there to $O(1/R)$. Thus the estimate also applies to our added sources. In particular $D_\delta=O(\delta)$.

Choose $\gamma>0$ small enough compared to the fixed gap $c_2$ in (D), and then $C_0$ sufficiently large compared to $1/c_1$ and the length and location of $I$. On $t+\delta\in I$ the drop error is $O(1/R)$, so for all sufficiently small $\epsilon$ the full base satisfies
$$
  \sup_{0<t\le\gamma R}D_{t-1}<\Phi_\epsilon-\tfrac34 c_1\epsilon,\qquad
  \Phi>\Phi_\epsilon-\tfrac14 c_1\epsilon .
                                                                         \tag{E}
$$
Here and below $\Phi$ and the field without subscript refer to the three finite components together.

For $t\ge\gamma R$, the field of the shifted truncation has magnitude bounded by $8\pi/(3\gamma^3)$ by volume. The annulus contributes at least a fixed negative constant independent of $L,R,t$. To see this, separate the part with $r\le t$, whose absolute field is at most $8\pi/3$ by volume. On $r>t$ (and $t>1$) the field at height one is nonnegative pointwise. The difference from height one costs at most
$$
        \int_{r>t,\ y_z<0} 6(t-1)r^{-4}\,d^3y\le 12\pi .
$$
For $\gamma R\le t\le L$ the cone contributes at least $8b_c/27$. For $t\ge L$ it contributes at least $(8b_c/27)(L/t)^3$, while the combined magnitude of the other sources is at most $(8\pi/3)(L/t)^3$ by volume in the ball of radius $L$. Choose a fixed $b_c$ large enough for both ranges. We now have $B(t)>0$ on $t\ge\gamma R$ independently of $L$.

It remains to choose $L$ so that
$$
                    B(1)=\Phi_\epsilon-\tfrac12c_1\epsilon .             \tag{F}
$$
This will ensure the rest of the all-axis condition and both strict stiffness inequalities by (E). The shifted truncation contributes
$$
            -2\pi(1-\epsilon)J_0\log R+O(1)
            =-2\pi J_0\log R+O(1).
$$
The patch has bounded field and the shift costs $O(\delta)$. The annulus contributes
$$
        2\pi\int_{1/L}^{1/(2R)}\frac1v\int_{2v}^{1}|K(u)|\,du\,dv
           =2\pi A\log(L/(2R))+O(1/R).
$$
Adding the cone, $B(1)$ varies continuously with $L$, starts below the right side of (F) at $L=2R$ for all sufficiently large $R$, and tends to $+\infty$. At any crossing
$$
              L=\Theta(R^{\,1+J_0/A}) .
$$
Thus the resulting support is inside a ball of radius $O(\epsilon^{-\alpha})$, with strictly positive distance from the plane. The lift loss is $O(\epsilon)$ with a fixed implied constant. Taking $\epsilon$ a suitable fixed multiple of $d_0$ proves the upper bounds for all the costs. This construction uses the original absence of volume or size constraints. It does not suggest that the implied constants are suitable for an apparatus.


# One field comparison is sharp for the hovering top

Local computer-assisted proof for [problem proposal #3551](https://github.com/OpenRSI-Foundation/physics-commons/issues/3551), 19 December 2026. Xinglang Zhang and Zhiqing Cui formulated the question and found the candidate stationary point. We use the model, kernels, offset construction and stationary equations in [their fixed note](https://github.com/DelicateNorman/magnetic-hover-height/blob/a700801de7b220e3fba4449890b78c7873313d9a/proof.md), especially §§3–6 and 12. This proof establishes the existence of the candidate, matches a global upper bound, checks all test heights, and approximates it by strictly stable finite bases.

**Theorem.** In the stated adiabatic, prescribed-magnetization model, with no common size bound,
$$
                 \boxed{\quad 8.93279562<H=U_*<8.93279572.\quad}
$$
The equality is exact. The decimal enclosure is supplementary. No assertion about nonlinear spinning-top stability or physical material realizability is needed.

## 1. Moments

The source fills a subset of the open lower half-space. We use dimensionless coordinates, with the observation point at $e_z$. For the proof it is convenient to use auxiliary axisymmetric magnetizations $M$ satisfying $|M|\le1$ without a support restriction. Throughout, $G=-B'(1)$, $C=B''(1)$ and $D_d=B(1)-B(1+d)$ for $d>-1$ denote **integrals of the differentiated or differenced kernels**. These all converge absolutely, including for an auxiliary profile with no separately defined $B(1)$. Write $G(t),C(t)$ for the corresponding lift and curvature at height $t$. Thus $\partial_d D_d=G(1+d)$ and $\partial_d^2D_d=-C(1+d)$.

For a source point $y$ set $v=1/|y-e_z|$, $u=(1-y_z)v$ and $w=\sqrt{1-u^2}$. Use the meridional orthonormal frame $e_r=(y-e_z)v$ and $e_\theta$ with $e_z=-u e_r-w e_\theta$. Write $(X,Y)$ for the vector with components $(X,wY)$ in this frame. The inner product includes the weight $w^2$ on the second coordinate. All integrals without limits in the following use $2\pi\,du\,dv$ on $0<v<u<1$. The field kernel at one is $K/v$, and the lift and curvature have kernels $P,S$, respectively, with
$$
 K=(-2u,1),\qquad P=(3-9u^2,6u),\qquad
 S=v(12u(3-5u^2),9(5u^2-1)).
$$
For $z=dv$, $q^2=1+2uz+z^2$, define
$$
 K_z=q^{-5}\left(uq^2-3(u+z)(1+uz),\ q^2-3z(u+z)\right),\quad
 F_d=\frac{K-K_z}{z},\quad L_d=-\partial_z K_z,\quad T_d=v\partial_z^2 K_z .
$$
Use continuous extension in $F_d$ at zero. Then $D_d,G(1+d),C(1+d)$ have kernels $dF_d,L_d,T_d$. These formulas follow by inserting $y-(1+d)e_z=v^{-1}(e_r-z e_z)$ in the dipole field and using the spherical volume element. In particular $F_d$ is the average of $L_{\theta d}$ over $0\le\theta\le1$.

We record uniform bounds that also justify differentiation. At distance $r$ the norm of the $j$-th axial derivative of the dipole field kernel is at most $(j+2)!/r^{j+3}$. Indeed this derivative is, up to sign, the gradient of the $(j+1)$-st axial derivative of $1/r$. The latter is $m!r^{-m-1}P_m(\cos\theta)$ up to sign for $m=j+1$, by the Legendre generating function. For $P_m$ the Legendre polynomial, the derivative of $m(m+1)P_m(x)^2+(1-x^2)P_m'(x)^2$ is $2xP_m'(x)^2$ by its differential equation. Its maximum is at the endpoints and $|P_m|\le1$. This bounds the squared angular and radial factors of the gradient together by $(m+1)^2$. Integrating over the half-space at height $t$ gives, for $j\ge1$,
$$
             |B^{(j)}(t)|\le\frac{2\pi(j+2)!}{j(j+1)t^j}.              \tag{1}
$$
In particular the lift, curvature and fourth derivative bounds are $6\pi/t,8\pi/t^2,72\pi/t^4$.

## 2. A stationary aligned profile

For parameters $a,k,d>0$ put $b=k/d$,
$$
 V=P-aS-kF_d,\qquad I=\int |V|,\qquad M=V/|V|,\qquad s=\sqrt{ad/(2k)}.
$$
Values on a null set can be chosen arbitrarily. Use $G,C,D_d$ for this $M$ and consider
$$
     f(a,k,d)=\left(C-G/(2s),\ D_d/s-G,\ dG(1+d)\right).                \tag{2}
$$
The parameter $k$ holds the product $bd$ nearly fixed, useful near $v=0$ where two large terms in the direction field almost cancel.

The first certified result is a zero of (2) in the box with center and half-widths
$$
  p_c=(0.380939343,\,1.00600314,\,29.916580),\qquad
  r/16=(10^{-5},\,4\cdot10^{-6},\,0.004)/16.                            \tag{3}
$$
Denote quantities there by a subscript $*$, with $t_*=1+d_*$. We have
$$
 2.3799<s_*<2.3801,\quad
 8.93279562<G_*<8.93279572,\quad D_{d_*}=s_*G_*>21.25.                 \tag{4}
$$
In particular $C_*>0$. The zero gives contact with a **single** test, since $G_*=2s_* C_*$ and $I_*=G_*(1-a_* /(2s_*)-b_*s_*)$. The details of the enclosures are in §7.

## 3. Global upper bound from one test per ratio

The relaxation defining $U(s,d)$ imposes $G=2sC$ and $D_d\le sG$. For any $a$ and any $b\ge0$, integrating against the bounded magnetization gives
$$
                (1-a/(2s)-bs)G\le\int |P-aS-bd F_d|.                  \tag{5}
$$
Every strictly stable base with $B(t)>0$ passes every test at its own $s=G/(2C)$, so $H\le U_*$. To show $U_*\le G_*$ we need only exhibit a suitable test for each $s$. There is no interchange of suprema and infima.

For $s\le0.15$ use $G\le 16\pi s$ by (1). For all $s$ outside $(2.36,2.40)$ the remaining finite tests in [outside.cpp](outside.cpp) give $G<8.93276$. Each row checks an upper integral bound against $8.93276(1-a/(2s)-bs)$ at the endpoints of the specified interval. The latter function is concave, increasing on the final half-line with $b=0$. See [log](verified/outside.log). This leaves only a neighborhood of $s_*$.

For the next calculation omit the stars on the stationary $a,k,d,b,V,M,s,G$. Consider $s'=s+e$ with $|e|\le0.021$, which covers the remaining interval. Use
$$
            d_e=d+36e,\qquad b_e=k/d_e,\qquad V_e=P-aS-kF_{d_e}.
$$
The factor $\eta_e=1-a/(2s')-b_e s'$ is positive. The next bound is crucial because the contact at $e=0$ precludes a fixed nonzero numerical error at all nearby ratios:
$$
  \int |V_e|\le I+\int M\cdot(V_e-V)+0.11 e^2.                          \tag{6}
$$
To prove it, let $Y_r=36k(F_{d_r}-L_{d_r})/d_r$, the derivative of $V_r$ with respect to $r$. Thus $V_e$ is the average of $V+eY_{\theta e}$ on $0\le\theta\le1$. For any $|c|\le4$, the tangent bound for the square root, expanded about $(1+ce)V$, gives
$$
 |V+eY|\le |V|+e M\cdot Y+
       e^2\frac{|Y-cV|^2}{2(1-0.021|c|)|V|}.                            \tag{7}
$$
The free $c$ absorbs part of the component parallel to $V$. In particular it may depend on the position **and** on the derivative parameter. The integral of the last coefficient for $Y=Y_r$ is below $0.11$ with the cell choices of [local.cpp](local.cpp), uniformly for $|r|\le0.021$. The largest of twelve upper bounds is less than $0.105$ in the [log](verified/local.log). Taking the average of (7) and using convexity of the norm proves (6).

For the stationary magnetization held fixed, $D_{d_e}=D_d+O(e^2)$ with the precise one-sided bound
$$
              D_d-D_{d_e}\le648\cdot0.004\,e^2                         \tag{8}
$$
by (2) and the certified upper bound $C(t)<0.004$ for $30\le t\le32$ in §4. All $1+d_e$ lie there. Since $\int M\cdot(V_e-V)=bD_d-b_eD_{d_e}$, substitution in (6), using $a=2bs^2$, yields
$$
 \int |V_e|-G\eta_e\le
 e^2\left(0.11+648\cdot0.004\,b_e
              -G b\left(\frac{36}{d_e}-\frac1{s+e}\right)\right).
$$
Here the last quantity being subtracted exceeds $0.225$, and the curvature contribution is below $0.090$ by (3)–(4). The bracket is negative. Applying (5) proves $U_*\le G_*$, including at exact contact.

## 4. The actual maximum drop

Return to stars. We claim that $D_{t-1}(M_*)$ has a unique maximum on $t>0$ at $t_*=1+d_*$, with a strict uniform gap off every neighborhood of that point.

**Middle of the axis.** [field.cpp](field.cpp) gives the following simultaneous enclosures:
$$
\begin{aligned}
 D_{t-1}&<21.25 &&(0.0001\le t\le25\ \text{or}\ 40\le t\le400000),\\
 C(t)&>0 &&(25\le t\le40),\\
 C(t)&<0.004 &&(30\le t\le32),\\
 D_{-0.9999}&<7 .
\end{aligned}                                                         \tag{9}
$$
For a sample pair $l,r$, the error of linear interpolation is bounded by $(r-l)^2/8$ times the supremum of the absolute second derivative. From (1) the losses for $D$ and $C$ are $\pi(r-l)^2/l^2$ and $9\pi(r-l)^2/l^4$. The [log](verified/field.log) gives the checks after these losses. The second line gives strict concavity of the drop between 25 and 40, and (2) puts its unique stationary point there at $t_*$. In particular (9) also supplies (8).

**Near the plane.** For $0<t\le t_0=10^{-4}$, estimate the difference between $B(t)$ and $B(t_0)$ in the sense of differences of kernels. Subtract the constant magnetization $-e_z$ throughout the half-space. It contributes zero to this difference by integration first in horizontal radius: the axial disk primitive is $r^2/(r^2+p^2)^{3/2}$ at vertical distance $p$, and it vanishes at zero and infinity. The difference integral is absolutely convergent for each such $t$.

On $|y|\le\rho=1/200$ we have $u\ge0.999$, $v\ge0.995$ and $w\le|y|$. The first component of $V$ exceeds 2 there. Indeed $P_r\ge-6$, $-a_* S_r>9$ and $|b_*d_*F_{d_*}|\le4 b_*/v$. The unweighted second coordinate has magnitude below 30 by the displayed kernels ($z=d_*v>29$). Since $-e_z=u e_r+w e_\theta$, normalization gives
$$
                   |M_*+e_z|\le 32 |y|.
$$
The distance of $M_*$ from $e_r$ is at most twice the ratio of the absolute transverse component of $V$ to its radial component. All the intervening observation points are at distance at least $|y|$ from this source. Bound the two fields separately on the inner half-ball by the kernel norm $2/|y|^3$ each. On the exterior use the first derivative bound $6/|y|^4$ and $|M_*+e_z|\le2$. The resulting total error is at most
$$
                   256\pi\rho+24\pi t_0/\rho<6.
$$
This and (9) exclude a competing maximum near the plane.

**High above the base.** In the far part of the source, $v\downarrow0$, the aligned direction tends to
$$
             M_\infty(u)=-P/|P|.
$$
Indeed $V=(1-k_*)P+O(v)$ uniformly. Here $k_*>1.006$ by (3) and $|P|^2=9(1-2u^2+5u^4)\ge36/5$. For a quantitative estimate use $|S|\le24v$ and $|F_{d_*}-P|\le12d_*v$ from the derivative bound on $L$ and its average. Consequently
$$
 |V-(1-k_*)P|\le380v,\qquad |M_*-M_\infty|\le51000v
$$
by $|(1-k_*)P|>0.015$. For a comparison displacement $l>0$, change variables $z=lv$ in $lG(1+l)/(2\pi)$, extending the direction by zero outside $z<lu$. The kernel $-\partial_z K_z$ has norm at most $6/(1+z^2)^2$. Replacing the direction by $M_\infty$ on the entire strip $0<u<1,\,0<z<\infty$ gives
$$
 \int_0^1 M_\infty\cdot K\,du
           =-\int_0^1\frac{12u^3}{|P|}\,du\le-\tfrac12 ,
$$
using $|P|\le6$. The error is at most
$$
 \frac{51001}{l}\int_0^\infty\frac{6z}{(1+z^2)^2}\,dz
            =\frac{153003}{l}
$$
since the omitted $u$-interval has length at most $z/l$. Thus $G(t)<0$ at $t\ge400000$. Together with (9) this proves the claim on the entire axis.

## 5. Strict comparison and passage to a finite base

The aligned profile has equality in its worst comparison and infinite extent. Both defects must be addressed before using it for a lower bound. Write $\Phi(M)=G(M)^2/(2C(M))$. First take a convex combination $M_\epsilon=(1-\epsilon)M_*+\epsilon M'$ with a compactly supported profile for which
$$
                        2s_*G'-2s_*^2 C'-D_{d_*}'>0 .                  \tag{10}
$$
Such a profile is obtained by alignment on a small interior patch where the combined kernel is nonzero and by zero elsewhere. For instance its radial coordinate at the limiting corner $u=v=1$ is positive, since $P_r=-6$, $S_r=-24$ there and $|d_*F_{d_*}|\le4$. The left side of (10) vanishes on $M_*$. It is therefore the derivative at zero of $\Phi(M_\epsilon)-D_{d_*}(M_\epsilon)$. By continuity this derivative stays strictly positive for nearby displacements and small $\epsilon$. Off this neighborhood the uniform gap from §4 persists, since $D_{t-1}(M')$ is bounded on the whole axis and the drops of $M_*$ have a uniform upper bound there. We obtain $G,C>0$ and
$$
                     \sup_{t>0} D_{t-1}(M_\epsilon)<\Phi(M_\epsilon).  \tag{11}
$$

Next shift the entire magnetization down a distance $\delta>0$. The drop becomes $D_{t+\delta-1}(M_\epsilon)-D_\delta(M_\epsilon)$ and the moments converge to their previous values as $\delta\downarrow0$. Hence (11) survives a sufficiently small shift, providing a positive separation from the plane.

Cut the original, unshifted profile to $v\ge 1/R$ and apply this same shift. Its lift and curvature converge by absolute integrability. We check uniform strictness of (11), keeping $\epsilon,\delta$ fixed for now. On $0<t\le\gamma R$ the omitted portion of the shifted drop has magnitude at most $192\pi(1+t)/R$ for $R\ge2$. The displaced distance factor $q$ at $v<1/R$ is at least $1-1/R$ along the entire integration in height, so the lift kernel has magnitude at most $6\cdot2^4$. Choose $\gamma>0$ small compared to the strict margin and then $R$ large.

On $t\ge\gamma R$ the truncated field has uniformly bounded magnitude by the volume bound $2(4\pi R^3/3)/(\gamma R)^3$. Meanwhile the field of the truncated shifted source at height one tends to **negative** infinity. In fact the contribution near $v=0$ is
$$
       2\pi(1-\epsilon)\log R\int_0^1 M_\infty\cdot K\,du+O(1).
$$
The $O(v)$ direction error, the $O(v)$ effect of the shift on $K_z$ and the missing strip $0<u<v$ contribute bounded errors after division by $v$. The coefficient is negative by §4. The drops on the remaining high part of the axis thus tend uniformly to $-\infty$. This proves (11) for a compact source.

Finally apply the offset construction of [the proposers, §3](https://github.com/DelicateNorman/magnetic-hover-height/blob/a700801de7b220e3fba4449890b78c7873313d9a/proof.md). Let $B$ now be the finite field. Since $B(t)\to0$ at infinity, (11) allows a constant
$$
                 -\inf_{t>0}B(t)<b_0<\Phi-B(1),\qquad b_0>0.
$$
Add a disjoint positively magnetized cone segment of disks of radius equal to their depth $y$, from depth $R'$ to $L R'$ with $\pi\log L/\sqrt2=b_0$. Its field is
$$
  2\pi\int_{R'}^{LR'}\frac{y^2\,dy}{(y^2+(t+y)^2)^{3/2}}
        \ \in\ [b_0(1+t/R')^{-3},\,b_0].
$$
It tends to $b_0$ uniformly on bounded intervals and its lift and curvature at one vanish in the limit by (1) with the separation from the sources increased by $R'$. For large $t\ge T$ the added field dominates the absolute field bound $2\,\mathrm{vol}(\mathrm{supp}\,M)/t^3$ of the preceding finite source if $b_0>2\,\mathrm{vol}(\mathrm{supp}\,M)(1/T+1/R')^3$. Choose $T$ first and then $R'$. Thus the total field is strictly positive everywhere and the two strict stiffness conditions hold. Taking these approximations successively with arbitrarily small loss in lift proves $H\ge G_*$. This completes the argument subject to the certified bounds below.

## 6. Interval computation and integrable bounds

From this directory run

```sh
bash verify.sh build
```

The only dependency is a C++20 compiler on an IEEE binary64 platform using round-to-nearest, gradual underflow, and correctly rounded arithmetic and square root. [interval.hpp](interval.hpp) extends each nontrivial endpoint operation to the adjacent representable value outward. Interval products examine all four corners (two for a constant), division uses interval reciprocal, and squares use minimum and maximum absolute values. Decimal data in the tests are ratios of exactly representable integers. The two consecutive binary64 bounds on $\pi$ can for instance be verified by the alternating series in $16\arctan(1/5)-4\arctan(1/239)$ through degree 27 with the next term as error. Contraction is disabled. Ordinary floating point is used to choose subdivisions and candidate coefficients, never to accept an integral without its outward enclosure. The final sum is recomputed over the covering boxes, independently of the priority scores.

The coordinates in [kernels.hpp](kernels.hpp) are
$$
 0\le p,y\le1,\qquad u=1-p^2,\qquad v=u y^3,\qquad
 w^2=p^2(2-p^2),\qquad J=6puy^2
$$
with measure $2\pi J\,dp\,dy$. For the divided difference $F_d$ use
$$
 H=(2u+z)(q^3+q+(q+1)^{-1}),\qquad
 F_d=q^{-5}(3+u^2+2u(z-H),H+u+2z).
$$
Here $q^5-1=zH$. For small $z$ we evaluate $(F_d-P)/z$ without subtracting nearly equal numbers using
$$
 Q=\frac{H-5u}{z}=\frac52+\frac{(2u+z)^2}{q+1}
                  \left(q^2+q+2-\frac1{2(q+1)}\right),\qquad
 \frac{F_d-P}{z}=q^{-5}\left((2u(1-Q),Q+2)-H P\right).
$$
The remaining shifted kernels are direct derivatives in §1. The comparison near $t=0$ can also use $q^2=(1+z)^2-2zp^2$. No square-root derivatives of $w$ enter the dot products.

**Integrability at a possible zero.** For the aligned profile use the direct bound $|M\cdot A|\le|A|$. For the Jacobian in §7 and the residual cost in (7) one needs $J/|V|$. On boxes without a positive direct lower bound on $|V|$ the check uses
$$
       J/|V|\le 6uy^2/(\sqrt{2-p^2}\,|V_\theta|),                      \tag{12}
$$
where $V_\theta$ denotes the **unweighted** second coordinate. The final covering over the entire root parameter box always separates one of the two denominators from zero. To enforce this, any still unresolved box is assigned a placeholder with width at least $0.99\times10^{33}$ before area weighting. Even the smallest allowed box has area $2^{-96}$ and would alone contribute width exceeding $70000$ after integration, failing the checks. Thus $|V|>0$ in the open square and (12) or the direct bound supplies an integrable majorant over the full parameter box. This justifies the differentiations in (2) by dominated convergence. In the outside tests of (5), only the norm is needed and no separation is required.

**Quadrature.** [quadrature.hpp](quadrature.hpp) bisects dyadic rectangles. The simple range enclosure always applies, including to the possibly nonsmooth norm in (5). Where derivatives are available, intersect it with the tensor two-node Gauss enclosure. For a half-width $h$ the univariate normalized average differs from the mean at the two offsets $\pm h/\sqrt3$ by a value in
$$
                  (4h^4/45)\ \mathrm{range}(f^{(4)}/4!).
$$
Indeed cubic Hermite interpolation at the two nodes integrates to their mean. Its error is the fourth Taylor coefficient at an intermediate point times $(x^2-h^2/3)^2$ in centered coordinates. For the product rule add the two error intervals, each computed over the entire rectangle, since the intervening average and quadrature are positive and normalized. Ordinary truncated series of degree four with interval constant term and variable coefficient one enclose these derivatives by addition, convolution and coefficient comparison in $AB=1$ or $B^2=A$. Use just the direct enclosure when the norm in the denominator may vanish. The check of (7) uses direct intervals everywhere. Its smaller of two upper bounds corresponds to using either $c=0$ or the clipped midpoint estimate of the coefficient parallel to $V$. Both are admissible choices.

[central.cpp](central.cpp) encloses the support integral and center moments. [axis.cpp](axis.cpp) computes $D_{t-1}$ or $t^2 C(t)$ for (9). The field log displays the drop grid in units of $10^{-4}$ in **height** $t$ and the curvature grid at integer heights. All axis and local tests include the whole parameter box (3), while the Jacobian uses the larger box with radii $r$.

## 7. Certified existence and lift

In [root.cpp](root.cpp), let $p=(a,k,d)$ denote the parameter vector. Its use here is separate from the integration coordinate in §6. Let $X$ be the box with center $p_c$ and half-widths $r$, and $R=\operatorname{diag}(r)$. For the derivative of the alignment define
$$
 \tau(A)=w(V_r A_\theta-V_\theta A_r)/|V| .
$$
Then $(\partial_j M)\cdot A=\tau(\partial_j V)\tau(A)/|V|$, since only the tangential component remains. We have
$$
  (\partial_1 V,\partial_2 V,\partial_3 V)=\left(-S,\ -F_d,\ k(F_d-L_d)/d\right)
$$
in coordinate order. Write $\ell_j$ for the corresponding component of $(1/(2a),-1/(2k),1/(2d))$. Each Jacobian column is the integral of
$$
  \frac{\tau(\partial_j V)}{|V|}
  \begin{pmatrix}\tau(S-P/(2s))\\ \tau(dF_d/s-P)\\ \tau(d L_d)\end{pmatrix}
  +\ell_j\begin{pmatrix}M\cdot P/(2s)\\ -M\cdot d F_d/s\\0\end{pmatrix}
  +\mathbf 1_{j=3}
    \begin{pmatrix}0\\M\cdot L_d/s\\M\cdot(L_d-dT_d)\end{pmatrix}.
$$
The implementation also uses $|\tau(A)|\le|A|$ at the axis. For
$$
 W=\begin{pmatrix}
 -.0247245&-.0092809&.0033772\\
 .0003615&.0036738&-.0220421\\
 -1.78277&-12.19261&4.04495
 \end{pmatrix},
$$
the [enclosures](verified/root.log) give for each row $i$
$$
 |(R^{-1}W f(p_c))_i|+
  \sum_j\sup_X |(R^{-1}(I_3-W f'(p))R)_{ij}|<1/16 .
$$
The three computed row bounds are below $0.009,0.037,0.020$ respectively. Hence $p\mapsto p-Wf(p)$ is a contraction in the scaled maximum norm taking $X$ into the smaller box (3). Also $W f'(p_c)$ is invertible by the norm bound. Thus the fixed point gives a zero of (2).

To enclose its lift sharply without losing precision to first-order dependency, put $b_c=k_c/d_c$, $s_c=\sqrt{a_c/(2b_c)}$, $\eta_c=1-a_c/(2s_c)-b_c s_c$ and $\Delta d=d_*-d_c$ with analogous conventions for other variables. Define
$$
 E=4\pi(\Delta d)^2/(1+\min(d_c,d_*))^2 .
$$
This is a Taylor error for a change of displacement by (1), bounded in the check using the lower endpoint of the displacement box. The subscript $c$ on moments means evaluation with the center magnetization at its own displacement. Testing $I_*$ against this center magnetization and subtracting $g(1-a_* /(2s_*)-b_*s_*)$ gives the lower bound
$$
 I_c-g\eta_c+\Delta a\left(g/(2s_c)-C_c\right)
     +\Delta b(gs_c-D_c)
     -g b_* \frac{(s_*-s_c)^2}{s_c}
     -b_*\big(\Delta d\,G_c(1+d_c)+E\big).
$$
Here $D_c=D_{d_c}(M_c)$. The calculation uses $a_* /(2s_c)+b_* s_c-2b_*s_*=b_*(s_*-s_c)^2/s_c$. At $g=8.93279562$ the lower bound is strictly positive. Conversely testing $I_c$ against $M_*$ and using its vanishing displaced lift gives
$$
            G_*\le\frac{I_c+b_c E}{\eta_c-b_c(s_*-s_c)^2/s_*}
                         <8.93279572 .
$$
Both denominators used for contact are positive directly on (3). This verifies (4) and finishes the proof.

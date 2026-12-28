# Can a longer magnetic period help a striped shear dynamo?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

Equal contributions. Research note for review, 28 December 2026.

## Abstract

A prescribed sinusoidal shear transports magnetic field through stationary oblique stripes of scalar magnetic diffusivity. As the mean diffusivity falls, the stripe spacing shrinks like its square root. Must a computation allowing arbitrary magnetic periods along the flow give the same limiting growth rate as a computation on just one stripe period?

We give two partial results for review. For every fixed contrast $0<h<1$, both limiting growth rates exist and reduce to spectral problems on infinite cylinders at the two zeros of the flow. As $h$ decreases to zero, both rates equal
$$
 \left(\frac{\pi^2}{432}+o(1)\right)h^4.
$$
Thus an order-one-in-stripe-count dynamo is possible in this joint limit, even with very weak contrast and a shear whose ideal stretching is only linear in time. This is not a fast dynamo for a fixed material profile. The result compares leading terms, not the actual rates at fixed contrast.

A key point is that a small residual alone would not prove growth. We use compactness and resolvent contours for the passage back to finite periods, and a zero of an analytic operator pencil for the weak-contrast lower bound.

## 1. Model and question

Use the $2\pi$-periodic three-torus and dimensionless variables. Let $N$ be a positive integer. Take constant magnetic permeability. The imposed velocity and magnetic diffusivity are
$$
 u=(\sin y,0,0),\qquad
 \eta=N^{-2}[1+h\cos N(x+y)].
 \tag{1}
$$
The scalar pattern is prescribed in the laboratory frame, not transported as a passive scalar. Neglect Lorentz feedback and displacement current. We use the usual induction equation
$$
 \partial_t B=\nabla\times(u\times B)-\nabla\times(\eta\nabla\times B),
 \qquad \nabla\cdot B=0 .
 \tag{2}
$$
There are no walls or imposed flux. Work on mean-zero fields. A growing normal mode automatically has zero mean by integration. Complex modes are allowed; real fields are obtained by taking real and imaginary parts.

Write $s_N(h)$ for the supremum of zero and the real parts of all normal-mode exponents. Write $s_N^0(h)$ for the same quantity when $B$ must be invariant under $x\mapsto x+2\pi/N$. There is **no** additional period constraint on $y,z$. We use growth of field amplitude, not its square. On the finite torus these positive rates are spectral, with compact resolvent by ellipticity. This definition does not count transient gain.

**Question.** Is it true that
$$
 \lim_{N\to\infty}s_N(h)=\lim_{N\to\infty}s_N^0(h)
 \qquad\text{for every }0<h<1?
 \tag{3}
$$
A strict advantage at even one fixed contrast answers no. The order of limits matters throughout this note.

### Results for review

* **Layer limit.** For each fixed contrast, the limits $S(h),S_0(h)$ in (3) are given by (7) below. In particular the question can also be posed with limsups.
* **Weak contrast.**
$$
 \lim_{h\downarrow0}h^{-4}S_0(h)
 =\lim_{h\downarrow0}h^{-4}S(h)
 =\frac{\pi^2}{432}.
 \tag{4}
$$

We first prove the layer limit, then derive the small-contrast law. The latter needs uniform estimates even on fields whose phase changes only very slightly from one cell to the next. Sections at the end give numerical checks and the literature context.

## 2. The two limiting cylinders

Rescale lengths by putting $(X,Y,Z)=N(x,y,z)$, with no time rescaling. Put
$$
 C=\cos(X+Y),\quad a=1+h C,\quad V=N\sin(Y/N),\quad G=V'.
$$
In $Z$ take a Fourier mode with frequency $q=k/N$. In $X$ separate residue classes modulo $N$ of the original Fourier index. Each class is represented on a $2\pi$ cell by
$$
 D=\partial_X+i\alpha,\quad -1/2\le\alpha\le 1/2,\quad
 N\alpha\in\mathbb Z .
$$
This means factoring out $e^{i\alpha X}$ and using periodic amplitudes. The endpoints represent the same class. The one-period restriction is exactly $\alpha=0$. Write $\partial=\partial_Y$, $\nabla_2=(D,\partial)$ and $\Delta_q=D^2+\partial^2-q^2$.

For horizontal magnetic components $b=(u_1,v_1)$ define
$$
 d_b=D u_1+\partial v_1,\qquad w_b=D v_1-\partial u_1.
$$
The closed horizontal operator is
$$
 \begin{aligned}
 L b&=-V D b+ G(v_1,0)+a\Delta_q b+
 h(-C_Y w_b,C_X w_b)\\
 &=-V D b+G(v_1,0)+a\nabla_2 d_b+
 (-\partial(a w_b),D(a w_b))-q^2 a b .
 \end{aligned}
 \tag{5}
$$
Subscripts on $C$ denote ordinary derivatives. In particular $C_X=C_Y$. The first line follows by expanding (2) on solenoidal fields. In the second, the gradient of the horizontal divergence is **multiplied** by $a$.

If $q\ne0$, a horizontal eigenfield gives the full field by adjoining $-d_b/(iq)$. Indeed the right side of (2) has zero divergence, so its last component is forced by the horizontal ones. If $q=0$, a growing full eigenfield still has to give a nonzero horizontal one: with zero horizontal field the last component satisfies scalar advection and divergence-form diffusion. For the converse we need only approximate $q=0$ by nonzero $q$. This avoids imposing an extra solenoidal constraint at $q=0$ in the limiting problem.

On $\mathbb T_{2\pi}\times\mathbb R$ use (5) with
$$
 V=gY,\qquad G=g,\qquad g\in\{-1,1\}
 \tag{6}
$$
and arbitrary real $q,\alpha$ in their respective ranges ($q\in\mathbb R$). Take $H^1$ eigenfields with the equation understood in distributions. Let $s(g,\alpha,q;h)$ be the supremum of zero and the real parts of these eigenvalues. We claim
$$
 \begin{aligned}
 S(h)&=\sup_{g,\alpha,q}s(g,\alpha,q;h),\\
 S_0(h)&=\sup_{g,q}s(g,0,q;h).
 \end{aligned}
 \tag{7}
$$
Near $Y=0$ we get $g=1$. Near $Y=\pi N$ we get $g=-1$ after translating $Y$ and shifting the origin of $X$ to restore the same coefficient $C$.

## 3. Where positive eigenvalues can live

Here $h$ is fixed. Constants may depend on $1-h$. Use the $X$ average in cell integrals. Norms without specification are $L^2$; the negative norm is dual to $H^1$ using the ordinary periodic derivative in $X$. The latter and $D$ give uniformly equivalent inhomogeneous norms.

We record some compactness details because growth of the finite system cannot be inferred from the limiting differential expression alone. Consider normalized approximate null vectors
$$
 \|b\|=1,\quad
 (\lambda-L)b=f,\quad\|f\|_{H^{-1}}\to0,
 \qquad \gamma=\Re\lambda\ge c_*>0.
 \tag{8}
$$
Allow the finite domains to expand, or take the line. The same estimates below hold for the formal adjoint with conjugated spectral parameter. Write $\omega=\Im\lambda$.

In divergence form the diffusion in (5) is scalar
$\nabla_2\cdot(a\nabla_2)-q^2 a$ componentwise, plus a first-order operator. Its latter coefficients are bounded and contain only $X$ harmonics $\pm1$; specifically the extra term is
$$
 -h\left(C_X D(u_1+v_1),\ C_X\partial(u_1+v_1)\right).
 \tag{9}
$$
Real energy gives uniform bounds on $\gamma,|q|,\|b\|_{H^1}$, by absorbing the first-order term. Advection drops out. On the line, testing first with cutoffs equal to one on $[-R,R]$ and zero outside $[-2R,2R]$ justifies real parts without a moment hypothesis: the drift is purely imaginary in this pairing for each cutoff. It follows that
$$
 \|(i\omega+VD)b\|_{H^{-1}}\le C_1.
 \tag{10}
$$
For the adjoint the sign of the entire skew expression is reversed.

### Frequency separation

Write $b_m(Y)$ for the $m$-th periodic Fourier coefficient. For each fixed $m$, the detuning $r_m=\omega+(m+\alpha)V$ has uniformly bounded derivative. Equation (10) bounds $r_m b_m$ in $H^{-1}(Y)$. Test against $b_m$ times a smooth function of $r_m$ which vanishes for $|r_m|\le R$, equals $\operatorname{sgn} r_m$ for $|r_m|\ge 2R$ and has the sign of $r_m$ in between. Its derivative as a function of $r_m$ is $O(1/R)$. The test is bounded in $H^1$ for $R\ge1$, so
$$
 \int_{|r_m|\ge 2R}|b_m|^2\le C_m/R .
 \tag{11}
$$
Truncate in $Y$ first if needed. The sum of squared $L^2$ norms for $|m|>M$ is uniformly $O(M^{-2})$.

We say a sequence escapes if the mass on every fixed bounded interval about each zero of $V$ tends to zero. In that case the mass where $|V|\le R$ vanishes for every fixed $R$: on the long circles $|V|$ is at least $2/\pi$ times distance to its nearest zero. If $|\omega|\to\infty$, escape follows already from (11) and Fourier truncation.

Under escape, the pairing of (9) with $b$ times **any fixed diagonal matrix** tends to zero. To see this, keep finitely many modes first. For an adjacent pair $m,n$ cut the integral with a smooth multiplier equal to one for $|r_m|\le2R$ and zero for $|r_m|\ge3R$, with derivative $O_m(1/R)$ in $Y$. Label $m$ the undifferentiated factor. Off the cutoff its norm is $O_m(R^{-1/2})$. On the cutoff integrate any derivative off the other factor. That factor now has small norm there: if $|V|>5R$ then $|r_n|\ge2R$, and the remainder has vanishing mass. Derivatives on $C_X$ are harmless. The discarded Fourier tail is uniformly small since the undifferentiated index must be large when either index is large, and the differentiated factors are bounded in squared sum. This proves the assertion by taking limits in the order sequence, $R$, $M$. The same argument applies to adjoint pairings.

Now take the real energy with weights $1,L_0^2$ on the two components, where $1/(2L_0)<c_*$. The scalar divergence-form part is dissipative in this norm. Stretching contributes at most $1/(2L_0)$ times the weighted squared norm. For the adjoint use the reversed weights. The preceding vanishing contradicts (8). Thus no normalized sequence as in (8) can escape, and imaginary parts are bounded.

### Fredholm property on the line

For fixed parameters take as domain
$$
 \mathcal D=\{b\in H^1:\ YD b\in H^{-1}\}
$$
with graph norm, and target $H^{-1}$. This is a Hilbert domain; smooth functions compactly supported in $Y$ are dense by cutoff in $Y$ (commuting with $YD$), then smoothing on compact sets. The spectral pencil is analytic on this domain. For each $\Re\lambda>0$ one has
$$
 \|b\|_{\mathcal D}\le C\left(
 \|(\lambda-L)b\|_{H^{-1}}+\|b\|_{L^2(|Y|\le R)}\right)
 \tag{12}
$$
for some finite $R,C$. Otherwise take graph norm one with both right-hand terms tending to zero as $R$ increases. Real energy and then the equation ensure the full $L^2$ norm stays bounded below; normalization would give escape.

The local term is compact by Rellich. This gives finite kernel and closed range (apply (12) on a complement of the kernel). An annihilator of the range belongs to $H^1$, solves the formal adjoint equation, and hence belongs to the graph space as well. The adjoint estimate proves finite codimension. For sufficiently large positive real $\lambda$, both kernels vanish by energy, so index zero holds throughout the connected right half-plane. The analytic Fredholm theorem now gives isolated spectral points there. This also explains why the definition by weak eigenfields suffices.

## 4. Proof of the layer limit

Given any subsequence with a rate bounded below by a positive constant, take horizontal eigenfields in the corresponding sectors, normalized on a single $X$ cell and the full $Y$ circle. By Section 3 pass to convergent subsequences of $q,\alpha,\lambda$. After centering at one of the two zeros there is nonzero local $L^2$ mass. Local compactness and weak convergence in $H^1$ give a nonzero line solution in (6). Coefficients converge on compact sets, and the limit has finite global $H^1$ norm by exhaustion. This proves the upper bounds in (7).

Conversely fix any line eigenvalue with positive real part. Approximate the parameters by allowed residues and **nonzero** vertical frequencies on every sufficiently large torus. For the restricted problem take $\alpha=0$ throughout. Surround the eigenvalue by an arbitrarily small circle in the right half-plane avoiding the two limiting spectra at these parameters. On this contour the long-circle inverses from $H^{-1}$ to $H^1$ exist eventually and are uniformly bounded. Indeed the finite operators are Fredholm of index zero by ellipticity on a compact domain, or by the coercive large shift and compact lower order perturbations. Failure of the bound would produce (8) by real energy. Taking a limit as in the previous paragraph would give an excluded line eigenvalue on the contour.

Cut off the chosen eigenfunction on the line. The commutator error tends to zero in $H^{-1}$ since the transport commutes with these cutoffs. At any fixed cutoff radius transplant to a long circle, using the matching center; the additional error goes to zero by local convergence. Consequently, by diagonal choice we have unit $L^2$ approximate vectors at the center of the spectral contour with error tending to zero in $H^{-1}$. If an infinite subsequence had no eigenvalue inside, the analytic inverse would satisfy the same uniform bound inside by the maximum principle applied to scalar pairings. This contradicts the approximate vectors. Thus for all sufficiently large $N$ there is a genuine eigenvalue within the contour, and (5) gives the full magnetic mode. Taking the supremum proves (7).

### A scale check

If instead the mean diffusivity is $\epsilon$ and the stripe frequency is $N$, the bound
$$
 (\Re\lambda)_+\le \frac1{2L_0}
       +C\,\frac{\epsilon h^2 N^2 L_0^2}{1-h},\qquad L_0\ge1
 \tag{13}
$$
holds for growing modes in the original variables. Use the weighted real energy above without discarding (9): the first-order term costs at most a constant times $\epsilon h N L_0$ times the weighted field and gradient norms, then use Young's inequality. Thus if $N\sqrt\epsilon\to0$ at fixed contrast there is no growth rate bounded away from zero. In (1) the product is one.

## 5. Scales and scalar resolvents for weak contrast

We now work on a limiting cylinder. Set $p_m=m+\alpha$, $\lambda=\gamma+i\omega$, and assume $\gamma>0$. A bar over a pairing argument below denotes complex conjugation; pairings are linear in the input. The scalar diagonal resolvents without modulation are
$$
 T_m=\gamma+p_m^2+q^2-\partial^2+i(\omega+gp_mY).
 \tag{14}
$$
Use $P$ for the cell mean of the periodic amplitude, $Q=1-P$, and write
$$
 b=(u,v)+b_\perp,\qquad (u,v)=Pb,\quad b_\perp=Qb .
$$
In this part $u$ denotes the mean first magnetic component, not the velocity.

On nonzero $m$ let $R$ denote the inverse of
$$
 Q\left(\lambda+gY D-\nabla_2\cdot(a\nabla_2)+q^2 a\right)Q
$$
on the high subspace, and $R_0$ its value at $h=0$. Below $q,\gamma$ are bounded and $h$ is sufficiently small. All constants are uniform in $\omega,\alpha,g$. Then
$$
 \|R\|_{H^{-1}\to H^1}+\|R\|_{L^2\to H^2}\le C_2
 \tag{15}
$$
and likewise for adjoints. Here and below estimates for transport inverses use the natural graph domain as in Section 3.

For the first estimate use $\lvert p_m\rvert\ge1/2$, real coercivity, and duality. In detail, real coercivity bounds the $H^1$ norm by the negative norm of the image; the equation then controls the drift in $H^{-1}$, giving closed range, and the adjoint kernel vanishes. For the second estimate first take $h=0$ and square the norm of (14). The cross term between $-\partial^2$ and imaginary multiplication has absolute value at most $2|p_m|\|f_m'\|\|f_m\|$ on input $f_m$. The first estimate bounds the sum of these errors by a constant times the squared norm of the data. The remaining positive terms control $H^2$ uniformly. Apply first on compact cutoffs of solutions, using local regularity and the vanishing commutator error in $L^2$. A Neumann series for the bounded perturbation $O(h):H^2\to L^2$ proves the result for $R$. In particular $R$ also acts boundedly $H^{-2}\to L^2$ by duality. In this last interpretation uniqueness for distributional $L^2$ solutions follows by duality since compactly supported smooth tests are a core for the adjoint in the $L^2$ graph norm: (15) gives $H^2$, and cutoff then smoothing gives the approximation.

The high block $Q(\lambda-L)Q$ also has a uniformly bounded inverse $H^{-1}\to H^1$. At $h=0$ use the triangular coupling with constant $g$ and the diagonal inverses twice. Then perturb by $O(h):H^1\to H^{-1}$. These estimates are analytic in $\lambda$ locally for $\gamma>0$.

### Scaling the mean operator

Put
$$
 \rho=(\gamma+\alpha^2+q^2+|\alpha|^{2/3})^{1/2},
 \qquad s=\rho Y .
$$
Then $T_0/\rho^2$ becomes
$$
 A=-\partial_s^2+A_0+i(\Omega+B s),\quad
 A_0=\frac{\gamma+\alpha^2+q^2}{\rho^2},\
 \Omega=\frac{\omega}{\rho^2},\
 B=\frac{g\alpha}{\rho^3}.
 \tag{16}
$$
Here $A_0+|B|^{2/3}=1$. Uniformly,
$\|A^{-1}\|_{H^{-1}\to H^1}\le C_3$.
If $A_0\ge1/2$ use coercivity. Otherwise translate away $\Omega$. A contradicting unit $H^1$ sequence with images going to zero in $H^{-1}$ has derivatives going to zero by real energy. Its $L^2$ norm is tight by the sign test of (11), since $|B|$ is bounded below. Local compactness would then give a nonzero constant in $L^2(\mathbb R)$. Closed range and the adjoint argument give existence.

## 6. The response to a single stripe

For $F\in H^1(\mathbb R_s)$ write $F_\rho(Y)=F(\rho Y)$. In what follows $\rho\to0$. For $M=C$ or $C_X$ there is a useful improvement over the naive $L^2$ size $O(\rho^{-1/2})$:
$$
 \|R(M F_\rho)\|_{H^2}+\|R^*(M F_\rho)\|_{H^2}
 \le C_4\|F\|_{H^1}.
 \tag{17}
$$
We detail this estimate to cover unbounded imaginary spectral parameters.

For $m=\pm1$, put $\mu_m=\gamma+p_m^2+q^2$ and $b_m=gp_m$ in this section only. The response to the bare tone $e^{imY}$ under $T_m^{-1}$ is
$$
 \begin{aligned}
 Z_m(Y)&=e^{imY}\int_0^\infty
       E_m(t)e^{-it(\omega+b_m Y)}\,dt,\\
 E_m(t)&=\exp\left(-\mu_m t-\int_0^t(m-b_m r)^2\,dr\right).
 \end{aligned}
 \tag{18}
$$
Indeed apply $T_m$ and integrate a negative time derivative. By Plancherel in $Y$, with $|b_m|\ge1/2$, the $H^2$ norms are uniformly bounded: two derivatives insert powers of $m-b_m t$ against an exponentially decaying integrand. The adjoint has the reversed imaginary term, with the corresponding change of sign in the transported frequency. This proves the same bounds for its tones.

For smooth compactly supported $F$, replace the response to the modulated tone by $Z_m F_\rho$. The error on applying $T_m$ is
$-2 Z_m' F_\rho'-Z_m F_\rho''$, bounded in $H^{-1}$ by $O(\sqrt\rho)\|F\|_{H^1}$ after writing the second term in divergence form. We used $\|F_\rho'\|_2=\sqrt\rho\|F'\|_2$, the one-dimensional Sobolev bound, and uniform bounds on $Z_m,Z_m'$. Thus the inverse differs from the product by this order in $H^1$.

For an $H^2$ estimate split $F_\rho$ by its $Y$ Fourier frequencies at 1. The high part has $L^2$ norm at most $\sqrt\rho\|F'\|_2$; apply (15). For the low part the first and second derivatives have the same $L^2$ bound, and the supremum norm is bounded by a constant times $\|F\|_{H^1}$ by Fourier inversion. Now the product calculation has an $L^2$ error and the product is bounded in $H^2$. Approximation justifies the formulas also for this Fourier projection. This gives (17) for $R_0$ and its adjoint. Use the resolvent identity with the $O(h)$ perturbation $H^2\to L^2$ and (15) to conclude (17).

### The compressed response

Define the operator $K_\rho:H^1_s\to H^{-1}_s$ by
$$
 \langle K_\rho U,F\rangle=
 \langle R(C_X U_\rho),C_X F_\rho\rangle_{X,Y}.
 \tag{19}
$$
There is no Jacobian factor on the right: the physical $Y$ integration is intentional. It can be replaced by the $h=0$ resolvent at cost $O(h)$ in operator norm, by (17) on both sides of the resolvent identity. Next use the product approximation after (18). Its residual pairs with an adjoint response bounded in $H^1$ by (17), so the error is $O(\sqrt\rho)$, not merely $O(1)$.

Write $W=U\overline F$ and $\widehat W(\xi)=\int e^{-i\xi s}W(s)\,ds$. Orthogonality in $X$ and $t=\rho r$ now give, up to these errors,
$$
 \langle K_\rho U,F\rangle=
 \frac14\sum_{m=\pm1}\int_0^\infty
 E_m(\rho r)e^{-i\omega\rho r}\widehat W(b_m r)\,dr
 +O(h+\sqrt\rho)
 \tag{20}
$$
on the unit balls. The factor $1/4$ is the squared Fourier amplitude of each of the two tones in $C_X$. The integral of $|\widehat W|$ is bounded uniformly, and its tail beyond $L$ is $O(L^{-1/2})$ by Cauchy–Schwarz and the $H^1$ product estimate. Thus $K_\rho$ is uniformly bounded and $E_m(\rho r)$ may be replaced by 1 with $o(1)$ error uniformly in $\omega$.

If $|\Omega|$ stays bounded, $\omega\rho\to0$ and changing variables $\xi=b_m r$ on each half-line gives
$$
 K_\rho\longrightarrow\frac{\pi}{2}\mathcal P,\qquad
 \mathcal P U=U(0)\delta_0
 \tag{21}
$$
in operator norm as $h,\rho\to0$: $|b_m|\to1$ and the two halves give $2\pi W(0)$. For the lower bound with $\alpha=0$ we will also use an externally prescribed scale $\rho$, with $\gamma,q^2,|\omega|=O(\rho^2)$. The proof of (17)–(21) is unchanged in that case.

### A moving-resonance check

For later use suppose $|\Omega|\to\infty$, the $U$ are bounded in $H^1_s$, and $AU$ is bounded in $H^{-1}_s$. Then
$$
 \|K_\rho U\|_{H^{-1}_s}\longrightarrow0 .
 \tag{22}
$$
To prove it, after removing $E_m$ in (20), each Fourier half-line is a constant multiple, bounded uniformly, of a combination of $W(s_m)$ and
$\operatorname{pv}\int W(s)/(s-s_m)\,ds$, where $s_m=-\omega\rho/b_m$. This follows, for instance, by inserting $e^{-\epsilon r}$ and taking the limit of the elementary exponential integral. The point lies far in *detuning* from the mean resonance:
$$
 \Omega+B s_m=\Omega\left(1-\frac{\alpha}{m+\alpha}\right).
$$

On each fixed interval translated to this point, $U$ goes uniformly to zero. Indeed divide (16) in distributions there by the divergent constant detuning; the translated functions tend to zero in distributions and are precompact locally in continuous functions. For the principal value, the symmetric inner interval of radius $\epsilon$ costs $O(\sqrt\epsilon)$ by the uniform $1/2$ Hölder bound on $W$; beyond radius $L$ the cost is $O(1/L)$ by its $L^1$ bound. On the intervening annulus use the local convergence. This proves (22) uniformly in the test function. In particular boundedness of the scaled imaginary part need not be assumed.

## 7. Eliminating the nonzero harmonics

For a positive cylinder mode with $\gamma\ge c_0 h^4$, $c_0>0$ fixed, we have
$$
 \sqrt{c_0}h^2\le\rho=o(1).
 \tag{23}
$$
For the upper estimate here, use the weighted energy leading to (13) with stripe frequency and mean diffusivity both one and $L_0=h^{-2/3}$. Retaining half the scalar dissipation shows $\gamma+\alpha^2+q^2=O(h^{2/3})$ since $|m+\alpha|\ge|\alpha|$. This proves (23).

Set $u=U_\rho,\ v=\rho^2 V_{1,\rho}$ where $V_1$ is the scaled mean second component. In this section take $\|U\|_{H^1_s}+\|V_1\|_{H^1_s}\le1$. Solve the high equations exactly by Section 5; the forcing is the high part of the modulated diffusion on the means. Thus
$$
 \|b_\perp\|_{H^1_{X,Y}}\le C h\sqrt\rho .
 \tag{24}
$$
Indeed the divergence-form terms contain mean gradients of norm $O(\sqrt\rho)$ or a factor $q^2$, and (9) contains only first derivatives. In particular both means cannot vanish for an eigenfield.

The resulting mean equations are
$$
 \begin{aligned}
 AU &=g V_1+o(1),\\
 A V_1&=\frac{h^2q^2}{\rho^3}K_\rho U+o(1).
 \end{aligned}
 \tag{25}
$$
The remainders are linear operators of norm $o(1)$ from the stated product space to $H^{-1}_s$. For general inputs the drift term on the left can be read on the graph domain of $A$; the errors themselves extend to all $H^1_s$ inputs. We prove the error estimates next.

### First component

Test the physical mean equation with $F_\rho$, $\|F\|_{H^1_s}\le1$, and divide by $\rho$ for the first component and $\rho^3$ for the second. These divisors include the $Y$ integration Jacobian. The extra divergence-form diffusion in the first equation pairs to $O(h^2\rho)$ before division, by (24). For (9) the potential difficulty is the test against $C_X D b_\perp$ since $\|F_\rho\|=O(\rho^{-1/2})$. In fact
$$
 |\langle b_\perp,M F_\rho\rangle|\le C h\sqrt\rho ,
 \qquad M=C,\ C_X,
 \tag{26}
$$
componentwise. Apply the adjoint high block inverse to the test and pair with the $O(h\sqrt\rho)$ forcing. The adjoint response has bounded $H^1$ norm: at $h=0$ this follows from (17) and one further diagonal inversion for the triangular coupling, and then by a small bounded perturbation. Integrating $D$ onto the test uses only the same two tones. After division the error is $O(h^2+h^2/\sqrt\rho)=o(1)$.

### Second component and its divergence

The second mean equation before rescaling is exactly
$$
 T_0 v=hP\left(C\,\partial d_\perp+
 i\alpha C w_\perp-q^2 C (b_\perp)_2\right),
 \tag{27}
$$
with $d_\perp=Q d_b$, $w_\perp=Q w_b$. In particular we have not replaced $C\,\partial d_\perp$ by a total derivative. The last two terms cost at most
$O(h^2|\alpha|+h^2q^2\sqrt\rho)$ in the unscaled pairing, by (24), (26), and $\|F_\rho\|=O(\rho^{-1/2})$. This is $o(\rho^3)$.

Taking the horizontal divergence of (5) cancels the term $gD v_1$ against the derivative of the transport. The remaining rotation of $a w_b$ has zero divergence. Importantly, taking this divergence of the **high equations alone** is enough, since $Q$ commutes with both derivatives. With $d_0=i\alpha u+\partial v$, we get
$$
 \begin{aligned}
 d_\perp={}&h R Q\Big[
 \big(\nabla_2\cdot(C\nabla_2)-q^2 C\big)d_0\\
 &\hspace{22mm}-q^2 C_X\big(u+v+(b_\perp)_1+(b_\perp)_2\big)\Big].
 \end{aligned}
 \tag{28}
$$
The new source has a minus sign and a factor $q^2$ because the horizontal divergence hits the coefficient in $-q^2 a b$. This identity holds distributionally with the dual interpretation in (15). It can also be derived on smooth compactly supported mean inputs and extended by the estimates.

In testing the first term of (27), integration by parts gives the test
$-C_X F_\rho-C F_\rho'$ for $d_\perp$, with $C_Y=C_X$. The adjoint of $R$ applied to this test has $H^2$ norm $O(1)$ by (17) and (15). Thus the $d_0$ contribution to (27) costs $O(h^2\rho^{5/2})$ because $\|d_0\|\le C\rho^{5/2}$, including the $\alpha$ term. The $v$ and $b_\perp$ sources cost
$$
 O\left(h^2 q^2(\rho^{3/2}+h\sqrt\rho)\right).
$$
For the $u$ source paired with $-C F_\rho'$ use (17) directly on $C_X U_\rho$; its cost is $O(h^2q^2\sqrt\rho)$. Each of these bounds is $o(\rho^3)$ by (23). What remains after division is precisely the **positive** coefficient multiplying (19) in (25). This proves the reduction.

The same proof of (24)–(28) applies with the prescribed scale $\rho=h^2$, $\alpha=0$, $q=\kappa\rho$ and $\lambda=z\rho^2$ for $z$ on compact subsets of $\Re z>0$. In this use $A=-\partial_s^2+z+\kappa^2$. All the error operators are analytic in $z$: the high inverses are analytic and all differentiations and pairings between the indicated spaces are bounded, or equivalently one can use (27) directly for fixed $\rho$.

## 8. A genuine positive eigenvalue

Let $g=1,\alpha=0$, and fix $\kappa>0$. In the prescribed scaling just described, (21) and (25) give norm convergence of the exact reduced pencil $(H^1)^2\to(H^{-1})^2$ to
$$
 \mathcal M(z)=
 \begin{pmatrix}A&-1\\-\kappa^2(\pi/2)\mathcal P&A\end{pmatrix},
 \qquad A=-\partial_s^2+z+\kappa^2 .
 \tag{29}
$$
The upper triangular part is invertible, with analytic inverse. The subtracted rank-one term is evaluation of $U$ at zero followed by multiplication by $(0,\pi\kappa^2\delta_0/2)$. Add that term back also to the exact pencil. The resulting operator is invertible on a small closed disk about any positive $z$ for small enough $h$, by uniform convergence. Thus singularity of the exact pencil is equivalent to a zero of one analytic scalar function: one minus evaluation of the first component of this inverse applied to the displayed column.

This function converges uniformly there to
$$
 1-\frac{\pi\kappa^2}{2}(A^{-2}\delta_0)(0)
 =1-\frac{\pi\kappa^2}{8(z+\kappa^2)^{3/2}},
$$
using the decaying square-root branch for the Green function
$e^{-\sqrt{z+\kappa^2}|s|}/(2\sqrt{z+\kappa^2})$.

Whenever
$$
 z_*(\kappa)=(\pi\kappa^2/8)^{2/3}-\kappa^2>0,
 \tag{30}
$$
this is a simple zero; Rouché's theorem produces a zero of the exact scalar function converging to it. Reconstructing the high components gives an $H^1$ line eigenfield, since all high equations and both exact mean equations hold. In particular we are not deducing a lower bound on an eigenvalue just from an accurate approximate eigenvector.

The maximum in (30) occurs at
$$
 \kappa_*=(2/3)^{3/2}\pi/8,\qquad z_*(\kappa_*)=\pi^2/432 .
$$
Apply (7) at each fixed small $h$ to get the lower bound in (4) already with a one-period field.

## 9. Can a different phase beat this coefficient?

Consider any sequence $h\to0$ of cylinder modes with $\gamma\ge c_0 h^4$, using the scale (16). Normalize the two scaled means to have sum of $H^1$ norms one. The coefficient $h^2 q^2/\rho^3$ is bounded by $h^2/\rho\le1/\sqrt{c_0}$. If it goes to zero on a subsequence, first the second then the first equation of (25), using the uniform inverse bound and (20), forces both norms to zero. Consequently
$$
 \rho\asymp h^2,\qquad |q|\asymp h^2,\qquad
 |\alpha|=O(h^6).
 \tag{31}
$$
If $|\Omega|\to\infty$ on a subsequence the same contradiction follows by (22), since $AU$ is bounded by (25). Hence $\omega=O(h^4)$ as well. These restrictions cover arbitrary real Bloch parameters, not just those held fixed in advance.

Now return to the scale $\rho'=h^2$ and normalize again; the scale ratios are bounded above and below by (31), so (25) holds with the new scale, with its coefficients as in (16) except for the identity $A_0+|B|^{2/3}=1$. The uniform mean inverse persists by dilation, or by the positive real part which is now bounded below. Pass to limits of
$$
 q/\rho'\to\kappa,\qquad
 \lambda/(\rho')^2\to z,\qquad
 g\alpha/(\rho')^3\to b_*,
$$
and take $g$ constant on the subsequence. By weak compactness pass also to weak limits of the normalized means in $H^1$. Point evaluation is continuous there. The limiting $U(0)$ is nonzero: otherwise (21), (25) and the inverse bound again contradict normalization. Testing on compact sets therefore gives a nonzero solution
$$
 A_* U=g V_1,\qquad
 A_* V_1=\frac{\pi\kappa^2}2 U(0)\delta_0,\quad
 A_*=-\partial_s^2+z+\kappa^2+i b_* s .
 \tag{32}
$$
Here $\Re z\ge c_0$. Uniqueness and inversion in the graph space follow by the same coercive argument.

Evaluation at zero gives
$$
 1=\frac{g\pi\kappa^2}{2}(A_*^{-2}\delta_0)(0),\qquad
 (A_*^{-2}\delta_0)(0)
 =\int_0^\infty \frac{t\,e^{-(z+\kappa^2)t-b_*^2 t^3/12}}{\sqrt{4\pi t}}\,dt .
 \tag{33}
$$
For example Fourier transform in $s$: the heat evolution on initial $\delta_0$ has transform
$\exp[-(z+\kappa^2)t-\int_0^t(\xi+b_* r)^2\,dr]$.
Complete the square and integrate in $\xi$ to obtain the kernel at zero. Integrating this heat evolution against $t$ gives the squared inverse by integrating the evolution equation twice by parts (or differentiating the inverse with respect to the constant shift). These integrals converge in $H^1$ after time integration: near zero the norm of the heat evolution is $O(t^{-3/4})$ by the same Gaussian formula, and at infinity the positive real shift gives exponential decay. This justifies evaluation and the inversion on point data.

By absolute values,
$$
 1\le\frac{\pi\kappa^2}{8(\Re z+\kappa^2)^{3/2}},
 \qquad \Re z\le z_*(|\kappa|)\le\frac{\pi^2}{432}.
$$
This proves the upper bound for the supremum by taking approximating modes whenever a larger limsup is alleged. Equality in the last growth bound requires $b_*=0$, $\Im z=0$, $g=1$ and $|\kappa|=\kappa_*$. Thus even a nonzero limiting value of $\alpha/h^6$ loses at leading order. This completes the proof of (4) for review.

**Remaining difficulty.** The strict loss in (33) is not uniform as $b_*\to0$. It neither orders modes whose phase difference is $o(h^6)$ nor controls finite contrasts. The exact high block is not a scalar heat semigroup. A comparison of absolute values in the limiting one-dimensional kernel does not imply the desired finite-contrast period comparison.

## 10. A quantitative check on the limiting equation

For $x=\Re z>0$ put $a_*=x+\kappa^2$. Equation (33) implies
$$
 1\le \frac{\pi\kappa^2}{8a_*^{3/2}}
 \left(1-\frac25\frac{d}{1+d}\right),
 \qquad d=\frac{b_*^2}{12a_*^3}.
 \tag{34}
$$
Indeed the fraction of the integral with $b_*=0$ and real $z=x$ coming from $t\ge1/a_*$ is at least $2/(e\sqrt\pi)>2/5$ by bounding $\sqrt{a_*t}$ below by one in that tail. There the cubic exponential is at most $1/(1+d)$.

For $x\ge0.0228$ one can first replace $x$ in the absolute integral by $0.0228$ **before** taking the tail bound. The undamped prefactor peaks at $\kappa^2=2x$. At this frozen $x$ it is below one at both $|\kappa|=0.205$ and $0.225$, on opposite sides of the peak. In the resulting interval use the maximum prefactor and the weakest damping at $|\kappa|=0.225$, $|b_*|=0.004$ to exclude $|b_*|\ge0.004$. Thus
$$
 \Re z\ge0.0228\quad\Longrightarrow\quad
 0.205<|\kappa|<0.225,\qquad |b_*|<0.004 .
$$
The supplied rational script checks these comparisons with a Machin enclosure for $\pi$. This is an exclusion for the **limiting** dispersion equation, not a finite-$h$ test.

### Independent kernel checks

One can also compute the diagonal resolvent from decaying Airy solutions on the two half-lines. At real constant shift $A>0$, $b>0$, let $c=(ib)^{1/3}$ with argument $\pi/6$. Use $\operatorname{Ai}(cs+A/c^2)$ on the right and its reflected conjugate on the left. Continuity and the unit negative derivative jump give diagonal Green value
$$
 \left(-2\Re\left[c\,
 \frac{\operatorname{Ai}'(A/c^2)}{\operatorname{Ai}(A/c^2)}\right]\right)^{-1}.
$$
Its negative derivative with respect to $A$ is the squared-inverse kernel in (33). At $A=\pi^2/432+\kappa_*^2$, 52-digit quadrature and Airy differentiation agreed to absolute error below $10^{-40}$ at $b=0.001,0.004,0.01,0.05$. Ratios to the zero-phase kernel were about 0.99667, 0.95677, 0.83917 and 0.42746. These are numerical controls, not certified errors.

For another check on the coefficient in (21), in (18) set $\mu_m=1,\alpha=\omega=0$ and integrate the combined tones against $e^{-|Y|/R}$ instead of taking the slowly varying product. The resulting integral is
$$
 \int_0^\infty \frac{R}{1+R^2t^2}\exp(-2t+gt^2-t^3/3)\,dt .
$$
The substitution $Rt=\tan\theta$ and dominated convergence give $\pi/2$ for either sign of $g$. At $R=10^6$ the two numerical values are 1.57076970 and 1.57076877. The sign of $g$ enters the stretching in (32) even though this integral has the same limit.

## 11. Numerical probes at finite parameters

We tried two separate discretizations. These tests concern nearby eigenvalues, not the entire spectral abscissa. We report the largest real part among four eigenvalues targeted near $0.03h^4$, divided by $h^4$. Rounding here is for orientation. No eigenvalue of a finite matrix is used to prove a claim about a continuum eigenvalue.

### Periodic domain

Keep $X$ Fourier indices $|m|\le M$ and physical $y$ indices $|n|\le rN$, with vertical index $k=4$ and zero phase. One assembly takes the two curls in three dimensions and inserts the divergence constraint. The other uses the second form in (5). On given inputs, the relative Frobenius discrepancies are below $10^{-15}$. Fourier differentiation does not lose modes in the projection and only a single coefficient multiplication occurs in each diffusion term.

\needspace{12\baselineskip}

| $h$ | $N$ | $(M,r)=(3,5)$ | $(M,r)=(5,7)$ |
|---:|---:|---:|---:|
| 0.70 | 40 | 0.01483544 | 0.01483394 |
| 0.50 | 80 | 0.01757218 | 0.01757215 |
| 0.35 | 160 | 0.01956066 | 0.01956066 |

Here $k/(Nh^2)$ is close to 0.20 rather than exactly $\kappa_*$. Varying $N$ and $h$ together in this table is not how (4) is defined.

### Line layer

Use the first form in (5), central differences in $Y$, zero end values at $\pm L$, $q=\kappa_*h^2$ to the precision given in the script, and $g=1$. At zero phase and $M=4$, compare two nominal mesh steps (adjusted to fit if necessary). The last column uses step 0.1 on shorter intervals with $L=49,96,196$, respectively.

| $h$ | $L$ | Step 0.2 | Step 0.1 | Shorter $L$ |
|---:|---:|---:|---:|---:|
| 0.70 | 65 | 0.01398434 | 0.01455100 | 0.01453677 |
| 0.50 | 128 | 0.01602965 | 0.01713546 | 0.01712624 |
| 0.35 | 261 | 0.01665537 | 0.01902886 | 0.01902200 |

At $h=0.7,L=65,M=5$ and step 0.1, the targeted values at $\alpha/h^6=\pm0.005$ were both about 0.00848524, compared with 0.01423601 at 0.001. The equality under sign reversal is a check on complex conjugation symmetry, not a proof of optimality at zero. The artificial ends, mesh sensitivity, spectral targeting and nonnormality all limit the interpretation. In particular the coarse mesh at $h=0.35$ substantially underestimates the refined signal.

**What a resolution would need.** In (7), a single line mode at nonzero phase with certified real part strictly above a uniform upper bound over both signs and all vertical frequencies at zero phase would suffice to refute (3). For a proof of equality one needs a comparison for the complete right-half-plane spectrum for every contrast. Neither small residuals nor ruling out real roots alone will do. The error estimates in Sections 5–9 are asymptotic and supply no such finite-contrast bound.

## 12. Physical context and status

A simple shear can wind a transverse field into the streamwise direction. With uniform scalar diffusivity there is no return coupling to maintain positive modal growth in this example; the two components of (5) are triangular at $h=0$. In the striped problem the derivative of the resistivity enters the induction operator. In particular a term in the horizontal divergence equation produces a return signal after two interactions with the stripe harmonics. The factor $q^2$ in (28) makes it essential to let the magnetic field vary vertically. We have prescribed the material distribution externally; no assertion about maintaining it in an unforced experiment is intended.

This question grew out of comparing models of material variation with computations on a single periodic cell. There is an important distinction between the symmetry of a coefficient and the symmetry of the most unstable field. Cell computations can miss modes with nonzero phase. Nor is a scalar laminate necessarily equivalent to a uniform anisotropic tensor when the diffusion distance and material length scale vanish together.

* Busse and Wicht [1] studied a parallel flow adjacent to a rigid plate with variations of the plate conductivity along the flow. See also the description in [4, Introduction]. Here there is no solid boundary.
* Pétrélis, Alexakis and Gissinger [2] discuss magnetic amplification by conductivity fluctuations. Marcotte et al. [3] study the influence of modulations in Taylor–Couette geometry and a duality between conductivity and permeability. Rüdiger and Schultz [4] discuss anti-dynamo restrictions and numerical results for particular conductivity profiles. None of these comparisons fixes the stationary oblique stripes and scale relation (1).
* Alboussière, Drif and Plunian [5] treat sliding plates with anisotropic electrical conductivity. Plunian and Alboussière [6] analyze the large magnetic Reynolds number limit with anisotropic material properties. In the Fury experiment [7, Section 3.2.1] a numerical model uses a mesoscale anisotropy rather than resolving the individual copper blades. The present cell question does not model that apparatus.
* The recent construction of autonomous fast dynamos in [8] uses a different velocity mechanism and an ordinary scalar diffusion parameter. Our varying material pattern is part of the limit; (13) explains why keeping it fixed would be different.

We checked arXiv and OpenAlex for shear dynamos, anisotropy, conductivity variation, homogenization, toroidal anti-dynamo results and fast dynamo constructions, including citing records of [1]–[6]. We also searched the Physics Commons catalogue and public issues. Neither the ABC dynamo nor the oscillating helical-flow problem compares the two phase classes here. As of 28 December 2026 we found no prior statement or solution of (3). This is a newly posed problem; we do not attribute it to the papers below.

### References

[1] F. H. Busse and J. Wicht. [A simple dynamo caused by conductivity variations](https://doi.org/10.1080/03091929208228087). Geophys. Astrophys. Fluid Dyn. 64 (1992), 135–144.

[2] F. Pétrélis, A. Alexakis and C. Gissinger. [Fluctuations of electrical conductivity: a new source for astrophysical magnetic fields](https://doi.org/10.1103/PhysRevLett.116.161102). Phys. Rev. Lett. 116 (2016), 161102. [Preprint](https://arxiv.org/abs/1604.00469v1).

[3] F. Marcotte, B. Gallet, F. Pétrélis and C. Gissinger. [Enhanced dynamo growth in nonhomogeneous conducting fluids](https://doi.org/10.1103/PhysRevE.104.015110). Phys. Rev. E 104 (2021), 015110. [Preprint](https://arxiv.org/abs/2112.11390v1).

[4] G. Rüdiger and M. Schultz. [On the toroidal-velocity antidynamo theorem under the presence of nonuniform electric conductivity](https://doi.org/10.1002/asna.20224011). Astron. Nachr. (2022). [Preprint](https://arxiv.org/abs/2110.02309v2).

[5] T. Alboussière, K. Drif and F. Plunian. [Dynamo action in sliding plates of anisotropic electrical conductivity](https://doi.org/10.1103/PhysRevE.101.033107). Phys. Rev. E 101 (2020), 033107. [Preprint](https://arxiv.org/abs/2004.12244).

[6] F. Plunian and T. Alboussière. [Fast and furious dynamo action in the anisotropic dynamo](https://doi.org/10.1017/jfm.2022.349). J. Fluid Mech. 941 (2022), A66. [Preprint](https://arxiv.org/abs/2207.03950v1).

[7] T. Alboussière, F. Plunian and M. Moulin. [Fury: an experimental dynamo with anisotropic electrical conductivity](https://doi.org/10.1098/rspa.2022.0374). Proc. R. Soc. A 478 (2022), 20220374. [Preprint](https://arxiv.org/abs/2206.00063v2).

[8] M. Coti Zelati, M. Sorella and D. Villringer. [Smooth autonomous fast dynamo action on the three-torus](https://arxiv.org/abs/2609.04153v2), preprint (2026), Theorem 1.1.

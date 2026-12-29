# Two orbitals moving in opposite directions

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

## A coherent translation problem

Consider a single particle on the infinite one-dimensional lattice with orbitals $A,B$ in each cell. Use $\hbar=1$ and denote a shift to the right by the multiplier $z=e^{ik}$ in Bloch coordinates. All controls are translation invariant and may depend measurably on time. The Hamiltonian has range at most one,
$$
 H(t,z)=C(t)+zD(t)+z^{-1}D(t)^\dagger ,
 \quad C=C^\dagger,\quad\operatorname{tr} C=\operatorname{tr}D=0 .
$$
Here $C,D$ are two by two. For almost every $t$ require
$$
 \sup_{|z|=1}\|H(t,z)\|_{\rm op}\le1 .
$$
The evolution starts at the identity and solves $i\partial_t U=HU$. For a positive integer $d$ define $T_d$ to be the infimum of durations $T$ with
$$
 U(T,z)=S_d(z):=
 \begin{pmatrix}z^d&0\\0&z^{-d}\end{pmatrix}
 \quad\text{for every } |z|=1.
$$
The target moves an arbitrary wave packet in $A$ by $d$ cells to the right and one in $B$ by $d$ cells to the left. Their relative phase is preserved. There are no auxiliary levels, no additional momentum-dependent phases and no instantaneous rotations at zero cost.

**Question.** Is $T_3=2\pi$? A faster bounded measurable drive would disprove this equality.

\newpage

# 1. Results

**Theorem.** The minimum $T_d$ is attained. It satisfies
$$
 \begin{aligned}
 T_d&=\pi d/2 && (d\text{ even}),\\
 \pi d/2<T_d&\le\pi(d+1)/2 && (d\text{ odd}),\\
 T_1&=\pi .
 \end{aligned}
 \tag{1}
$$
Minimizing over all finite sequences of constant controls, with the durations and number of steps free, gives the exact value $\pi\lceil d/2\rceil$ for every $d$. This includes steps with nonconstant dispersion. Thus $d=3$ is the first unresolved case.

There are two distinct issues in (1). A bound based on flow across a spatial cut counts the total amount of motion in opposite directions. Its equality case forces a succession of complete exchanges of orbitals. For a finite product one can go further by studying its dependence on complex momentum. Any such product that ends at a Laurent polynomial can be replaced, without increasing duration, by a finite product with flat instantaneous bands. A degree argument then charges for the final orbital rotation.

## Benchmarks and context

A right shift and a left shift together have vanishing net walk index. Gross et al. [1, Props. 5 and 6] discuss the determinant formula and paths of translation-invariant causal walks of index zero. For an algorithm decomposing walks into shifts and local coins see [4]. The range of our **generator** is prescribed at every time. The propagator can have infinite range at intermediate times. Other bounds for shift operations, for example [2], concern a many-body shift in one direction around a ring. We measure time in a single-particle norm with exactly two orbitals per cell.

The trace length used below is a unitary path metric of the type considered in [3]. We include a finite-dimensional proof to track the equality case needed here.

\newpage

## Exact exchanges

Define the three skew-Hermitian unitaries
$$
 F_+(z)=\begin{pmatrix}0&-z^{-1}\\z&0\end{pmatrix},
 \quad F_-(z)=\begin{pmatrix}0&z\\-z^{-1}&0\end{pmatrix},
 \quad F_0=\begin{pmatrix}0&1\\-1&0\end{pmatrix}.
$$
Each $F$ is generated in time $\pi/2$ by $H=iF$. The first exchange takes $A_j$ to $B_{j+1}$. The second takes $B_j$ to $A_{j+1}$. We have
$$
 F_-F_+=S_2,\qquad F_0F_+=S_1.
$$
These give all the upper bounds. For $d=1$ the momentum $z=-1$ requires $U=-I$. A unit vector must reach its antipode on the real unit sphere of the complex state space, at speed at most one. This requires time at least $\pi$.

## Compactness at fixed range

Pad a minimizing sequence of drives by zero to a common finite time interval. The admissible coefficient vectors $(C,D)$ form a compact convex set in a fixed real finite-dimensional space. Boundedness follows by taking Fourier coefficients. A weak-star subsequential limit in $L^\infty$ is still admissible, by testing each supporting linear inequality against nonnegative $L^1$ functions. A countable dense set of directions suffices.

The propagators are equicontinuous in time by the norm bound. They are equicontinuous in momentum by Duhamel's formula and the uniform Lipschitz bound on $H$ as a function of $k$. Along a further subsequence they converge uniformly. In the integral equation, first replace the propagator in the integrand by its uniform limit, then apply weak-star convergence to the Hamiltonian. This proves that the limiting propagator is realized by the limiting drive. Since the durations tend to the infimum and the time Lipschitz constant is one, the exact terminal condition holds at this time.

\newpage

# 2. A finite ring and two cuts

Fix an integer $m>d$ and use a ring of $2m$ cells labeled from zero, sampling $z^{2m}=1$. The Hamiltonian bound still applies on the entire unit circle. Let $\mathcal U$ denote the ring evolution. Write $J$ for the sign $+1$ on the cells $0,\ldots,m-1$ and $-1$ on the others. Form
$$
 W(t)=J\mathcal U(t)^\dagger J\mathcal U(t).
$$
At the desired endpoint $W(T)=R=I-2P$, where $P$ projects onto the $4d$ input states whose cell changes half. This endpoint formula remains true if the two outputs are followed by any common unitary acting within each cell. We allow such a final rotation in the lower-bound argument.

With $\|\cdot\|_1$ the sum of singular values, almost everywhere
$$
 \|\dot W(t)\|_1=\|[\mathcal H(t),J]\|_1=8\|D(t)\|_1\le8.
 \tag{2}
$$
Indeed, the two disjoint cut bonds have off-diagonal blocks $2D,2D^\dagger$ up to signs and interchange. To see the last inequality write $D=b\cdot\boldsymbol\sigma$ in Pauli matrices for a complex three-vector $b$. Then
$$
 \|D\|_1^2=\operatorname{tr}(D^\dagger D)+2|\det D|
 =2(|b|^2+|b\cdot b|)
 =\max_k |2\operatorname{Re}(e^{ik}b)|^2.
$$
The dot in $b\cdot b$ is bilinear. Adding $C=c\cdot\boldsymbol\sigma$ with real $c$ to the Bloch vector, evaluate at a maximizing $k$ and $k+\pi$. Averaging the squared lengths gives
$$
 |c|^2+\|D\|_1^2\le1 .
 \tag{3}
$$
In particular equality in the bound on $\|\dot W\|_1$ forces $C=0$.

\newpage

## Trace length

For a unitary matrix $V$ write
$$
 \mathcal D(V)=\operatorname{Tr}\arccos(\operatorname{Re}V),
 \qquad \operatorname{Re}V=(V+V^\dagger)/2 .
$$
This is the sum of the absolute principal eigenangles. For an absolutely continuous unitary path $V$ we have
$$
 \mathcal D(V(a)^\dagger V(b))\le \int_a^b \|\dot V\|_1 .
 \tag{4}
$$
By a constant translation take $V(a)=I$. Let $p_j$ be the Fejér averages of the periodic function $|\theta|$ on $[-\pi,\pi]$. They converge uniformly, and $|p_j'|\le1$ by positive normalized convolution. For any trigonometric polynomial $p$, the derivative of the sum of its values on the eigenangles is
$$
 \operatorname{Tr}\big[p'(\arg V)(-i V^\dagger\dot V)\big].
$$
Here the periodic function is evaluated by spectral calculus. This formula follows from cyclicity of trace on each power, also for negative powers. The absolute derivative is at most $\|\dot V\|_1$ when $p=p_j$. Integrate and take the limit.

Applying (4) to $W$ yields $4\pi d\le8T$. We also need the following property for any unitary $V$ of the same size,
$$
 \mathcal D(V)+\mathcal D(V^\dagger R)\ge4\pi d .
 \tag{5}
$$
Equality forces $V$ to fix the orthogonal complement of $P$ pointwise.

\newpage

## Compression and equality

For $0\le X\le2I$ put $g(x)=\arccos(1-x)$. Compress $X$ to $\operatorname{ran}P$, writing the compressed matrix as $X_P$. Eigenvalue interlacing, or the variational formula for ordered eigenvalues, gives
$$
 \operatorname{Tr}g(X)\ge\operatorname{Tr}g(X_P).
$$
The eigenvalues are counted in decreasing order, with zeros appended for missing dimensions. Since $g$ is strictly increasing, equality requires equality of the two eigenvalue lists with those zeros. In particular $\operatorname{Tr}X=\operatorname{Tr}X_P$, so $X$ annihilates the complement by positivity.

Apply this to $X=I-\operatorname{Re}V$ and $Y=I-\operatorname{Re}(V^\dagger R)$. The compressions add to $2I$ on $\operatorname{ran}P$ since $R=-I$ there. As $g(x)+g(2-x)=\pi$, the compressed traces add to $4\pi d$. This proves (5). Equality implies $X$ annihilates the complement, giving $Vv=v$ there by $\|(V-I)v\|^2=2\langle v,Xv\rangle$.

If $T=\pi d/2$, equations (2)–(5) imply for **every** intermediate time
$$
 \mathcal D(W(t))+\mathcal D(W(t)^\dagger R)=4\pi d .
$$
Thus a basis state that ends in the same half of the ring stays in that half throughout. Indeed $W(t)v=v$ for such an input gives $J\mathcal U(t)v=\mathcal U(t)Jv$. Also $C=0$ almost everywhere by (3).

This is a restriction on the whole evolution, obtained without imposing finite propagation on the infinite chain.

\newpage

# 3. Rigidity at the speed bound

Use any orthonormal pair of input orbitals $A,B$. Suppose the ring endpoint shifts them right and left by $d$, with an arbitrary common final cell rotation. Assume $T=\pi d/2$. From the initial state $A_0$ write $x_j(t)$ for the two-component amplitude at cell $j$. The result of Section 2 gives
$$
 x_j(t)=0\quad (m\le j\le 2m-1).
$$
Here $A_0$ ends at $d<m$ and so is a noncrossing input. Let $\tau$ be the first time $x_0$ vanishes. This exists by the endpoint and is positive by continuity.

Almost everywhere before $\tau$, the equations at cells $-1$ and zero give
$$
 D^\dagger x_0=0,\qquad i\dot x_0=D^\dagger x_1 .
$$
Both $-1$ and $-2$ lie in the other half, even when $m=2$. In a basis with first vector along $x_0$, the first row of $D$ vanishes. Since $\operatorname{tr}D=0$ only its lower left entry can remain. Thus $\dot x_0$ is parallel over $\mathbb C$ to $x_0$. The projector onto its line has zero derivative almost everywhere on each compact interval before $\tau$, and is absolutely continuous there. Consequently
$$
 D(t)=\gamma(t)|B\rangle\langle A|\quad\text{almost everywhere before }\tau.
$$
The evolution is therefore a direct sum over disjoint pairs $(A_j,B_{j+1})$. At $\tau$ it completely exchanges each such pair up to phases, by unitarity and $x_0(\tau)=0$. Orthogonal state transfer at speed at most one requires $\tau\ge\pi/2$.

\newpage

## Removing the first exchange

The remaining propagator is $\mathcal U(T)\mathcal U(\tau)^\dagger$. It shifts the new first orbital $B$ right by $d-1$ and the new second orbital $A$ left by $d-1$, followed by a common cell rotation absorbing the phases. The cut bound gives remaining duration at least $\pi(d-1)/2$, including the trivial zero lower bound for $d=1$. Hence $\tau=\pi/2$ and equality holds again for the remaining evolution.

Iteration forces $d$ exchanges with alternating input orbitals. The initial $A$ travels right each time and ends in $B$ for odd $d$. This is incompatible with the stated target, which keeps its orbital. Compactness now gives the strict lower bound for odd $d$ in (1).

## Finite momentum constraints

In particular, for $d=3$ even the eight momenta $z^8=1$ force a strict gap above $3\pi/2$, provided the instantaneous norm bound remains on the entire circle. Compactness at these finitely many momenta is enough. The argument gives no size for that gap.

More generally take nested meshes of orders $2^j$ with $2^{j-1}>d$. Their minimum durations increase weakly to $T_d$. Indeed take minimizing drives on successively finer meshes, pad by zero and apply compactness as on page 3. A limiting drive at the limiting duration has the prescribed endpoint on the union of the meshes and therefore on the full circle. Conversely the continuum optimum works on each mesh.

The condition on mesh size matters. For $z^5=1$ the target $S_3$ equals $S_{-2}$, which takes only $\pi$ by reversing the exchange construction. A successful small-mesh fit may therefore hide a large continuum error.

\newpage

# 4. Finite products with dispersion

We now require the target on the whole circle. Consider a finite sequence of constant Hamiltonians of the stated range and norm, each applied for a positive duration. A step is called flat if its two eigenvalues are independent of $z$ on the circle. A flat step has a Laurent polynomial propagator, by the exponential formula for a traceless two by two matrix.

**Reduction.** If the final propagator has Laurent polynomial entries, there is a sequence of flat steps realizing exactly the same propagator in no greater time.

We prove this by induction on the number of nonflat steps. Absorb durations into the step Hamiltonians for the algebra below, writing $K_j=\Delta t_j H_j$. Move the flat propagators to the left. If $P_j$ is the ordered product of the flat steps earlier in physical time than step $j$, the nonflat generator becomes
$$
 \widetilde K_j=P_j^{-1}K_jP_j .
$$
Indeed $e^{-iK_j}P_j=P_j\exp(-iP_j^{-1}K_jP_j)$. Each $P_j$ and its inverse are Laurent polynomial matrices because the flat propagators have determinant one. The transformed generators may have larger range. We use them only in an identity, keeping track of their original positions.

Choose a small open arc of the unit circle where all nonflat steps have strictly positive spectral radius. This is possible because their squared radii are nonconstant Laurent polynomials. Work with analytic germs there and express
$$
 \lambda_j^2=\tfrac12\operatorname{tr}(K_j^2),\qquad
 N_j=\widetilde K_j/\lambda_j,\qquad N_j^2=I
$$
using the positive roots on the arc. The entries and phases are algebraic functions. On the arc each axis $N_j$ is Hermitian and traceless.

\newpage

## Eliminating constant total phases

Group consecutive nonflat factors in the transformed product into maximal runs having the same axis up to sign as analytic germs. In one run write $N_j=\epsilon_j N$ with $\epsilon_j=\pm1$, so the product is
$$
 \exp(-i\Lambda N),\qquad
 \Lambda=\sum_j\epsilon_j\lambda_j,\qquad
 \Lambda N=\sum_j\widetilde K_j .
$$
If $\Lambda=0$ identically, delete just the original nonflat steps in this run, leaving all other steps in their original order. The flat prefixes for the remaining steps are unchanged.

Suppose $\Lambda$ is a nonzero constant. Then $N$ is Laurent polynomial by the sum identity. In the original basis of each step,
$$
 N_j^{\rm orig}=P_j N_j P_j^{-1}
$$
is also Laurent polynomial, and so is $\lambda_j=\operatorname{tr}(K_jN_j^{\rm orig})/2$. The original axis and the scalar $\lambda_j$ have conjugate symmetry of Fourier coefficients, by Hermiticity and reality on the arc. As Laurent polynomials these identities extend to the circle. Since $\lambda_j$ is nonconstant, its highest exponent is at least one. Highest exponents add in the scalar times matrix product $\lambda_j N_j^{\rm orig}=K_j$, which has range at most one. Thus $N_j^{\rm orig}$ is constant.

In the **original** sequence replace the Hamiltonians of just this run by their values at a common point $z_0$ of the arc. They become constant within-cell controls and obey the norm bound. To compare products move only the previously flat factors to the left as before. The axes in this run are unchanged, and its total phase is $\sum_j\epsilon_j\lambda_j(z_0)=\Lambda$. All other factors agree. This preserves the endpoint on the arc and hence on the whole circle by analytic continuation of the matrix exponentials. The number of nonflat steps has decreased.

\newpage

## Why some run must reduce

Assume all the remaining run phases $\Lambda_\ell$ are nonconstant and there is at least one run. The axes $N_\ell$ of adjacent runs are distinct up to sign. Expand the product using
$$
 e^{-i\Lambda_\ell N_\ell}
 =\sum_{\sigma=\pm1}e^{-i\sigma\Lambda_\ell}
       \frac{I+\sigma N_\ell}{2}.
$$
Each ordered product of the rank-one projectors in this expansion is nonzero as a germ. To see this, choose a point on the arc where no neighboring axes are equal up to sign. This excludes only isolated points. Orthogonality of two neighboring eigenlines in dimension two would force equality of the axes up to sign. A product of rank-one orthogonal projectors onto successive lines is nonzero if every neighboring overlap is nonzero.

Take the real vector space spanned by the run phases modulo constant functions. Choose a linear functional nonzero on the class of every run phase, avoiding finitely many proper hyperplanes. There is a unique sign pattern maximizing the functional on the signed sums, since every individual sign is forced. That maximum is positive. Its exponential thus has a nonconstant phase, unique even modulo constants in the expansion.

We use the following elementary fact. Exponentials of algebraic functions whose pairwise differences are nonconstant are linearly independent over the algebraic functions. Indeed take a relation with the fewest terms, divide through by the first term and differentiate. The constant term disappears and all coefficients remain algebraic. By minimality all differentiated terms must vanish individually. This would make an exponential of a nonconstant algebraic difference algebraic. Such an exponential cannot be algebraic. On a compact Riemann surface carrying the finitely many algebraic functions in that assertion, the nonconstant difference has a pole and its exponential has an essential singularity, whereas an algebraic function on the common surface is meromorphic. Equivalently the same contradiction follows in a local Puiseux parameter at a pole.

Apply the fact entrywise, grouping phases differing by constants and including the proposed Laurent polynomial endpoint as phase zero. The unique maximizing term has nonzero matrix coefficient, a contradiction. This completes the reduction.

\newpage

# 5. Products of flat steps

A constant-in-momentum propagator in $SU(2)$ can be produced within a cell in time equal to its principal eigenangle $\alpha\in[0,\pi]$. Take a traceless Hermitian logarithm with eigenvalues $\pm\alpha$ in the exponential convention $e^{-iK}$, including opposite choices at $-I$. This angle is a lower bound on the time for that matrix even at a single momentum, by the distance from an eigenvector to its phase times itself on the real unit sphere.

For a flat, nonzero step write $H=\omega N$, with $\omega>0$ constant, $N^2=I$. Then
$$
 e^{-itH}=\cos(t\omega)I-i\sin(t\omega)N .
$$
If the propagator depends on $z$, its top coefficient at $z^1$ is a nonzero multiple of the corresponding coefficient $N_+$ of $N$. From $N^2=I$ one gets $N_+^2=0$. In dimension two $N_+$ has the same line $L$ as its image and kernel. In a basis with $L$ first it is strictly upper triangular. The constant coefficient of $N$ is diagonal since it anticommutes with $N_+$ and is Hermitian and traceless.

Thus in this basis the propagator has the form
$$
 D_L(z) V D_L(z)^{-1},
 \qquad D_L(z)=\operatorname{diag}(z,1),\quad V\in SU(2)
 \tag{6}
$$
with $V$ constant. Conversely any such matrix is realized by a flat pulse in time equal to the principal eigenangle of $V$, by the same conjugation of a within-cell logarithm. The resulting generator has range at most one. The time is no greater than that of any implementation, by evaluation at $z=1$.

\newpage

## The highest coefficient

Collect all constant propagators at the left of the flat product by conjugating the other pulses by constant matrices. This preserves flatness, norm, range and duration. Combine neighboring nonconstant pulses having the same line $L$ using (6). Their product has the same form, possibly constant, and its principal eigenangle at one is no greater than the two original durations combined. Again collect constants at the left and repeat. Each merger reduces the number of nonconstant factors. For the final product the total time charged for all pulses, including the one constant factor, is at most the original time.

Let $r$ be the number of remaining nonconstant factors. Their highest coefficients are rank-one matrices with image and kernel $L_j$, with neighboring lines different. Thus their ordered product is nonzero, and the top exponent of the whole product is exactly $r$. For $S_d$ we must have $r=d$.

Each top coefficient has norm at most one by (6). For $S_d$ the coefficient of $z^d$ has norm exactly one. Hence each top coefficient has unit norm and each successive overlap between output and input lines also has modulus one. By (6), unit norm means the off-diagonal entry of $V$ has modulus one. Hence its diagonal vanishes and the step costs at least $\pi/2$.

The top coefficient of the first pulse in physical time takes the input line $A$ to its orthogonal line $B$, since the whole top coefficient has input line $A$. The next takes $B$ to $A$, and so on by the overlap condition. If $d$ is odd, the leftmost constant unitary has to take $B$ back to $A$ up to phase. It costs at least $\pi/2$. This proves the finite-partition assertion.

## Why taking a limit is delicate

Piecewise constant time averages on fine partitions preserve admissibility. They converge to a measurable drive in $L^1$ in coefficient space, so the propagators converge uniformly in momentum. This does not give exact terminal Laurent polynomials for the approximants. The reduction in Section 4 uses an exact identity, and we have no stability estimate that would extend the finite-partition lower bound to arbitrary measurable drives.

\newpage

# 6. Finite checks

The accompanying checker accepts eight pulse sequences with rational real Laurent coefficients, for $d=1,2,3,4,5,8,13,16$. Some exchanges are split into two unequal rotations using the $3,4,5$ right triangle. It verifies all Laurent coefficients of the endpoint and the exact time $\pi\lceil d/2\rceil$.

For a pulse $V(z)$ the data give a rational point $(c,s)$ on the unit circle in the first quadrant, $c\ge0$, $s>0$. The checks require unitarity, determinant one and constant trace $2c$. Thus
$$
 H=i(V-cI)/s
$$
is Hermitian and traceless, of range at most one, and $H^2=I$ by Cayley–Hamilton. The pulse time is $\arg(c+is)\in(0,\pi/2]$. Its exponential $e^{-itH}$ is exactly $V$. To verify the total time, multiply the rational points, removing a quarter turn each time the accumulated angle reaches $\pi/2$. With the previous remainder in $[0,\pi/2)$ the new angle is below $\pi$, so the sign of the real part suffices to decide. Check both the count and zero final remainder.

A separate numerical calculation exponentiates the real-space generators on rings, checks the cut ranks, compares (2) to a real Gram-matrix calculation for random hoppings, and tests cancellation of two nonconstant dispersions separated by a flat exchange. The programs also test invalid certificates, including an unchanged endpoint with wasted time. These examples check constructions and identities. They do not certify an optimum over arbitrary drives.

## Related work

1. D. Gross, V. Nesme, H. Vogts and R. F. Werner, [Index theory of one dimensional quantum walks and cellular automata](https://arxiv.org/abs/0910.3675v2), Section 6, Propositions 5 and 6.
2. C. Yin, A. Lucas and D. T. Stephen, [Frobenius light cone and the shift unitary](https://arxiv.org/abs/2402.07990v2), Sections 1–2.
3. J. Antezana, G. Larotonda and A. Varela, [Short paths for symmetric norms in the unitary group](https://arxiv.org/abs/1001.0263v2), Theorem 4.7.
4. C. Cedzich, T. Geib and R. F. Werner, [An algorithm to factorize quantum walks into shift and coin operations](https://doi.org/10.1007/s11005-022-01578-3), Letters in Mathematical Physics 112, 85 (2022).

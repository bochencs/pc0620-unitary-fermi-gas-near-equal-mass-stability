# Uniform stability of the two-component contact form for masses near equality

## 1. The result and the idea

Use Lebesgue measure in momentum space and take the single-particle symbols to be $|p|^2$ and $m^{-1}|k|^2$. There is an absolute $0<m_0<1$ such that the unitary Ter-Martirosyan–Skornyakov form is nonnegative for every $N,M\ge1$ and every $m_0\le m\le m_0^{-1}$. We prove this for the charge form explicitly specified below and deduce the assertion for the full form. No assertion about closed realizations is needed.

The proof uses a sum of squares for the equal-mass energy with a cutoff. Its error terms control the variation of a charge in the position of its tagged pair. The key is to test two annihilation equations at nearby points using **two orthogonal orbitals**. This prevents the Pauli projections from hiding the variation. We then estimate the difference of the two kinetic energies by the same sum of squares. No loss proportional to the divergent two-body subtraction is permitted in that estimate.

For context, Moser and Seiringer proved stability in the impurity and two-plus-two cases. The equal-mass charge bound in the November 2026 preprint archived under DOI 10.5281/zenodo.24347779 motivates the use of a spatial resolution, a reciprocal kinetic multiplier and fermionic vacancies here. Goto (2026, arXiv 2612.22150) treats equal masses by lattice spin reflection. Our proof derives its own cutoff estimate, retaining both the annihilation and vacancy errors. The estimates in Sections 3–5 use those errors to handle the change of mass.

## 2. A cutoff inequality

Use the tensor product of two antisymmetric Fock spaces with commuting species. Annihilators are written with their integration coefficients, so
$$
 a_x(f)\Psi=\sqrt N\int e^{ip\cdot x} f(p)\Psi(p,\ldots\,;\,\cdot)\,dp
$$
on a sector with $N$ particles of the first species, with $c_x(f)$ defined for the second in the same way. A star denotes the Hilbert adjoint. We take inner products conjugate linear in the first slot. The canonical anticommutation relations give
$$
 \{a_x(f),a_y(g)^*\}=\int e^{ip\cdot(x-y)} f(p)\overline{g(p)}\,dp,\qquad
 \{a_x(f),a_y(g)\}=0
$$
and likewise for $c$. These follow by antisymmetrizing the added variable in the adjoint. Thus both an annihilator and its adjoint have norm at most $\|f\|$, and for a unit orbital $A$, writing $A$ also for its annihilator, $A^*A$ is an orthogonal projection with $\|A^*A u\|=\|Au\|$.

In particular $1-A^*A=AA^*$ kills the range of $A^*$, since $(A^*)^2=0$.

Let $\Psi$ be a square integrable vector of sector $N,M$. Let $\xi(P)$ have values in sector $N-1,M-1$ and be square integrable with compact support in $P$. Write
$$
 X_x=\int e^{iP\cdot x}\xi(P)\,dP,\qquad d\nu(x)=(2\pi)^{-3}dx .
$$
All norms in $x$ use $\nu$, so this transform is isometric. Take a fixed smooth real radial cutoff $\chi(p)=\chi_0(p/\Lambda)$, with $0\le\chi_0\le1$, equal to one on the unit ball and zero outside the ball of radius two. Assume $\xi$ vanishes for $|P|>\Lambda$.

For a bounded symbol $W(p,k)$ of bounded support define
$$
 I(W)=\sqrt{NM}\int
 \langle \xi(p+k),\,W(p,k)\Psi(p,\cdot\,;\, k,\cdot)\rangle\,dp\,dk .
$$
Write $K_A,K_B$ for expectations in $\Psi$ of the respective sums of $|p|^2\chi(p)^2$ and $|k|^2\chi(k)^2$. Put
$$
 \mathcal E=K_A+K_B-2\operatorname{Re}I(\chi(p)\chi(k))
       +\|\xi\|^2\int\frac{\chi(q)^2}{2|q|^2}\,dq .
$$
We prove the uniform estimates
$$
 \mathcal E\ge0,\qquad |K_A-K_B|\le C\mathcal E.                 \tag{1}
$$
Here and in Sections 2–5 constants are independent of the sector, the cutoff scale and the vectors.

For $s>0$ define
$$
 f_s(p)=\sqrt2\,\chi(p)e^{-s/|p|^2},\qquad g_s(p)=f_s(p)/(2|p|^2).
$$
Values at zero can be set to zero. Define four errors
$$
 e_A=a_x(f_s)\Psi-c_x(g_s)^*X_x,\quad
 e_B=c_x(f_s)\Psi-a_x(g_s)^*X_x,\quad
 v_A=a_x(g_s)X_x,\quad v_B=c_x(g_s)X_x .
$$
Let $\mathcal E_A$ integrate $\|e_A\|^2+\|v_B\|^2$ in $ds\,d\nu(x)$, and $\mathcal E_B$ integrate $\|e_B\|^2+\|v_A\|^2$. Then
$$
 \mathcal E_A+\mathcal E_B=\mathcal E,\qquad
 K_A-K_B=\mathcal E_A-\mathcal E_B+
 2\operatorname{Re}I\left(\chi(p)\chi(k)\frac{|p|^2-|k|^2}{|p|^2+|k|^2}\right).       \tag{2}
$$
Indeed $\int f_s(p)^2ds=\chi(p)^2|p|^2$, $\int g_s(p)^2ds=\chi(p)^2/(4|p|^2)$, and
$\int f_s(p)g_s(k)\,ds=\chi(p)\chi(k)|p|^2/(|p|^2+|k|^2)$. Apply Plancherel and the anticommutators to the squares. The two creation and vacancy terms together give exactly the scalar subtraction in each species. For example,
$$
 \int\langle X_x,c_x(g_s)a_x(f_s)\Psi\rangle\,d\nu(x)
   = I(f_s(p)g_s(k)).
$$
In fact the Fourier coefficient at $P$ of the second slot is the integral in $p$ with $k=P-p$. It is square integrable by Cauchy–Schwarz on the bounded supports. The same calculation holds for any bounded compactly supported orbitals. The unmixed square integrals are finite by the displayed one-variable identities. This justifies integrating mixed products by Cauchy–Schwarz. On the momentum side one can also use Tonelli after taking absolute values, since the time-integrated nonnegative multiplier is bounded with compact support. All the identities apply directly to square integrable vectors. The fraction at the single origin is immaterial.

## 3. A translation estimate for the charge

For a real smooth compactly supported function $h$ on the positive half-line with integral zero form the averages
$$
 F_Q=\int h(t) f_{Q^2t}\,dt=\chi(p)F(p/Q),\quad
 G_Q=\int h(t) g_{Q^2t}\,dt=Q^{-2}\chi(p)G(p/Q),\qquad G(u)=F(u)/(2|u|^2).
$$
Here $F(u)=\sqrt2\int h(t)e^{-t/|u|^2}dt$. It decays at least as $|u|^{-2}$ at large radius and vanishes to all orders at zero. Choose two tests $h_1,h_2$ giving linearly independent profiles on the unit ball, the first with $F>0$ away from zero. For instance take a nonnegative smooth bump supported in $(1,2)$ of integral one, and subtract its translates by 2 and by 4, respectively. The ratio of the resulting profiles is $1+e^{-2/|u|^2}$.

At each $Q\le\Lambda$ subtract from the second test a multiple of the first to make $G_{1,Q},G_{2,Q}$ orthogonal. The coefficients are uniformly bounded. In rescaled variables the Gram matrix for the two original $G$'s with weight $\chi(Qu)^2$ is bounded below by its positive definite part on the unit ball and above by the full unweighted matrix. In particular, writing $F_i,G_i$ for the resulting scaled functions,
$$
 \|F_i\|\le C Q^{3/2},\qquad c Q^{-1/2}\le\|G_i\|\le C Q^{-1/2}.
$$
For $|x-y|\le c_0/Q$, with $c_0>0$ sufficiently small and fixed,
$$
 S_i=\int e^{ip\cdot(y-x)} F_i(p)G_i(p)\,dp\ \ge c Q .           \tag{3}
$$
These coefficients are real by evenness. At zero displacement the bound follows from $F_i=2|p|^2G_i$ and the positive Gram bound on an annulus inside the unit ball. Uniform continuity after scaling follows by domination by fixed integrable products of the original profiles.

Denote by $D_Q(x)$ the sum of norms of the four errors averaged separately with each of the two tests, taking the norm after averaging. We include the original tests as well, and use the original tests alone for $Q>\Lambda$. Then
$$
 \int_0^{∞} Q^2\|D_Q\|_x^2\,\frac{dQ}{Q}\le C\mathcal E.           \tag{4}
$$
Indeed the bounded coefficients reduce this to Cauchy–Schwarz on a fixed interval in $t$ away from zero followed by $s=Q^2t$.

We show that for the pairs in (3)
$$
 \|X_x-X_y\|\le C Q^{1/2}(D_Q(x)+D_Q(y)).                        \tag{5}
$$
For this argument set $C_i=c_x(G_i)/\|G_i\|$, $A_i=a_y(G_i)/\|G_i\|$, and $P_i=1-C_i^*C_i,\ T_i=1-A_i^*A_i$. We know
$$
 \|C_i X_x\|+\|A_i X_y\|\le C Q^{1/2}(D_Q(x)+D_Q(y))=:b .
$$
In what follows enlarge absolute constants as necessary. Compute $c_y(F_j)a_x(F_j)\Psi$ in the two orders, using the averaged $e_A$ at $x$ and the averaged $e_B$ at $y$. The anticommutators yield
$$
 S_j(X_x-X_y)=c_x(G_j)^*c_y(F_j)X_x
       -a_y(G_j)^*a_x(F_j)X_y+R_j,\qquad \|R_j\|\le C Q b .        \tag{6}
$$
The mixed scalar coefficients coincide by (3). More explicitly, denoting the averaged errors by $e_{A,j}, e_{B,j}$, one has
$$
 R_j=a_x(F_j)e_{B,j}(y)-c_y(F_j)e_{A,j}(x).
$$
The remainder bound follows from the annihilator norms.

Take $i=1,j=2$ and apply $T_j C_i$. The second term vanishes. In the first term $C_i$ passes through both operators with two minus signs, by orthogonality. Its norm is therefore bounded by $C Q b$. This gives $\|T_j C_i X_y\|\le Cb$. Here $T_jC_i a_y(G_j)^*=0$ uses the commuting species and the range property of a normalized creator. The discarded part has norm at most $\|A_j X_y\|$, so $\|C_i X_y\|\le Cb$. Interchanging species and points yields $\|A_i X_x\|\le Cb$. Now apply $P_i T_i$ to (6) for $j=i=1$. Both creation terms vanish. The parts of $X_x,X_y$ outside this projection each have norm at most $\|C_i X\|+\|A_i X\|$ for the respective vector $X$. This proves (5). The argument works unchanged on vacuum spectator sectors.

Square (5), integrate in $x$, average $y-x$ over the ball of radius $c_0/Q$, and integrate with $dQ$ up to $\Lambda$. Plancherel and (4) give
$$
 \mathcal D:=\int |P|\,\|\xi(P)\|^2\,dP\le C\mathcal E.           \tag{7}
$$
In detail, for $0<|P|\le\Lambda$ use just $|P|/2\le Q\le |P|$. The ball average of $|e^{iP\cdot(y-x)}-1|^2$ has a positive minimum there by scaling and continuity. We will also use for any $u\in\mathbb R^3$
$$
 \int_0^{∞} Q \|X_{x+u/Q}-X_x\|_x^2\,\frac{dQ}{Q}
 \le C |u|\mathcal D ,                                          \tag{8}
$$
by integrating $\min(4,|P|^2|u|^2/Q^2)$ in $dQ$.

## 4. Annihilating a spectator in a general orbital

Write $d$ for either annihilator $a,c$ in this section. If $W$ is smooth on momentum space supported in a fixed ball, then
$$
 \left(\int_0^{∞} Q^{-2}
  \|d_x(\chi W(\cdot/Q))X_x\|_x^2\,\frac{dQ}{Q}\right)^{1/2}
 \le C \|W\|_{C^8}\mathcal E^{1/2}.                              \tag{9}
$$
The constant can depend on the fixed ball. First suppose the support is in a fixed compact annulus away from zero. Divide $W$ by the unscaled first profile $G$, which is strictly positive there. Write the quotient by Fourier inversion as $\int l(u)e^{iu\cdot p}\,du$, with
$|l(u)|\le C\|W\|_{C^8}(1+|u|)^{-8}$ by integration by parts. Then the annihilation equals
$$
 Q^2\int l(u)\,d_{x+u/Q}(G_{1,Q}) X_x\,du .
$$
Replace $X_x$ by $X_{x+u/Q}$ plus the difference. For the former term the weighted norm is controlled by (4) using translation invariance, including for $Q>\Lambda$. For the latter, $\|G_{1,Q}\|\le C Q^{-1/2}$ at every scale, so (8) and (7) give the bound with a further factor $|u|^{1/2}$ inside the integral of $|l|$. Minkowski's inequality proves (9) on the annulus.

For the ball use a smooth dyadic partition away from its center. Explicitly choose a smooth compactly supported cutoff $\theta=1$ on the ball and near zero, and put $\eta(v)=\theta(v)-\theta(2v)$. Then
$W(v)=\sum_{j\ge0}\eta(2^jv)W(v)$ almost everywhere. The annular profiles $\eta(w)W(2^{-j}w)$ have uniformly controlled derivatives. At scale $Q'=2^{-j}Q$ the norm on the left of (9) pays the factor $2^{-j}$ from $Q^{-1}$. Sum the geometric series. The pointwise orbital limit also follows in square norm by dominated convergence.


## 5. The kinetic difference

We estimate the last term of (2). Use the first original test and write $F,G$ for its unscaled profiles. Choose a smooth compactly supported $\omega$ in $(0,∞)$ with $\int\omega(t)\,dt/t=1$. Put $L=(|v|^2+|w|^2)^{1/2}$ and choose a smooth function $\gamma$ on $[0,1]$ vanishing near zero with $\gamma(t)+\gamma(1-t)=1$. Set
$$
 W(v,w)=\frac{\omega(L)\gamma(|v|^2/L^2)}{F(v)}
               \frac{|v|^2-|w|^2}{L^2},
$$
extended by zero where the cutoffs vanish. This is smooth with compact support because $v$ stays away from zero on the support. We have
$$
 \frac{|p|^2-|k|^2}{|p|^2+|k|^2}
 =\int_0^{∞}\left[F(p/Q)W(p/Q,k/Q)-F(k/Q)W(k/Q,p/Q)\right]\frac{dQ}{Q}. \tag{10}
$$
Each term before subtraction has uniformly bounded absolute integral in $dQ/Q$. Also $W(-w,w)=0$. Fourier inversion in $v$ gives
$$
 W(v,w)=\int e^{iu\cdot(v+w)}W_u(w)\,du,\qquad \int W_u(w)\,du=0 .
$$
The functions $W_u$ are supported in a fixed ball and $\|W_u\|_{C^8}\le C_l(1+|u|)^{-l}$ for every $l$, by differentiating the phase correction and integrating by parts.

Let $F_Q,G_Q$ be the scaled first test and $B_{Q,u}(k)=\chi(k)W_u(k/Q)$. For each $Q$ the corresponding integrand in $I$ from (10), including the two cutoffs, is
$$
 \int du\int d\nu(x)
 \left\langle X_{x-u/Q}-X_x,\,
  c_x(B_{Q,u})a_x(F_Q)\Psi-a_x(B_{Q,u})c_x(F_Q)\Psi\right\rangle .    \tag{11}
$$
This follows by Plancherel, with the subtraction of $X_x$ allowed by the zero integral of $W_u$. At fixed $Q$ the cutoffs, square integrability and rapid decay justify the operations. One may first integrate on a compact scale interval, then use (10) and dominated convergence on the momentum side.

Replace $a_x(F_Q)\Psi$ by $c_x(G_Q)^*X_x$ plus its averaged error and make the symmetric replacement for the other term. The errors contribute in norm at most $C Q^{3/2}\|W_u\|_{C^8}D_Q(x)$ to the second slot. In the two remaining products the scalar anticommutators cancel **exactly**, since the same orbitals occur in both. The remaining norm is bounded by
$$
 C Q^{-1/2}\left(\|c_x(B_{Q,u})X_x\|+\|a_x(B_{Q,u})X_x\|\right).
$$
Writing $Y_{Q,u}(x)$ for the entire second slot of (11), we therefore have
$$
 \int_0^{∞} Q^{-1}\|Y_{Q,u}\|_x^2\,\frac{dQ}Q
 \le C\|W_u\|_{C^8}^2\mathcal E .
$$
Indeed the two squared contributions have scale weights $Q^2$ and $Q^{-2}$, exactly those in (4) and (9). In the reciprocal weight the first slot has norm at most $C |u|^{1/2}\mathcal E^{1/2}$ by (7)–(8). Cauchy–Schwarz and integrability in $u$ bound the absolute integrated expression by $C\mathcal E$. This proves (1).

## 6. Removing the cutoff

Enlarge $C$ in (1) to at least one. Fix
$$
 \delta_0=1/(2C),\qquad m_0=(1-\delta_0)/(1+\delta_0).
$$
For a mass ratio in the asserted interval put
$$
 a=2m/(1+m)=1+\delta,\qquad b=2/(1+m)=1-\delta,\qquad
 \delta=(m-1)/(m+1).
$$
Here $a,b$ denote numbers and no longer operators. Then $|\delta|\le\delta_0$. For $\mu>0$ write
$$
 h_0=\sum |p_i|^2+m^{-1}\sum |k_j|^2,\qquad
 H=a(h_0+\mu)=a\sum |p_i|^2+b\sum |k_j|^2+a\mu .
$$
Since $\mathcal E+\delta(K_A-K_B)\ge\mathcal E/2$ by (1), whenever $\xi$ vanishes outside $|P|\le\Lambda$ we get
$$
 0\le aK_A+bK_B+a\mu\|\Psi\|^2
   -2\operatorname{Re}I(\chi(p)\chi(k))+
    \|\xi\|^2\int\frac{\chi(q)^2}{2|q|^2}\,dq .                    \tag{12}
$$

Use a smooth compactly supported momentum charge $\xi$, separately antisymmetric in its two spectator lists. Denote
$$
 A_{ij}=\xi(p_i+k_j\,;\,p_{\widehat i}\,;\,k_{\widehat j}),\qquad
 S=\sum_{i,j}(-1)^{i+j} A_{ij},\qquad
 \Psi=\frac{S}{\sqrt{NM}\,H}.
$$
Deleted lists retain their order. The vector is antisymmetric in each species by transposing slots and is square integrable since the only unbounded variable in a single summand is the relative momentum of one pair, with inverse quadratic decay.

We compute the limit in (12). Denote by $H_\chi$ the symbol obtained from $H$ by inserting $\chi^2$ in each single kinetic term, leaving $a\mu$ unchanged. The first three terms combine to $\int H_\chi |S|^2/(NM H^2)$. By antisymmetry this equals $\int H_\chi \overline{A_{11}} S/H^2$. The mixed term is $-2\operatorname{Re}\int \chi(p_1)\chi(k_1)\overline{A_{11}} S/H$. For every different second pair, the product of charges restricts all momenta to a compact set. Hence its net contribution tends to minus the corresponding real part with denominator $H$, including the sign in $S$.

For clarity, on functions antisymmetric in the spectator slots, the signed sum is
$$
 S=\left(1-\sum_{i\ge2}\tau^A_{1i}\right)
   \left(1-\sum_{j\ge2}\tau^B_{1j}\right) A_{11},
$$
where $\tau$ swaps variables. This follows by moving the old first variable past the intervening spectators. Within each sum all integrals are equal by conjugating the transposition by spectator permutations, whose signs occur twice. Each representative integral is real by changing variables by its own involution, which preserves $H$ and exchanges the two factors. Thus the nondiagonal limit is
$$
 \int \frac{\overline{A_{11}}}{H}
 \left((N-1)A_{21}+(M-1)A_{12}-(N-1)(M-1)A_{22}\right)\,dp\,dk,    \tag{13}
$$
with nonexistent terms omitted.

For the diagonal term put $P=p_1+k_1,\ p_1=q+bP/2,\ k_1=-q+aP/2$, a unit absolute Jacobian change. Then $H=2|q|^2+D$, where
$$
 D=ab|P|^2/2+a\sum_{i\ge2}|p_i|^2+b\sum_{j\ge2}|k_j|^2+a\mu .
$$
At fixed charge variables the coefficient of $|\xi|^2$ is the integral in $q$ of
$$
 \frac{H_\chi}{H^2}
  -\frac{2\chi(p_1)\chi(k_1)}H+\frac{\chi(q)^2}{2|q|^2}.
$$
Its limit is
$$
 \int\left(\frac1{2|q|^2}-\frac1{2|q|^2+D}\right)dq
 = \frac{2\pi^2}{2^{3/2}}\sqrt D .                               \tag{14}
$$
Here are details excluding a finite cutoff artifact. Replace $H_\chi$ by $\chi(q)^2H$ and the cutoff product by $\chi(q)^2$. The bounded spectator and constant part costs $O(\Lambda^{-1})$ after integration over $|q|\ge\Lambda$. For the pair terms the changes are supported on $\Lambda/2\le |q|\le3\Lambda$ for large $\Lambda$. Expand the cutoff functions about $q$ using evenness to write the second argument as $q-aP/2$. The remainders are $O(\Lambda^{-2})$ uniformly on the compact charge support. The linear terms are odd in $q$ and integrate to zero against the radial denominators and the leading $|q|^2$ in each kinetic numerator. The other parts of the kinetic numerators are $O(\Lambda)$, so together with the linear cutoff differences they cost $O(\Lambda^{-1})$ after division by $H^2$ and integration. The remainders also cost $O(\Lambda^{-1})$. The replaced integrand is $\chi(q)^2D/(2|q|^2(2|q|^2+D))$, dominated by an integrable function uniformly on the compact support since $D$ stays in a compact positive interval. Its limiting radial integral is $2\pi D\int_0^{∞}(2r^2+D)^{-1}dr$, giving (14).

Adding (13) and the integral of (14) against $|\xi|^2$, then multiplying by $a>0$, yields nonnegativity of exactly
$$
 T_\mu(\xi)=
 2\pi^2\left(\frac{m}{1+m}\right)^{3/2}
 \int |\xi|^2
 \sqrt{\frac{|P|^2}{1+m}+\sum_{i\ge2}|p_i|^2+
       m^{-1}\sum_{j\ge2}|k_j|^2+\mu}
 +\int\frac{\overline{A_{11}}}{h_0+\mu}
 \left((N-1)A_{21}+(M-1)A_{12}-(N-1)(M-1)A_{22}\right).
$$
Indeed $D/a$ is the radicand. The first integral uses all charge variables and the second all particle momenta.

## 7. Domain and full form

For fixed positive masses, $\mu,N,M$, the diagonal weight is comparable to the square root of one plus the sum of squared charge variables. Each exchange integral with absolute values is continuous in this weighted square norm in bilinear form. To see this for a shared particle, fix all untouched variables and the total momentum $\Sigma$ of the triple. Use the two exchanged momenta $x,y$ as free variables, the shared one being $\Sigma-x-y$. The arguments are the same charge function of $x$ and of $y$ (pair momentum $\Sigma-x$ or $\Sigma-y$). The denominator is bounded below by $c(|x|^2+|y|^2)$. With weight $w(x)=|x|^{-2}$,
$$
 w(x)^{-1}\int\frac{w(y)}{|x|^2+|y|^2}\,dy=2\pi^2|x|.
$$
Cauchy–Schwarz with reciprocal ratios of the weights gives the desired estimate since the charge weight dominates $|x|$. For two disjoint pairs fix their two total momenta and untouched variables, using the two relative momenta as $x,y$. The same denominator bound holds by the completed squares, and the charge containing the spectator pair controls its relative momentum. Integrating the two weighted squares uses unit Jacobians in each case. This also handles the exchanged ordering of the two totals. No uniformity in the multiplicities is needed for continuity.

Smooth compactly supported momentum charges are dense by cutoff, smoothing and antisymmetrization. The result therefore holds throughout the Fourier image of the stated $H^{1/2}$ charge space. We use momentum variables throughout, so $\xi$ here is the Fourier transform of a position-space charge.

Finally write the physical state as $\psi=\phi_\mu+G_\mu\xi$ with $G_\mu\xi$ given in Fourier space by $S/(h_0+\mu)$. For any $\nu>0$ changing to $\phi_\nu=\phi_\mu+G_\mu\xi-G_\nu\xi$ gives a finite kinetic form. Indeed $G_\mu\xi$ is square integrable by the relative momentum integral, and the difference has one additional resolvent. The value
$$
 \langle\phi_\mu,(h_0+\mu)\phi_\mu\rangle-\mu\|\psi\|^2+NM T_\mu(\xi)
$$
is independent of the parameter. To verify this, the charge calculation above, or subtraction of its absolutely convergent differences, gives
$$
 NM(T_\nu-T_\mu)=(\nu-\mu)\langle G_\mu\xi,G_\nu\xi\rangle .
$$
For the diagonal use the difference of the integrals in (14) after rescaling, and for the exchanges use the transposition identity. The regular part changes by the negative of this quantity by expansion using $(h_0+\nu)(G_\mu-G_\nu)\xi=(\nu-\mu)G_\mu\xi$. These equalities use only the joint kinetic form norm. Hence the physical value is at least $-\nu\|\psi\|^2$ for every $\nu>0$. Letting $\nu$ decrease to zero proves nonnegativity on the given domain.

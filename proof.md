# A transverse instability band for a square lattice

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

Equal contributions as proposers. 18 December 2026. Partial results for review.

An axial line pulse of the one-dimensional Toda equation can be embedded in different two-dimensional systems. The transverse linearization need not be the same. For a scalar exponential square lattice we find growth that is absent from the simple picture suggested by a stable one-dimensional soliton. The repeated transfers between adjacent sites can reverse the sign and increase the amplitude of a perturbation.

**Open question.** Does one continuous threshold with a single minimum separate growth from no growth at all amplitudes, in the precise sense of section 1?

![The curve on the left is an approximation, not the claimed answer. Points come from open-window integrations. Dashed levels on the right are the two analytic limits.](band.png){width=99%}

**Results for review.** For every sufficiently large pulse parameter $\kappa$ the unstable set in $\ell=4\sin^2(q/2)$ is a single interval with edges $12/\kappa+O(\kappa^{-2})$ and $4-15/\kappa+O(\kappa^{-2})$. There is one growing multiplier there, real and negative. Separately, at $\ell=2$ we certify no growing multiplier at $\kappa=12.910$, and growth at $12.911$ and $13$. These last three statements are about the infinite lattice, not extrapolations from the plot.

We do not claim the global threshold, stability to nonlinear perturbations, or any conclusion about a dispersive shock. In particular a sampled minimum near $12.91$ is not a certified first onset.

\newpage

## 1. The line and the question

For $(n,m)\in\mathbb Z^2$ take physical time $t$ and
$$
 \partial_t^2 u_{n,m}=(\Delta_n+\Delta_m)e^{u_{n,m}},\qquad
 \Delta_n f_{n,m}=f_{n+1,m}-2f_{n,m}+f_{n-1,m}                       \tag{1}
$$
and likewise for $m$. This uses the site variable formulation in [1] with $\Phi(u)=e^u-1-u$. For $\kappa>0$ put $s=\sinh\kappa$, $\tau=st$ and
$$
 u_{n,m}(t)=\log(1+s^2\operatorname{sech}^2(\tau-\kappa n)).
$$
This is (8) of [2] after taking the logarithm as there. Indeed, with $f_n=\log\cosh(\tau-\kappa n)$ one has $u=\Delta_n f$ by the addition formula and $\partial_t^2 f_n=e^{u_{n,m}}-1$.

Take a transverse Fourier factor $e^{iqm}$ with $0<q\le\pi$. Put $\ell=4\sin^2(q/2)$, $d=2+\ell$, $b=s^{-2}$, $a_n=b+\operatorname{sech}^2(\tau-\kappa n)$. Denote $\partial_\tau$ by a prime. The longitudinal perturbation satisfies
$$
 w_n''=a_{n-1}w_{n-1}-d a_n w_n+a_{n+1}w_{n+1}.                       \tag{2}
$$
Both spatial directions act on the exponential. Replacing the transverse contribution by $-\ell b w_n$ would change the problem.

On $\ell^2(\mathbb Z;\mathbb C^2)$ evolve the pairs $(w_n,w_n')$ from $-\kappa/2$ to $\kappa/2$ and shift left, $(Lx)_n=x_{n+1}$. Call this relative map $M$. This is one cell of advance, and the shifted evolution repeats exactly. A growing multiplier is an eigenvalue $\mu$ of $M$ with $|\mu|>1$. A constant rescaling of the velocity coordinate is immaterial.

**Question.** Is there a continuous $K:(0,4)\to(0,\infty)$ diverging at both ends, strictly decreasing up to some $\ell_*\in(0,4)$ and strictly increasing thereafter, such that a growing multiplier exists exactly for $0<\ell<4$ and $\kappa>K(\ell)$? This requires no growth at $\ell=4$ and none on the threshold. It does not require predictions for decay on the unit circle.

The line itself and the transverse Fourier modes are not square summable in the transverse direction. The test is spectral, for each real transverse frequency separately. No spatial truncation or artificial period in $n$ is part of it.

## 2. Moving a spectral question to a weighted space

Use the auxiliary norm $\sup_n r^n\max(|w_n|,|w'_n|)$, $1<r<e^{2\kappa}$, and conjugate to ordinary sequence sup norm by multiplying by $r^n$. Write the conjugated map as $M_r$. Scaled velocities may also be used. For the background map $M^0$ replace $a_n$ by $b$. On unweighted square summable pairs its Fourier symbol is the product of a phase and the time-$\kappa$ oscillator matrix with frequency
$$
 \sqrt{b\,[\ell+4\sin^2(\xi/2)]}.
$$
Its powers have norm $O(1+j)$ for power $j\ge0$, allowing also $\ell=0$ by the free-flight limit. The difference $M-M^0$ is compact by Duhamel's formula since the additional diagonal sequence tends to zero uniformly at both infinities over the time cell.

Whenever $\|M_r^0\|<1$, the two eigenvalue tests outside the closed unit disk are equivalent. To check this, the difference $M-M^0$ takes data in either original space to their intersection. In Duhamel's formula evolve first with the full equation, multiply by the decaying diagonal, then use the background evolution. The diagonal decays as $O_\kappa(e^{-2\kappa|n|})$ and the remaining finite-time maps and shifts are bounded in both spaces. Thus for an eigenvector the right side in
$$
 x=(\mu-M^0)^{-1}(M-M^0)x
$$
belongs to both spaces: the inverse Neumann series converges in each norm with the same components. This argument does **not** move a unit-circle eigenvalue between spaces.

Split the conjugated map at site zero into blocks
$$
 M_r=\begin{pmatrix} C&P\\ R&H\end{pmatrix},
 \qquad
 f(z)=\det\!\left[I-zC-z^2P(I-zH)^{-1}R\right].                       \tag{3}
$$
If $\|H\|<1$ the Schur complement is analytic on a neighborhood of the closed unit disk and vanishes in determinant at $|z|<1$ exactly for growing multipliers $\mu=1/z$. The determinant is two by two; $f(0)=1$. We count roots with multiplicity.

## 3. High pulses reduce to scattering on one site

In this section use the unscaled velocity $w'$ and $r=e^{\kappa/4}$. Bounds are uniform for $\ell\in[0,4]$ and even in a fixed small complex neighborhood for the analytic estimates. Write $O_e$ for $O((1+\kappa)^m e^{-\kappa/4})$ with some fixed $m$; such a bound may change by polynomial factors. All assertions here are for sufficiently large $\kappa$.

Keep only the potential at zero, $a_0=\operatorname{sech}^2\tau$, setting all other coefficients and the background to zero. Let $T$ be the transfer for
$$
 w''+d\operatorname{sech}^2\tau\,w=0
$$
across the cell, and let $F(t)=\left(\begin{smallmatrix}1&t\\0&1\end{smallmatrix}\right)$. The transfer on any subinterval is polynomially bounded: conjugating by the free flow gives a coefficient bounded by a constant times $(1+|\tau|)^2\operatorname{sech}^2\tau$, integrable on the line. In particular
$$
 T=F(\kappa/2)\,\mathcal S\,F(\kappa/2)
       +O((1+\kappa)^m e^{-\kappa}),                                \tag{4}
$$
where $\mathcal S$ maps the intercept and slope of the incoming affine asymptote to those of the outgoing one. This follows by bounding the omitted interaction-picture tails. In the unweighted variables the left and right neighbors receive the center signal $(F(\kappa)-T)/d$ since adding $1/d$ times the center displacement to either neighbor gives free flight.

The conjugated evolution before shifting is therefore bounded on every subinterval by $B=O(r(1+\kappa)^m)$. The omitted generator has integrated norm $\eta=O(r(1+\kappa)e^{-\kappa})$: the nearest noncentral potential has size at most $4e^{-\kappa}$ and shifts cost at most $r$. Duhamel iteration bounds the transfer error before shifting by $B^2\eta e^{B\eta}$. After shifting there is a factor $1/r$. For the background alone the same argument against free flight gives $\|M_r^0\|=O_e$.

Only the signal from zero to the right neighbor has its weight amplification canceled by the shift; free motion carries a factor $1/r$, and transfer to the left carries $1/r^2$. Thus
$$
 C=(F(\kappa)-T)/d+O_e,\qquad P,R,H=O_e .
$$
These estimates refer to the operator norms of the indicated blocks, not estimates of individual entries. They justify (3) on $|z|\le2$ and an exponentially accurate quadratic approximation there. Errors are analytic and admit the same kind of bounds on any fixed finite number of derivatives in $z,\ell$ on slightly smaller sets, by Cauchy estimates.

**Scattering constants.** Set $\nu=\sqrt{9/4+\ell}-1/2$, so $\nu(\nu+1)=d$. The real range is $1\le\nu\le2$. Define
$$
 \beta=-2\sin(\pi\nu)/\pi,\qquad
 \alpha=\cos(\pi\nu)-\beta[\gamma_{\rm E}+\psi(\nu+1)]
$$
with Euler's constant and the digamma function. The solution equal to $1+o(1)$ at the left end of the infinite line is the Ferrers function $\mathsf P_\nu(-\tanh\tau)$. Substitution gives Legendre's equation. The connection identity and the expansion of $\mathsf Q_\nu(\tanh\tau)$ at $+\infty$ in [4] give the right asymptote $\alpha+\beta\tau$. Thus the first column of $\mathcal S$ is $(\alpha,\beta)^t$. The Wronskian gives determinant one; time reversal gives $\mathcal S^{-1}=J\mathcal S J$ for $J=\operatorname{diag}(1,-1)$, so both diagonal entries are $\alpha$.

Using (4) and $\det(I-\mathcal S)=2-2\alpha$, we obtain
$$
 f(z,\ell)=1-tz+pz^2+E(z,\ell),\qquad E=O_e,\qquad
 t=\frac{2-2\alpha-\kappa\beta}{d},\quad
 p=\frac{2-2\alpha}{d^2}.                                              \tag{5}
$$
In particular $t=2,p=1$ at zero and $t=p=0$ at four. For real parameters $\beta>0$ in the interior, and
$$
 0\le p\le1-c\ell\quad(0\le\ell\le4)                                  \tag{6}
$$
for some $c>0$. Indeed with $\delta=\nu-1$ one has $0\le\gamma_{\rm E}+\psi(\nu+1)\le3/2$ by the recurrence and positive trigamma series. Thus $0\le2-2\alpha\le4+6\delta$ whereas $d^2=(2+3\delta+\delta^2)^2\ge4+12\delta$ and $\ell\le4\delta$.

## 4. Counting exactly, including the long-wave end

We show that (5) gives a single band for sufficiently large $\kappa$. A uniform additive error by itself does not control arbitrarily small $\ell$.

**Double zero.** At $\ell=0$ the determinant $f(z,0)$ has at least a double zero at $z=1$. Work directly in the weighted space and use the physical phase coordinates $(u,\partial_t u)$. The line at a fixed snapshot, say $\tau=-\kappa/2$, defines a curve $x(\kappa)$ fixed by left shift after the physical time $T_\kappa=\kappa/\sinh\kappa$. Freeze the weight at its value for the parameter under study. The curve and velocity field are differentiable and localized in that space since their tails are bounded by a polynomial in $|n|$ times $e^{-2\kappa|n|}$. Differentiating the relative return identity gives
$$
 (M-I)x'(\kappa)=-T'_\kappa\,\dot x,\qquad (M-I)\dot x=0 ,
$$
where $\dot x$ means physical time translation, not parameter differentiation. Here the first identity uses variation of the return time, the second the same return identity for neighboring time translates. Equivalently differentiate the explicit solutions, avoiding any differentiability assumption on a nonlinear flow over the entire weighted space. Both $T'_\kappa$ and $\dot x$ are nonzero. Passing to scaled velocities at the fixed parameter is a similarity. For a Jordan pair $(M-I)y=x_0$, $(M-I)x_0=0$, the vector $x_0-(z-1)y$ is killed by $I-zM$ to order two. The center component of $x_0$ is nonzero since $\|H\|<1$. Eliminating the complement in (3) therefore gives the asserted order of vanishing of the determinant. In particular $E(z,0)$ has a double zero there as well.

**No nonreal unit crossings.** Take $z=e^{i\theta}$ and suppose $f=0$. Divide by $z$ and take the real part. At $\ell=0$ it is $-2(1-\cos\theta)+O_e(1-\cos\theta)$ by the double zero. Its change is $O((1+\kappa)\ell)$ by (5). Hence any such zero satisfies
$$
 1-\cos\theta\le C(1+\kappa)\ell.
$$
If $\sin\theta\ne0$, the imaginary part divided by $\sin\theta$ reads
$$
 0=p-1+O_e(1-\cos\theta)+O_e(\ell).
$$
In fact $E(z,0)/z=-2(1-\cos\theta)E(z,0)/(z-1)^2$; the quotient is real on the real axis with exponentially small derivative on the disk. Its imaginary part is therefore $O_e|\sin\theta|$. For the change in $E/z$, apply the same derivative estimate to $E(z,\ell)-E(z,0)$ and use $1/z=\bar z$ on the circle. By (6) the identity is impossible for $\ell>0$ and large $\kappa$.

**The two real tests.** At $z=1$ the expression $1+p-t$ is the sum of $\kappa\beta/d$ and a smooth function vanishing at $\ell=0$ and equal to 1 at four. On a fixed small interval near zero, $\beta\ge c_1\ell$ and $E(1,\ell)=O_e\ell$. Near four the smooth part is positive; on the remaining compact interval the positive term grows uniformly. Thus $f(1,\ell)>0$ throughout $0<\ell\le4$.

At $z=-1$,
$$
 f(-1,\ell)=1+(2-2\alpha)(1/d+1/d^2)-\kappa\beta/d+O_e.
$$
It is 4 at zero, $1+O_e$ at four, and negative away from the endpoints for large $\kappa$. The derivatives of $\beta/d$ at the endpoints are $1/3,-1/15$, so the sign changes are unique in fixed sufficiently small end intervals, by derivative control. The roots are
$$
 \ell_-=\frac{12}{\kappa}+O(\kappa^{-2}),\qquad
 \ell_+=4-\frac{15}{\kappa}+O(\kappa^{-2}).                            \tag{7}
$$
The derivative in $z$ at either crossing is $1-p+O_e>0$ by (5), (6) and (7). Starting at $\ell=4$ there are no interior zeros by (5). Continuing toward smaller $\ell$, one simple real root enters at $-1$ and leaves there at the other edge, as given by the sign of $f(-1,\ell)$. The argument principle and the exclusion of all other boundary crossings justify the count. The unique root in the band is real by conjugation, stays negative since $f(0,\ell)=1$, and is simple. Neither edge has an interior root. This proves the large-pulse result.

## 5. Finite amplitudes: bounding the omitted sites

We now set $\ell=2$ ($q=\pi/2$) and use $12.89\le\kappa\le13$, with the three exact inputs below. No unspecified asymptotic constant is used. Give each site the norm $\max(|w|,4|w'|)$ and take weight $r=16$ in section 2. All norm estimates in sections 5–6 are sup norms or induced row-sum norms. Denote by $\widehat M$ the conjugated relative map obtained by setting $a_n=0$ for $|n|\ge2$, leaving the three central coefficients unchanged. The two sites at distance two still receive signals. We prove
$$
 \|M_r-\widehat M\|<10^{-7}.                                          \tag{8}
$$
Use $u_n=16^n w_n$ during the time step. In its equation the coefficient of $a_{n-1}u_{n-1}$ is 16 and that of $a_{n+1}u_{n+1}$ is $1/16$. A free step of length at most 13 has norm $\le4.25$, and an acceleration forcing contributes at most 13 times its integrated absolute value. Direct bounds for the coefficients are
$$
 b<3\cdot10^{-11},\quad \int a_{\pm1}\le X=5.1\cdot10^{-6},\qquad
 \int\sup_{|n|\ge2} a_n\le Y=3.4\cdot10^{-10}.
$$
Indeed use $2e^{-\kappa}+13b$ and $13(4e^{-3\kappa}+b)$ over the cell. The background evolution is a free flight perturbed by a generator of norm at most $4\cdot21 b$. Hence $\|M_r^0\|\le(4.25/16)\exp(4.25\cdot13\cdot84b)<0.27$.

Let $U,N,T$ be the suprema of the scaled site norms throughout the step, respectively for $n=0$, $|n|=1$, and $|n|\ge2$, with initial norm $\le1$.

**Center.** For $u=u_0$, put $f=16a_{-1}u_{-1}+a_1u_1/16$ and use the energy norm
$$
 \mathcal E=(16|u'|^2+(1+64a_0)|u|^2)^{1/2}.
$$
Differentiating the squared norm and substituting $u''+4a_0u=f$ gives
$$
 \mathcal E'\le\left(\frac18+\frac{(64a_0')_+}{2(1+64a_0)}\right)\mathcal E+4|f| .
$$
The $1/8$ follows from $|u u'|\le\mathcal E^2/8$. The inequality is valid by regularization at zero. Unimodality gives an integrating factor bound $e^{13/8}\sqrt{1+64(1+b)}<42$. At the start $a_0<1.1\cdot10^{-5}$, so $42\mathcal E_{\rm initial}<60$. In particular $U\le60+.016N$.

**Neighbors.** For each sign, the combination $u_{\pm1}+16^{\pm1}u_0/4$ eliminates $a_0u_0$ from the acceleration. Its initial norm is at most 5. Its integrated acceleration is at most $(4+4\cdot17)XN+16YT$. The tail itself has integrated forcing bounded per site by $16XN+21YT$. We obtain
$$
 \begin{aligned}
 U&\le60+.016N,\\
 N&\le22+4U+.005N+8\cdot10^{-8}T,\\
 T&\le4.25+.0011N+10^{-7}T .
 \end{aligned}                                                       \tag{9}
$$
In particular $(65,300,5)$ is a strict upper vector. To see this, if the maximum ratio to a proposed upper vector is at least one, apply the nonnegative matrix on the right at that maximizing index, contradicting strict supersolution.

**Differences.** For the full minus the truncated evolution the initial difference is zero. Terms from omitted coefficients can be treated as forcing using $T\le5$ just proved. Thus (9) holds for the suprema of the differences with the same linear part (an overestimate) and constants $0,4\cdot10^{-7},5\cdot10^{-7}$ respectively. The vector $(10^{-8},5\cdot10^{-7},6\cdot10^{-7})$ is a strict upper vector. After the shift divide by 16, proving (8). The script **bounds.py** checks these numerical inequalities with ball arithmetic.

## 6. Finite amplitudes: counting all exterior multipliers

For $\widehat M$, retain the input sites $-2,-1,0,1,2$ during the step. After shifting they produce the five output rows $-3,-2,-1,0,1$. All other rows have only shifted free motion. Let $B$ be the eight-by-eight matrix from the common input and output sites $-2,-1,0,1$. For the center Schur complement the discarded ends make no return contribution: free motion from $n\ge2$ shifts toward the center but those rows receive nothing from it, while the left tail shifts away. Equivalently compare each power in the Neumann expansion in (3). Thus, writing $B_o$ for $B$ with site zero deleted,
$$
 \widehat f(z)=\det(I-zB)/\det(I-z B_o).
$$
For the three inputs, **cell.py** verifies the following block bounds, including the output at $-3$ and the input at 2:
$$
 \|\widehat C\|<1.30,\quad \|\widehat P\|<.28,\quad
 \|\widehat R\|<.50,\quad \|\widehat H\|<.28 .
$$
The remaining free rows have norm at most $4.25/16$.

By (8), on $|z|\le1$ both complementary resolvents have norm at most $1/.70$. The two center Schur matrices have norms at most $2.5$ and differ by less than
$$
 10^{-7}\left(1+\frac{.51+.29}{.70}+
                 \frac{.29\cdot .51}{.70^2}\right)<10^{-6}
$$
by the inverse difference identity. Therefore $|f-\widehat f|<6\cdot10^{-6}$ by multilinearity in the two rows. The same matrix error bound holds when using $C-\mu I-P(H-\mu I)^{-1}R$ for real $|\mu|>1$, by the same estimate with the common $-\mu I$ canceled.

**Zero count.** Write $\det(I-zB)=1+a z+b_2 z^2+\cdots$. The computations enclose $a>0$, $0<b_2<1$, $a^2>4b_2$, and the sum of the absolute higher coefficients below $10^{-7}$. The quadratic has two real negative roots, so its minimum absolute value on $|z|=1$ is $|1+b_2-a|$, by factoring. This exceeds $.000060$. Hence the polynomial and quadratic have identical counts by Rouché, and on the same circle
$$
 |\widehat f|\ge (.000060-10^{-7})/1.28^6>6\cdot10^{-6}.
$$
Here the denominator is bounded by the product over six eigenvalues. A second application gives the same zero count for $f$. At most one quadratic root can be inside, by the product. The sign at $-1$ determines which count occurs.

The intervals below for $\mu$ also use a direct sign change of the real Schur determinant, with each entry widened by $10^{-6}$. The middle column shows rounded values for orientation, the counts use the actual enclosures.
$$
 \begin{array}{r|r|r|c}
 \kappa&1+b_2-a&\text{Exterior count}&\text{Growing multiplier}\\\hline
 12.910& 0.00006206&0&\text{none}\\
 12.911&-0.00009413&1&(-1.0003,-1.00001)\\
 13&-0.013995&1&(-1.018,-1.017)
 \end{array}
$$
This is not a uniform test of the intervening parameters. In particular we have not excluded earlier instability windows.

**Time integration certificate.** On the five sites first use the ordinary unweighted variables $(w,4w')$. Split the cell into 208 equal time steps of length $h=\kappa/208$. In each step expand the fundamental matrix about the left endpoint with initial identity. For the generator coefficients $G_i$ the Taylor recursion is
$$
 T_{m+1}=\frac{1}{m+1}\sum_{i=0}^m G_i T_{m-i}.
$$
Generate $\operatorname{sech}^2 t$ via $4e^{2t}/(1+e^{2t})^2$. In a complex disk of radius $1/4$ about the endpoint its modulus is at most $\sec^2(1/4)$ for any real translate, since $|\cosh(x+iy)|^2=\sinh^2 x+\cos^2 y$. The generator norm is at most $4\cdot6(\sec^2(1/4)+b)<26$. Integration along segments in the disk bounds the fundamental matrix by $e^{6.5}<700$. Widen each entry after degree 32 by
$$
 700(4h)^{33}/(1-4h).
$$
Multiply these step enclosures in time order, then multiply each entry from site $j$ to site $i$ by $16^{i-1-j}$ to include both the spatial weight and the shift. Thus the tiny far-site coefficients are handled without a Taylor remainder in the amplified coordinates.

## 7. Interpretation and limits

The isolated-center estimate for a first real crossing is
$$
 K_{\rm sc}(\ell)=
 \frac{d+(2-2\alpha)(1+1/d)}{\beta},\qquad 0<\ell<4 .
$$
It has a numerical minimum near $(1.99856,12.910391)$. On open windows of 5, 9 and 15 sites we found a nearby candidate minimum at $\kappa\simeq12.91039054$ by local optimization and root finding. We did not search exhaustively for other components. These are results of **compare.py**, not part of the proof. In a separate check of the scattering constants we shot from $-25$ to $25$ at 33 frequencies and compared the intercept and slope with the Ferrers formulas; the largest absolute discrepancy was below $2.4\cdot10^{-13}$.

The unresolved issue is global. For example, an additional bounded interval of growth at one fixed $\ell$ before a stable point would disprove the threshold picture. Conversely a proof would have to rule out other instabilities, including complex multipliers and intermediate amplitudes, and must address the alternating perturbation $q=\pi$. Neither the high-pulse expansion nor the three certified points do this.

## References and problem boundary

1. C. Chong, P. G. Kevrekidis, G. Biondini and W. Reichel, [Traveling and dispersive shock waves in a two-dimensional Fermi-Pasta-Ulam-Tsingou lattice](https://doi.org/10.1016/j.physd.2026.135442); [preprint](https://arxiv.org/pdf/2606.30353v1), (1.6), (1.8), Theorem 2.4 and p. 26. They explicitly raise transverse stability for their line solutions. Their solitary-wave theorem uses (1.2), a polynomial potential. The exponential potential, exact axial family and single-minimum threshold question here are our specialization and formulation, not a claim from that theorem.
2. T. Mizumachi, [Transverse linear stability of line solitons for 2D Toda](https://doi.org/10.1007/s42985-025-00351-0); [preprint](https://arxiv.org/pdf/2505.06768v1), (3), (8), (9). This gives the profile used here. It has continuous transverse coordinate and linear transverse term. Replacing a transverse frequency squared by $\ell$ in that equation would not put the coefficient $e^u$ inside the transverse difference.
3. Y. Yamazaki, [Linear asymptotic stability of line solitary waves in two-dimensional Fermi–Pasta–Ulam lattices](https://arxiv.org/pdf/2612.03489v1), (1), Theorem 2. Its bond model linearizes the transverse force at zero transverse extension along an axial pulse, independently of the pulse. Taking the longitudinal difference of the linearization leaves that transverse coefficient constant.
4. NIST Digital Library of Mathematical Functions: [14.2.1](https://dlmf.nist.gov/14.2.E1), [14.8.1](https://dlmf.nist.gov/14.8.E1), [14.8.3](https://dlmf.nist.gov/14.8.E3), [14.9.10](https://dlmf.nist.gov/14.9.E10); [5.5.2](https://dlmf.nist.gov/5.5.E2), [5.15.1](https://dlmf.nist.gov/5.15.E1). The connection identity here uses order zero.
5. H. Duran, H. Xu, P. G. Kevrekidis and A. Vainchtein, [Unstable dynamics of solitary traveling waves in a lattice with long-range interactions](https://arxiv.org/pdf/2103.07490v1), (11)–(12), for a relative Floquet map in a different lattice.
6. C. Chong and P. G. Kevrekidis, [Dynamics of Nonlinear Lattices](https://arxiv.org/pdf/2408.15837v1), pp. 17–19 for context. Our line is not localized in both dimensions.

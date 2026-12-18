# Exact exponents for quantum state exclusion

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Physics Commons PC-90307 / Partial solution / 18 December 2026

## 1. Results and scope

Given distinct positive definite states $\rho_1,\ldots,\rho_m$
on $\mathbb C^d$, $m\ge3$, $d\ge2$, consider the exclusion error
$$
 P_n=\frac1m\min_{\{M_i\}}\sum_i
               \operatorname{Tr}(M_i\rho_i^{\otimes n}),
 \qquad M_i\ge0,\quad\sum_i M_i=I.
$$
An error means naming the true label. Write $E=\liminf_{n\to\infty} -n^{-1}\ln P_n$.
Problem [1] asks for a single-letter expression for $E$.
We give one under a flag coverage condition, including
noncommuting ensembles in every dimension. We do **not** give
a formula for all inputs.

Put $g_i=(\det\rho_i)^{1/d}$, $g=\min_i g_i$ and $C=-\ln(dg)$.

- We give a fixed-dimensional lower bound for arbitrary inputs.
  Under the coverage condition (5), the exponent is exactly $C$
  and the limit exists. Under strict coverage,
  $P_n\sim c_{n\bmod d}\,n^{-(d^2-1)/2}e^{-nC}$,
  with a convergent series for each positive constant.
- For equally noisy qubit states at the vertices of a regular
  tetrahedron, the exact answer is $-\tfrac12\ln(1-r^2)$ for
  Bloch radius $0<r\le3/5$. At $r=9/10$, as in [1], we obtain
  the **lower bound** $\ln(35/17)$, not exactness.
- For these tetrahedra in the exact range, even the regularized
  measured Chernoff bound is strictly smaller than $E$. We give
  a general criterion for this separation and prove that adaptive
  measurements on disjoint blocks, retaining just classical data,
  lose exponent even for a sufficiently small **linear** block cap.

We use the measured bound of Mishra, Nussbaum and Wilde [2],
the log-Euclidean comparison of Ji et al. [3,4], and Keyl's
covariant estimator [5]. The latter is a measurement, not
an assumption that tomography is optimal for exclusion.

\newpage

## 2. A single-letter bound on general ensembles

For $U$ unitary let $D_{ik}(U)$ be the determinant of the
leading $k$ by $k$ submatrix of $U^*\rho_i U$. Write $x$ for
a decreasing (not necessarily strictly) probability vector with
$x_{d+1}=0$. Use $0\ln0=0$ and put
$$
 L_i(U,x)=\sum_{k=1}^d(x_k-x_{k+1})\ln D_{ik}(U),\quad
 H(x)=-\sum_{k=1}^d x_k\ln x_k .
$$

**Theorem 1.** For all such ensembles,
$$
 E\ \ge\ K:=\min_{U,x}
                  \{-H(x)-\min_i L_i(U,x)\}.                  \tag{1}
$$
In fact the measurement below with the minimum likelihood
decision has limiting exponent $K$.

We recall the needed representation formulas (Schur–Weyl
decomposition, [5, Eqs. (20), (138)–(141)] and [6]). For
partitions $\lambda_1\ge\cdots\ge\lambda_d\ge0$ of $n$,
$\rho_i^{\otimes n}$ is the direct sum of
$\pi_\lambda(\rho_i)\otimes I_{f_\lambda}$, with polynomial
irreducible representation $\pi_\lambda$ of dimension $h_\lambda$.
Set $l_j=\lambda_j+d-j$ and
$V(l)=\prod_{j<k}(l_j-l_k)$. Then
$$
 f_\lambda=\frac{n!\,V(l)}{\prod_j l_j!},\qquad
 h_\lambda=\frac{V(l)}{\prod_{j<k}(k-j)}.                      \tag{2}
$$
Indeed in the Weyl character formula divide the alternant with
exponents $l_j$ by that with exponents $d-j$. Evaluation at all
ones by a limit gives $h_\lambda$ (take variables $e^{(i-1)t}$
and cancel the leading Vandermonde factors as $t\to0$).
Multiplying the character identity for $(\sum_j z_j)^n$ by
the denominator and extracting $\prod_j z_j^{l_j}$ gives
$f_\lambda=n!\det[1/(l_i-d+j)!]$, interpreting negative
factorials as zero reciprocals. Clearing the row factorials leaves
monic falling powers of degrees $d-j$, giving (2).

Measure the partition and use Keyl's highest weight POVM on
the representation space. Its outcome $U$ has **joint** density
with the partition, under label $i$, given by
$$
 f_\lambda h_\lambda\prod_k D_{ik}(U)^{\lambda_k-\lambda_{k+1}}
       =f_\lambda h_\lambda\exp(n L_i(U,\lambda/n)),            \tag{3}
$$
relative to probability Haar measure and counting measure.
Here $\lambda_{d+1}=0$. The factor $h_\lambda$ normalizes
the orbit of the highest weight projector by Schur's lemma.

\newpage

Name a label minimizing (3), breaking ties by index. Integrating
the measurement over the decision regions gives exactly $m$
effects. Its error is the integral and sum of the minimum density
divided by $m$. Uniformly in $\lambda$, (2) and Stirling give
$\ln(f_\lambda h_\lambda)=n H(\lambda/n)+O_d(\ln(n+1))$:
the extra factorial factors and Vandermondes cost only polynomial
factors. There are at most $(n+1)^d$ partitions. This gives
the lower bound on the achieved exponent. Conversely, approximate
a minimizing $x$ by partitions divided by $n$ (round down and
add the deficit one by one to the first entries). A fixed open
neighborhood of a minimizing $U$ has positive Haar measure,
and the objective varies continuously, including at tied
coordinates. Restricting the integral to this neighborhood and
the one partition gives the reverse bound on the achieved
exponent, by shrinking the neighborhood after taking the limit.
This proves (1), without assuming an optimal POVM has this form.

## 3. A sharpness condition

Call the indices in $I_*=\{i:g_i=g\}$ active. The upper bound
of [3, Theorem 15; 4, Theorem 2] is
$$
 \limsup_n -n^{-1}\ln P_n\le
 C^\flat=\min_\tau\max_i D(\tau\|\rho_i)\le C,                 \tag{4}
$$
where $D$ is Umegaki relative entropy and the last inequality
uses $\tau=I/d$. Below we also obtain this last ceiling directly.

Define the flag margin
$$
 \eta=-\max_{U,\,w\in\Delta_{d-1}}
            \min_{i\in I_*}\sum_{k=1}^{d-1} w_k
                     \ln\frac{D_{ik}(U)}{g^k},
 \qquad \Delta_s=\{w\ge0:\textstyle\sum_{k=1}^s w_k=1\}.
$$
The coverage condition is
$$
                         \eta\ge0.                            \tag{5}
$$

**Theorem 2.** Under (5), $E=K=C^\flat=C$ with a limit.
In fact $P_n\le (dg)^n/m$. When $\eta>0$ the sharper
asymptotic in §1 holds.

Indeed, with $w_k$ proportional to the consecutive gaps of
$\lambda$ for $k<d$, (5) gives
$$
 \min_{i\in I_*} \exp(nL_i(U,\lambda/n))
          \le g^n e^{-\eta(\lambda_1-\lambda_d)}.              \tag{6}
$$
If all $d$ parts are equal this is equality. As
$\sum_\lambda f_\lambda h_\lambda=d^n$, (3) proves the
finite bound. Equivalently (1) gives $K\ge C$; use (4).

\newpage

## 4. Polynomial factor and leading constants

Put $p=d(d-1)/2$, $\alpha=p+(d-1)/2$, and
$B_d=d^{p+d/2}(2\pi)^{(1-d)/2}$. For decreasing nonnegative
integer $\nu$ with $\nu_d=0$, write $|\nu|=\sum_j\nu_j$,
$v_\nu=V((\nu_j+d-j)_j)$ and $A_i=\rho_i/g_i$. Define
$$
 e_\nu=\frac1m\min_{\sum_{i\in I_*}N_i=I,\ N_i\ge0}
             \sum_{i\in I_*}\operatorname{Tr}(N_i\pi_\nu(A_i)).
$$
The denominator is $m$, not the number of active labels. For
$\eta>0$, the exact constants in §1 are
$$
 c_s=B_d\sum_{\substack{\nu_d=0\\|\nu|\equiv s\bmod d}}
                          v_\nu e_\nu,\qquad 0\le s<d .       \tag{7}
$$
This series describes the prefactor only. No sequence of
growing programs is needed for the exponent.

To prove this, measure the partition without loss: pinching
does not change any cost and multiplicity spaces can be traced
out using normalized trace. Block decisions are independent.
Write $\lambda=(t,\ldots,t)+\nu$, $t=(n-|\nu|)/d$. Factoring
out the determinant representation to power $t$ gives exactly
$$
 g^{-n} P_n=\sum_{\lambda} f_\lambda e_\nu(n),\quad
 e_\nu(n)=\frac1m\min_{\{N_i\}_{i=1}^m}
    \sum_i (g_i/g)^n \operatorname{Tr}(N_i\pi_\nu(A_i)),      \tag{8}
$$
where the minimum runs over POVMs. For fixed $\nu$, this
tends to $e_\nu$ along the allowed subsequence: setting inactive
effects to zero gives the upper bound, while bounded cost forces
their traces to zero by positive definiteness. Compactness
then proves the lower bound. In particular $e_\nu>0$.
The active-only version of (6) shows
$$
                 e_\nu(n)\le e_\nu\le
                       h_\nu e^{-\eta\nu_1}/m.                \tag{9}
$$

Finally $f_\lambda/v_\nu$ equals $n!/(n+p)!$ times the
multinomial coefficient of $l$ at size $n+p$. By Stirling
this gives
$$
 n^\alpha d^{-n} f_\lambda/v_\nu\ \longrightarrow\ B_d
$$
for fixed $\nu$, since all $l_i=(n+p)/d+O_\nu(1)$.
It is bounded uniformly by a constant depending only on $d$:
the largest multinomial coefficient occurs at balanced counts.
There are at most $(1+q)^d$ shapes at $\nu_1=q$ and both
$v_\nu,h_\nu$ grow at most polynomially in $q$. Equation (9)
therefore supplies a summable majorant. Extending by zero for
$|\nu|>n$, dominated convergence proves (7). Every residue
contains a shape, for example $(s,0,\ldots,0)$.
This last single term also gives a lower bound of order
$n^{-\alpha}(dg)^n$ for any ensemble, even if (5) fails.

\newpage

## 5. Qubits and the tetrahedron

Take equally noisy pure qubit directions:
$\rho_i=(I+r v_i\cdot\sigma)/2$, with unit vectors
$v_i\in\mathbb R^3$, Pauli matrices $\sigma$ and $0<r<1$.
Put
$$
 t=\min_{|u|=1}\max_i(-u\cdot v_i),\quad
 q=(1-rt)/2,\quad g=\sqrt{1-r^2}/2,\quad
 L=\max(0,\ln(q/g)).
$$
Here $D_{i1}=(1+ru\cdot v_i)/2$ as the first flag vector
ranges over Bloch directions $u$. Therefore
$$
 \eta=\ln(g/q),\qquad K=C-\ln\cosh L.                         \tag{10}
$$
Indeed the maximization of $H+\min_i L_i$ first picks $q$,
then maximizes binary entropy plus $(2x_1-1)\ln(q/g)+\ln g$
on $1/2\le x_1\le1$. The maximum is $\ln(2g\cosh L)$.
Thus (5) holds precisely when $t\ge r/(1+\sqrt{1-r^2})$.

For the four vertices of a regular tetrahedron, $t=1/3$.
They sum to zero and $v_i\cdot v_j=-1/3$ for $i\ne j$.
The convex hull contains the centered ball of radius $1/3$
by its four face equations $v_i\cdot y\ge-1/3$, with equality
in the support bound at a face normal. Hence
$$
       E=-\tfrac12\ln(1-r^2)\qquad(0<r\le3/5).
$$
In the open range the prefactor is of order $n^{-3/2}$;
we make no such assertion at equality. For every radius the
largest pairwise quantum Chernoff divergence is
$$
        -\ln\big((1+2\sqrt{1-r^2})/3\big).
$$
Indeed a unitary rotation exchanges a given pair, so symmetry
and log convexity of the Chernoff trace (a positive sum of
exponentials by spectral expansion) give the minimum at $1/2$.
Same-sign eigenvector squared overlaps are $1/3$ and
opposite-sign overlaps $2/3$, yielding the formula. It is
strictly below $C$.

At $r=9/10$, $q=7/20$ and $g^2=19/400$, so (10) gives
$K=-\ln(q+g^2/q)=\ln(35/17)>0.722$, compared with the
pair rate below $0.472$ and the ceiling $C$ above $0.830$.
This is the tetrahedral test of [1]. By contrast, for any
coplanar trine centered at zero $t=0$ and (10) gives zero.
The bound need not even match a pair test.

\newpage

## 6. Strict examples in every dimension

In the real Hilbert space of traceless Hermitian matrices take
a regular simplex $H_1,\ldots,H_{d^2}$ of Hilbert–Schmidt
unit vectors. Such a simplex is obtained by projecting coordinate
vectors off the all-ones line in $\mathbb R^{d^2}$ and
normalizing. It contains a centered ball of radius $1/(d^2-1)$
by its face equations.

Choose $z>d$ sufficiently close to $d$, and $t_i>0$ with
$\operatorname{Tr}e^{t_i H_i}=z$. These numbers exist uniquely:
the trace is strictly convex with derivative zero at zero and
diverges at positive infinity. Use
$$
    \rho_i=e^{t_i H_i}/z,\qquad
       \max_i t_i<1/(\sqrt{2}\,d(d^2-1)).
$$
The smallness requirement holds as $z\downarrow d$. The states
are distinct and $g_i=1/z$ for all $i$.

For an orthogonal projection $P$ of rank $k$, writing the
compression in any orthonormal basis of its range gives
$$
 \ln\det\big(Pe^{tH_i}P\big|_{\mathrm{ran}\,P}\big)
                    \le t\operatorname{Tr}(PH_i)+kt^2/2 .
$$
Indeed use Hadamard's inequality. Each log diagonal entry as a
function of $t$ has second derivative the tilted variance of
an eigenvalue in $[-1,1]$, at most one.

For a flag $U$ let $P_k$ project onto the first $k$ columns.
For any weights as in (5) define
$$
          T=\sum_{k<d}w_k(P_k-kI/d).
$$
Its extreme eigenvalues differ by one, so $\|T\|_2\ge1/\sqrt2$
in Hilbert–Schmidt norm. Choose $i$ with
$\operatorname{Tr}(TH_i)\le-1/(\sqrt2(d^2-1))$ by the ball
inclusion. The weighted sum in (5) is then at most
$$
                 -\frac{t_i}{\sqrt2(d^2-1)}+dt_i^2/2<0 .
$$
Thus coverage is strict. The logarithms modulo scalars span
all traceless Hermitian matrices, so the states have no
nontrivial common reducing subspace. They also have the
measurement separation proved next.

\newpage

## 7. A ceiling for the regularized measured bound

Write
$$
 R=\sup_{k\ge1,\,M}\frac1k\, C_{\rm cl}
                  \big(M(\rho_1^{\otimes k}),\ldots,M(\rho_m^{\otimes k})\big),
 \quad C_{\rm cl}(p)=-\ln\min_{s\in\Delta_m}
                        \sum_y\prod_i p_i(y)^{s_i}.
$$
Here $M$ is a finite-outcome POVM. This is the regularized
measured lower bound of [2, Theorem 18], so $R\le E$.
An arbitrary single POVM on $n$ copies followed by a decision
is a different task: $R$ takes a **classical Chernoff exponent**
after the measurement, not its one-shot error.

Call a weight vector $s$ commuting balanced if it is supported
on active indices with pairwise commuting states and
$\sum_i s_i\log A_i=0$, for $A_i=\rho_i/g_i$ as in §4.

**Theorem 3.** For arbitrary ensembles, $R\le C$, with equality
if and only if commuting balanced weights exist. In particular,
under (5) and in their absence we have $R<E$. This includes
the tetrahedral exact range and every simplex in §6.

We give a single-letter upper bound on $R$. For a positive
definite matrix tuple $B$ and weights $s$ write
$$
                 F(s,B)=\operatorname{Tr}\exp\sum_i s_i\log B_i .
$$
For $B=\rho$ and each pair $i,j$, merge weight
$b=\min(s_i,s_j)$ from each of them into weight $2b$ on
$$
 G_{ij}=\rho_i^{1/2}(\rho_i^{-1/2}\rho_j\rho_i^{-1/2})^{1/2}
                   \rho_i^{1/2}.
$$
Keep all other weights, including the residuals $s_i-b,s_j-b$.
Let $F_{ij}(s)$ denote $F$ after this merge. Then
$$
 R\le B_*:=-\ln\min_{s\in\Delta_m}\max
       \{F(s,\rho),\,\max_{i<j} F_{ij}(s)\}\le C.              \tag{11}
$$
The matrices after merging need not have trace one.
The last inequality follows by arithmetic-geometric mean
on eigenvalues: $F(s,\rho)\ge d\prod_i g_i^{s_i}\ge dg$.

\newpage

**Proof of (11).** For any tuple $B$, omit zero effects and
put $p_i(y)=\operatorname{Tr} M_y B_i^{\otimes k}$. We have
$$
                 \sum_y\prod_i p_i(y)^{s_i}\ge F(s,B)^k.      \tag{12}
$$
Indeed take $\tau=\exp(\sum_i s_i\log B_i)/F(s,B)$ and
$q=M(\tau^{\otimes k})$. Data processing of relative entropy
under measurement gives
$$
 -\ln\sum_y\prod_i p_i(y)^{s_i}\le
    \sum_i s_i D(q\|p_i)\le k\sum_i s_i D(\tau\|B_i)
                                      =-k\ln F(s,B).
$$
The first inequality is nonnegativity of relative entropy to
the normalized geometric product. Both comparisons for
unnormalized second arguments follow by subtracting the log
of their trace or mass after normalizing.

Writing $X=\rho_i^{\otimes k},Y=\rho_j^{\otimes k}$ and
$Z=G_{ij}^{\otimes k}$ gives $ZX^{-1}Z=Y$.
Cauchy–Schwarz on $X^{1/2}M_y^{1/2}$ and
$X^{-1/2}ZM_y^{1/2}$ gives
$$
          \operatorname{Tr}(M_y Z)
               \le\sqrt{\operatorname{Tr}(M_y X)\operatorname{Tr}(M_y Y)} .
$$
Thus the original classical coefficient at $s$ is at least
each merged coefficient. Apply (12) before and after merging,
then minimize over $s$ to obtain (11). This works uniformly
in both $k$ and $M$.

**Rigidity of the merge.** For positive definite $A,B$ let
$G$ be their geometric mean as above. Then
$$
       2\log G=\log A+\log B\quad\Longrightarrow\quad AB=BA.  \tag{13}
$$
Indeed if the equality holds, put $X=-\log A$ and
$Y=\log A+\log B$. Then
$\operatorname{Tr}e^Xe^Y=\operatorname{Tr}A^{-1}G^2
=\operatorname{Tr}B=\operatorname{Tr}e^{X+Y}$. Yet
$$
 \operatorname{Tr}e^{X+Y}\le
 \operatorname{Tr}(e^{X/2}e^{Y/2})^2\le
 \operatorname{Tr}e^Xe^Y .
$$
The first inequality is the Araki–Lieb–Thirring bound [7,
Eq. (3)] with inputs $e^{X/2},e^{Y/2}$, $q=2$ and parameter
tending to zero (Lie product formula). The difference in the
second is half the squared Hilbert–Schmidt norm of
$[e^{X/2},e^{Y/2}]$. Thus $X,Y$ commute, proving (13).

\newpage

**Equality case.** Suppose $R=C$. The minimum in (11) is
attained by continuity, so at a minimizing $s$ all terms
are at most $dg$. The unmerged arithmetic-geometric mean
bound forces $s$ to be supported on $I_*$ and
$\sum s_i\log\rho_i=(\ln g)I$. But
$\det G_{ij}=\sqrt{\det\rho_i\det\rho_j}$. Hence the same
arithmetic-geometric mean bound holds after every merge, and
equality forces the new weighted log sum to be the same scalar
matrix. For each pair with $b>0$ this implies (13), proving
commuting balance.

Conversely, for commuting balanced weights measure one copy
in a simultaneous eigenbasis of the supported states. At each
outcome the weighted geometric product is $g$, so $R\ge C$.
This completes Theorem 3. In the tetrahedron there is no
commuting pair and no scalar state. In §6 the only linear
relation between the simplex vertices is proportional to their
sum, so balance requires every vertex. They cannot all commute.

## 8. Adaptive measurements on disjoint blocks

Consider protocols that consume the $n$ copies in disjoint
blocks. Conditional on the classical history, a protocol chooses
the next block size $k$ and performs a finite-outcome joint POVM
on those fresh copies. It retains only classical information
between blocks. We may pad unused copies with trivial measurements.
Randomized strategies need not be considered separately: condition
on the independent random seed.

**Theorem 4.** If (5) holds and there are no commuting balanced
weights, there exist $\delta,\epsilon>0$ such that every such
protocol whose blocks have size at most $\delta n$ has error
at least
$$
                    \frac1{2m}e^{-n(C-\epsilon)} .             \tag{14}
$$
For block sizes uniformly $o(n)$ its upper error exponent
is at most $R$. Thus even allowing adaptive choices and
increasing block sizes in this regime does not attain the
optimal exponent. We make no restriction claim about protocols
carrying quantum memory across blocks.

For a fixed menu of classical channels the related adaptive
exclusion result is [3, Theorem 29]. We include the proof for
the growing block cap and arbitrary history-dependent POVMs.

\newpage

At each history write $p_i$ for the next outcome laws,
deleting identically zero outcomes. They are strictly positive
by full rank. Use the reference distribution $q$ proportional
to $\prod_i p_i^{s_i}$ with $s$ minimizing the classical
coefficient. Then
$$
                     D(q\|p_i)\le C_{\rm cl}(p)\le kR .
$$
Indeed the one-sided derivative of the log coefficient
toward vertex $i$ is
$\mathbb E_q[\ln p_i-\sum_j s_j\ln p_j]\ge0$.
This proves the first inequality, and the second is the
definition of $R$.

Let $a=\min_i\lambda_{\min}(\rho_i)$, $L_0=2\ln(1/a)$.
At each outcome all ratios of the $p_i$ lie between $a^k$
and $a^{-k}$ by comparison with the trace of the POVM effect.
The same bounds apply to the unnormalized geometric product
divided by any $p_i$, and hence to the normalizer. Therefore
$|\ln(q/p_i)|\le k L_0$.

Running these reference distributions down the finite tree
gives a transcript law $Q$; let $P^{(i)}$ be the transcript
law for label $i$. Under $Q$, $\ln(Q/P^{(i)})$ is a sum of
conditional log ratios. Its predictable part is at most $nR$
pathwise. The centered sum has second moment at most
$L_0^2 n k_{\max}$, using orthogonality of the martingale
differences (pad to $n$ steps with zeros) and
$\sum k^2\le n k_{\max}$. For any $u>0$, simultaneously for
all labels,
$$
 \ln(Q/P^{(i)})\le n(R+u)
   \quad\text{except on a set of }Q\text{-mass}\le
                 \frac{m L_0^2 k_{\max}}{n u^2}.
$$
On the good set the true law corresponding to whichever label
is named thus contributes at least $e^{-n(R+u)}Q$ to the sum
of error probabilities. For (14) take
$u=\epsilon=(C-R)/2>0$ and $\delta=u^2/(2mL_0^2)$.
For sublinear caps take any fixed $u>0$, then send it to zero.

The proof separates two uses of collective measurements:
estimating a flag on all copies with an exclusion decision,
and first producing classical data in smaller disjoint blocks.
No reduction to binary discrimination is used for the exact
class.

\newpage

## References

1. Q. Qian, [Physics Commons PC-90307, proposal #2943](https://github.com/OpenRSI-Foundation/physics-commons/issues/2943) and [calibration script](https://github.com/QingyunQian/OpenProblemHunter/blob/50ffd7acec190a02f4d8d46ae61e3d440b2b9e3d/proposals/quantum-state-exclusion-error-exponent/verify.py).

2. H. K. Mishra, M. Nussbaum and M. M. Wilde, [On the optimal error exponents for classical and quantum antidistinguishability](https://arxiv.org/pdf/2309.03723v2), Theorems 6, 12 and 18 and §5.2.

3. K. Ji, H. K. Mishra, M. Mosonyi and M. M. Wilde, [Barycentric Bounds on the Error Exponents of Quantum Hypothesis Exclusion](https://arxiv.org/pdf/2407.13728v4), Theorems 15 and 29, Remark 21, §VI.B.

4. K. Ji, H. K. Mishra, M. Mosonyi and M. M. Wilde, [Converse bounds for quantum hypothesis exclusion: A divergence-radius approach](https://arxiv.org/pdf/2501.09712v2), Theorem 2.

5. M. Keyl, [Quantum state estimation and large deviations](https://arxiv.org/pdf/quant-ph/0412053v2), Theorem 3.2 and Eqs. (20), (26), (138)–(141).

6. M. Keyl and R. F. Werner, [Estimating the spectrum of a density operator](https://arxiv.org/pdf/quant-ph/0102027v1), Schur–Weyl setup and Eqs. (8)–(11).

7. D. Sutter, M. Berta and M. Tomamichel, [Multivariate Trace Inequalities](https://arxiv.org/pdf/1604.03023v3), Eq. (3).

8. Z. He, [A four-dimensional quantum state exclusion exponent strictly between two Chernoff bounds](https://doi.org/10.5281/zenodo.24803634), [DataCite abstract](https://api.datacite.org/dois/10.5281/zenodo.24803634) only.

**Comparison.** The example reported in [8] uses a common
classical flag (a direct sum) to obtain a rate strictly between
two bounds. Our flags are nested subspaces from the measurement
in [5]. The examples of §§5–6 are irreducible, attain the
log-Euclidean ceiling in the stated range and separate it from
the regularized measured bound. We do not use the result of
[8] in any proof.

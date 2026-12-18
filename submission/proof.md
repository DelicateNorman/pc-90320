# A strict one-mode improvement over the positive Gaussian rate for displacement noise

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Physics Commons PC-90320 / Partial solution / 18 December 2026

## 1. Result and conventions

Write $\xi=\sigma^2$ for the variance of **each** random quadrature
shift in [1]. We take $[Q,P]=i$, vacuum variances $1/2$ and
$D(x,p)=\exp(i(pQ-xP))$. The channel is the average conjugation
by $D(x,p)$ with independent real $x,p\sim N(0,\xi)$.
Entropies are in bits. Write
$$
 L(\xi)=-\log_2(e\xi),\qquad L_{\rm HW}(\sigma)=[L(\sigma^2)]_+ .
$$

**Theorem.** For every
$$
 \boxed{\quad 8^{-1/4}<\sigma\le e^{-1/2}
       \quad\text{or equivalently}\quad 1/\sqrt8<\xi\le 1/e \quad}
$$
there is a single-mode finite-energy state with
$I_c(\rho,\mathcal N_\sigma)>L_{\rm HW}(\sigma)$. In particular the
capacity is strictly above the **positive** multimode Gaussian
ceiling throughout the open interval. An explicit choice at
$9/25\le \xi\le1/e$ gives a uniform gain greater than
$5\cdot10^{-64}$ bits at mean photon number $10^{70}$.
This bound is intended to certify the sign, not practical performance.
The states can be arbitrarily close in trace distance to a thermal
state of the same mean energy, with energy allowed to depend on the
desired closeness.

This resolves the question of a strict improvement below the Gaussian
zero-rate point. It does **not** evaluate the exact intermediate
capacity, show that $1/\sqrt8$ is a transition, or give a sharp rate
near antidegradability.


**Prior bounds and idea.** The thermal formula is due to Holevo
and Werner [2]. The multimode Gaussian optimum is from Mele et al.
[3, Supplement, Corollary S5]; their low-noise result and [4,
Corollary 2(c)] apply through $\xi=(\sqrt7-1)/12$. Non-Gaussian
positive rates at or above $1/e$ in variance are known [3,5,6].
A positive rate at a larger noise already implies some strict
improvement to the left by monotonicity and continuity of $L$.
For example the $0.00309$ lower bound at $\xi=0.37$ in [3,
Supplement V] transfers to $\xi>2^{-0.00309}/e$ up to $0.37$.
That observation does not reach $\xi=0.36$, where $L>0.031$.

We split a thermal state into two states using a sine modulation of
its displacement distribution. We want the environment to learn
**more** about this label than the receiver: the difference is exactly
the coherent information gain of the two branches on average. The
receiver sees a frequency $k$ through classical smoothing, giving an
information cost of order at most $\exp(-\xi k^2)$ in the large-energy
limit. On the complementary output, interference of two displacement
bands separated by $k$ gives information on the scale
$k^{-1}\exp(-k^2/(8\xi))$. No series expansion of the channel
entropy in the modulation strength is needed. In particular, the
construction is not a fixed polynomial perturbation of a thermal
characteristic function of the type considered in [7]; the modulation
period is fixed while the width of the thermal state grows.


## 2. The two states

Let $\varphi_v$ denote the centered real normal density of **variance**
$v$. Fix $k>0$, $0<\eta\le1$ and a pure squeezed vacuum $S_s$
with position and momentum variances $s$ and $1/(4s)$, respectively.
Choose $N$ large enough that
$$
 A=N+1/2-s>0,\qquad B=N+1/2-1/(4s)>0 .
$$
For the equiprobable bit $b=\pm1$ take the density operator
$$
 \rho_b=\int \varphi_A(q)\varphi_B(r)\,[1+b\eta\sin(kq)]\,
      D(q,r) S_s D(q,r)^\dagger\,dq\,dr .                   \tag{1}
$$
The density weights are nonnegative and integrate to one by oddness.
The sine changes neither raw second moment, so each branch has
mean photon number $N$ by $\hat n=(Q^2+P^2-1)/2$. Their average
is precisely the centered thermal state $\theta_N$: Gaussian
displacements add the indicated variances. In particular
$\|\rho_b-\theta_N\|_1/2\le\eta/2$.

Denote the receiver and complementary Holevo informations of this
binary ensemble by $\chi_{\rm rec},\chi_{\rm env}$. All output
entropies are finite: the receiver has mean energy $N+\xi$, the
input entropy is bounded by thermal entropy and the complementary
entropy equals that of receiver plus an input reference, bounded
by their entropy sum. Linearity and the definition of Holevo
information give
$$
 \tfrac12\sum_b I_c(\rho_b)
       = I_c(\theta_N)+\chi_{\rm env}-\chi_{\rm rec}.         \tag{2}
$$
The two terms on the left are equal: parity interchanges the inputs
and commutes with the channel up to output parity. Applying parity
also on the input half of a purification therefore leaves both
entropies unchanged. Each state separately achieves (2); the bit
is a proof device, not shared randomness or a side channel.


## 3. What the receiver can learn

For a uniform bit write $J(m)=1-h_2((1+m)/2)$. For $|m|\le1$,
$$
 \frac{m^2}{2\ln2}\le J(m)\le m^2.
$$
Indeed the expansion is $\sum_{j\ge1}m^{2j}/[(2j)(2j-1)\ln2]$,
with positive coefficients summing to one. For a classical
observation, mutual information equals the expected $J$ of the
posterior bit mean.

The receiver output can be prepared from the noisy displacement
labels $q+x,r+p$ by displacing the **same** seed. The second
label is independent of the first and of the bit. Thus data
processing bounds $\chi_{\rm rec}$ by $I(b:q+x)$. Under the average
law, $q$ given $q+x=u$ is Gaussian with mean $Au/(A+\xi)$ and
variance $A\xi/(A+\xi)$. The conditional mean of the bit is
$$
 m(u)=\eta \exp[-k^2 A\xi/(2(A+\xi))]\sin(kAu/(A+\xi)).
$$
Averaging its square and using that the mean of $\sin^2$ on a
centered Gaussian is at most $1/2$, we obtain
$$
 \chi_{\rm rec}\le \frac{\eta^2}{2}\exp[-k^2 A\xi/(A+\xi)].    \tag{3}
$$
This bounds even an optimal quantum receiver. It does not identify
Holevo information with the result of a homodyne measurement.


## 4. A three-outcome environment measurement

Use the Stinespring isometry into vector-valued
$L^2(\mathbb R^2,dx\,dp)$
$$
 (W\psi)(x,p)=\sqrt{\varphi_\xi(x)\varphi_\xi(p)}\,D(x,p)\psi .
$$
It is isometric by normalization and tracing out the label space
gives the specified random displacements. Fix $0<w<k/2$. Pair
the two disjoint label bands $p=v-k/2$ and $p=v+k/2$ for $|v|\le w$
and common $x$. Identifying their direct sum with two-component
functions of $(x,v)$, apply the pointwise unitary
$$
 (f_-,f_+)\longmapsto
 2^{-1/2}(f_- -i e^{-ikx/2}f_+,\ f_-+i e^{-ikx/2}f_+).
$$
Read only the output port $d=\pm1$ (first port $+1$), with a third
outcome for outside the bands. This is a bounded projective
measurement on the label space, not conditioning on a zero-measure
event.

To see the interference term, in the position representation
$D(x,p)\psi(u)=e^{ip(u-x/2)}\psi(u-x)$, so
$$
 D(x,v-k/2)^\dagger D(x,v+k/2)=e^{ikx/2}e^{ikQ}.
$$
The phase correction leaves the imaginary part of the position
characteristic function. By (1) it is
$$
 \operatorname{Tr}(\rho_b\sin(kQ))
  = b\,\frac{\eta}{2}\, e^{-s k^2/2}(1-e^{-2Ak^2})=:b\,m_0 .
$$
These formulas for the output probabilities can be computed first
on pure vectors by taking squared norms and then averaged, avoiding
any pointwise trace-kernel assumptions.


Put
$$
 U=\int_{-w}^w\varphi_\xi(v)\,dv,\qquad
 W_0=\int_{-w}^w\varphi_\xi(v)\cosh(kv/(2\xi))\,dv .
$$
The geometric mean of the two band densities is
$e^{-k^2/(8\xi)}\varphi_\xi(v)$, and their arithmetic mean adds
the factor $\cosh(kv/(2\xi))$. Hence
$$
 \Pr(d|b)=e^{-k^2/(8\xi)}(W_0+db\,m_0 U).
$$
The outside probability $1-2e^{-k^2/(8\xi)}W_0$ does not depend
on $b$.


Data processing in the opposite role to §3 gives the lower bound
$$
 \begin{aligned}
 \chi_{\rm env}
 &\ge 2e^{-k^2/(8\xi)} W_0\,J(m_0 U/W_0)\\
 &\ge \frac{\eta^2 e^{-k^2/(8\xi)-sk^2}(1-e^{-2Ak^2})^2}
              {4\ln2\,\cosh(kw/(2\xi))}
       \frac{2w}{\sqrt{2\pi\xi}}\,e^{-w^2/(2\xi)}
   =:\eta^2 E(k,s,w,A,\xi).
 \end{aligned}\tag{4}
$$
We used $W_0\le U\cosh(kw/(2\xi))$ and bounded the density in $U$
by its minimum. The probability of entering the bands appears
**once**, not squared, since we retain both the port and erasure
outcomes.

## 5. Strict improvement

The thermal coherent information tends to $L(\xi)$ as $N\to\infty$
[2]. In (3)–(4) choose $s=k^{-4}$, $w=2\xi/k$ and $k>2\sqrt\xi$.
At fixed $k,\xi,\eta$ take the limit of the **bounds** as $N$ grows.
After dividing by $\eta^2$, the receiver bound tends to
$e^{-\xi k^2}/2$, while the environmental lower bound tends to
$$
 E_\infty=\frac{\sqrt{\xi}}{\sqrt{2\pi}\ln2\,\cosh(1)}
 \frac{1}{k}\exp\left[-\frac{k^2}{8\xi}-\frac{1+2\xi}{k^2}\right].
$$
Their ratio (environment over receiver) tends to infinity as
$k\to\infty$ whenever $\xi>1/(8\xi)$. Choose a **fixed** $k$ giving
strictly positive difference, then choose a sufficiently large
finite $N$. Equation (2) now gives the asserted strict improvement
for either sign whenever $L(\xi)\ge0$.


Equivalently the capacity in the question is bounded below by
$$
 L(\xi)+\sup_{k>2\sqrt\xi}\big[E_\infty-\tfrac12 e^{-\xi k^2}\big]
                                                               \tag{5}
$$
by taking $\eta=1$. Each finite-energy value lower bounds capacity
by using the same input on each copy; the outer energy supremum
permits taking limits of these lower bounds. This does not exchange
a limit with an energy-constrained optimization. For arbitrarily
small trace perturbations fix any $\eta>0$ first, keeping the
factor $\eta^2$ in (2)–(4). No claim at the left endpoint follows
from this exponent comparison.

## 6. An explicit finite-energy certificate

For completeness, the thermal state rate at finite $N$ is
$$
 I_c(\theta_N)=g(N+\xi)-g(u_+)-g(u_-),\qquad
 u_\pm=\frac{\sqrt{(1+\xi)^2+4N\xi}-1\pm\xi}{2},
$$
where $g(x)=(x+1)\log_2(x+1)-x\log_2 x$, by [2, Eqs. (5.48)–(5.50)].
Since $g(x)=\log_2 e+\int_0^1\log_2(x+t)\,dt$, monotonicity
and Jensen sandwich it between $\log_2(ex)$ and
$\log_2(e(x+1/2))$ for $x>0$. Thus
$$
 I_c(\theta_N)\ge L(\xi)-
 \log_2\left(\frac{N\xi+(1+2\xi)/4}{\xi(N+\xi)}\right)
 \ge L(\xi)-4/N                                              \tag{6}
$$
for $9/25\le\xi\le1/e$: bound the ratio by
$1+(1+2\xi)/(4\xi N)$ and use $\ln2>1/2$.


Take $\eta=1$, $k=20$, $s=k^{-4}$, $w=2\xi/k$ and $N=10^{70}$.
Throughout this interval $A>N$, $\xi\le1/e<1/2$,
$\sqrt{2\pi\xi}<2$, $\ln2<1$, $\cosh(1)<2$,
$1-e^{-2Ak^2}>99/100$ and $w\ge9/250$.
Also $k^2/(8\xi)+(1+2\xi)/k^2\le1250/9+1/200$.
In (3) we have $k^2 A\xi/(A+\xi)>144-1/100$.
Consequently (2)–(4) and (6) give
$$
 I_c(\rho_+)-L(\xi)>
 \frac{9}{250}\frac{(99/100)^2}{8}\,e^{-(1250/9+1/200)}
    -\tfrac12 e^{-(144-1/100)}-4\cdot10^{-70}
 >5\cdot10^{-64}.                                         \tag{7}
$$
The last comparison uses rational arithmetic only. For $0<x<144$,
bound $e^x$ below by its series through order 600 and above by
adding the first omitted term divided by $1-x/602$. Invert and
use the adverse endpoints as in the supplied script. Thus the sign
does not depend on subtracting nearly equal floating-point entropies.
The witness is specified by a continuous mixture, not by truncating
a $10^{70}$-photon state in a small Fock basis.


## Sources

1. Qingyun Qian, [PC-90320, problem and baseline checker](https://github.com/OpenRSI-Foundation/physics-commons/issues/3030).
2. A. S. Holevo and R. F. Werner, [Evaluating Capacities of Bosonic Gaussian Channels](https://arxiv.org/abs/quant-ph/9912067), §V.
3. F. A. Mele, G. Catalano, M. Fanizza, V. Giovannetti and L. Lami, [Bosonic Quantum Communication beyond the Thermal Threshold](https://arxiv.org/abs/2607.27449v4), Supplement, Corollary S5, §V and Theorem S12.
4. S. Pirandola, [Exact quantum capacities of low-noise bosonic Gaussian channels](https://arxiv.org/abs/2612.25094), Corollary 2(c).
5. M. Lin, [Tighter bounds on the quantum capacity of the additive Gaussian noise channel](https://arxiv.org/abs/2612.04887), squeezed cat codes and Table S1.
6. Y. Yu, [Positive private capacity of thermal attenuators and additive Gaussian noise channels beyond the known quantum-capacity thresholds](https://doi.org/10.5281/zenodo.24908064), Theorem C, finite quantum witnesses.
7. X.-y. Chen, [Perturbational approach to the possible quantum capacity of additive Gaussian quantum channel](https://arxiv.org/abs/0709.2047), polynomial perturbation setup.

Xinglang Zhang and Zhiqing Cui: equal solver contributions (50% each),
supervision and computational resources. OpenAI Codex
(gpt-6.3-astra xhigh) assisted with research, proof, code and writing.

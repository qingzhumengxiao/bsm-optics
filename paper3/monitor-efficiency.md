# Missed photons at the filter monitors

**Working note to Paper 3 · YuYangSun**

How should the source distribute the required attenuation if a photon at a rejection port may go undetected? Here the input photons, storage and all primary herald counts are still ideal. Only the vacuum monitors on the reflected outputs of the $B$ filters have independent inefficiency $1-\eta$, with no dark counts. The controllers can share the herald counts before operating the filters. This restricted calculation isolates one type of false herald. It does not predict the total fidelity of a device.

## The signal from the four-output measurement

Use the ring with $n$ sites and $r=1/3$ in [the working paper](main.pdf). After correcting phases, each accepted primary record with $d$ double occupations has relative amplitudes

$$
1:\sqrt{3^d}:1
$$

on the three orthogonal branches $A,B,C$. Under the reference measure given by the $A$ branch, the weight at $d$ is $w_d=\binom nd(1/4)^d(3/4)^{n-d}$. This distribution must be weighted by $2+3^d$ to describe primary records before filtering.

Apply power transmissions $T_1,\ldots,T_n$ to the $B$ rails. To preserve the full ideal success probability and equalize the branches on true no-loss events, take $\prod_i T_i=3^{-d}$. The $A,C$ rails are untouched. For a $B$ photon, either transmission or reflection with a missed count produces no detector click. Therefore the total $B$ weight compatible with the observed vacuum report is

$$
W_d=3^d\prod_{i=1}^n\big[1-\eta+\eta T_i\big].
$$

The fully transmitted $B$ weight is one. The other $W_d-1$ units describe events with missing photons. They are orthogonal to the target. The probability of the true state is unchanged by monitor inefficiency in this model. The apparent herald rate increases. Averaging the unnormalized contributions gives

$$
P_{\rm true}=3(8/81)^n,\qquad
P_{\rm flag}=(8/81)^n\big(2+\sum_d w_d W_d\big),
\qquad F=P_{\rm true}/P_{\rm flag}.
$$

Here $F$ is the target overlap of the conditional state, using the squared-fidelity convention.

## Optimal transmission allocation at fixed ideal success

Set $x_i=-\ln T_i$. For $0<\eta<1$ the function $f(x)=\ln(1-\eta+\eta e^{-x})$ satisfies

$$
 f''(x)=\frac{\eta(1-\eta)e^{-x}}{(1-\eta+\eta e^{-x})^2}>0 .
$$

At fixed $\sum_i x_i=d\ln 3$, Jensen's inequality gives a unique minimum of $W_d$ at equal transmissions. If only $m$ of the $n$ rails can be filtered, use $T_i=3^{-d/m}$ on these rails and unity on the rest. Then

$$
 W_d^{(m)}=\left[\eta+(1-\eta)3^{d/m}\right]^m .
$$

Spreading the correction over all available monitors minimizes false flags within this class. This does require communication about the total $d$ and tunable taps. The local policy of the main paper uses one fixed transmission $1/3$ at each double site and unity elsewhere. For that policy $W_d=(3-2\eta)^d$ and $\sum_d w_d W_d=[1+(1-\eta)/2]^n$.

| Filter monitor efficiency | One variable filter | Local double-site filters | Four equally adjusted filters |
|---|---:|---:|---:|
| 90% | 88.0734% | 93.2979% | 94.9968% |
| 95% | 93.6585% | 96.6553% | 97.5630% |
| 99% | 98.6639% | 99.3328% | 99.5232% |
| 100% | 100% | 100% | 100% |

Entries are conditional fidelities for four sites. Even a perfect vacuum monitor cannot repair errors at the primary counters. A primary counter that undercounts three photons as two can invalidate the three-branch argument itself. With exactly twelve incident photons, perfect subsequent photon counting and no dark counts, a lost $B$ photon can also be rejected later by the total photon count. Such a retrospective rejection does not supply an advance guarantee.

Run `python -B monitor.py` to reproduce the table. The script enumerates all transmitted and reflected photon subsets and all undetected reflections. These checks validate the formulas on the listed cases. The general allocation result follows from convexity.

The analysis and verification software were developed with assistance from OpenAI Codex.

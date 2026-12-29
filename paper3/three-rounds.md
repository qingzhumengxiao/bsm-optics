# Three rounds of interruptible extraction

Supplement to [Paper 3](main.pdf) · YuYangSun

This note records an idealized variant of the four-station source. The manuscript fixes the amount of light sent into the herald modes before their sequential analysis. Here the controller can also stop the extraction itself. The change requires fast switching, storage of the retained modes and synchronization of the four outputs. There is no claim of optimality for this variant.

## Local operations

Use the same three-mode Fourier interferometers as in the paper. Station $i$ taps $a_i$ and $c_{i-1}$, with the indices taken cyclically. Each active round extracts one quarter of the original power from each arm. The successive tap fractions relative to the remaining power are $1/4$, $1/3$ and $1/2$.

Before the first detection use $H$ on the two tapped modes. After a single detection use $H\,\mathrm{diag}(1,i)$ for later rounds, where the imaginary unit in the second matrix gives a quarter-turn phase.

$$
H=\frac{1}{\sqrt 2}\begin{pmatrix}1&1\\1&-1\end{pmatrix}.
$$

Read both outputs each round. Stop that station after the second detection. Reject counts above two, a split of one photon at each output in the same round, or fewer than two detections by the end of the third round.

Let $j$ be the stopping round and $r_j=1-j/4$. Assign signs $+1,-1$ to the two outputs. The first detection has sign $\sigma$ and the second has sign $\tau$.

- For two detections in the same round and output, set the $B_i$ power transmission to $r_j$ and multiply its amplitude by the phase $-\sigma$.
- For detections in different rounds, set that transmission to $2r_j$. Apply $-(\sigma-i\tau)/\sqrt{2}$ to $B_i$ and $-i\sigma\tau$ to $C_{i-1}$ as phase factors.

Require vacuum in every filter rejection port. All four stations must pass.

## Counting accepted histories

On the normalized local input with one photon in each tapped arm, each accepted sign record has weight $1/32$ before the filter. The last column includes the transmission of the retained $B_i$ mode.

| Detection rounds | Sign records | Remaining power | $B_i$ transmission | Weight |
| --- | ---: | ---: | ---: | ---: |
| 1, 1 | 2 | 3/4 | 3/4 | 3/64 |
| 2, 2 | 2 | 1/2 | 1/2 | 2/64 |
| 3, 3 | 2 | 1/4 | 1/4 | 1/64 |
| 1, 2 | 4 | 1/2 | 1 | 8/64 |
| 1, 3 | 4 | 1/4 | 1/2 | 4/64 |
| 2, 3 | 4 | 1/4 | 1/2 | 4/64 |
| Total | 18 | | | 11/32 |

The all-$B$ branch has source weight $(1/3)^4$. The corrected all-$A$ and all-$C$ branches each contribute the same weight. With all twelve single photons ready and ideal counting, the resulting preparation probability is

$$
P=3\left(\frac{11}{32\cdot 3}\right)^4
 =\frac{14641}{28311552}\approx 0.051714\%.
$$

This calculation excludes switching losses, waiting losses and source readiness. It gives no estimate of the event rate on a particular chip.

# The plough: de Bruijn–Newman and a cone on the critical line

*Note, 2 December 2026, from a conversation with Jay. RH material stays in `rh/`, apart from canon (Jay, 25 November).
This note gives the established theorems, the KS reading, and the two questions that would turn the picture into
mathematics. Nothing here is claimed as progress on RH.*

## Jay's picture

Slide a cone up the critical line, along the advance. Its shape forces anything off the line onto it, like a snow
plough in reverse: to pass through the apex, where the two edges meet, a zero has to be on the line.

## What is proved

**The heat-flow family.**
- Riemann's $\Xi(z) = \xi(\tfrac12 + iz)$ is the Fourier transform of a kernel built from the theta function:
  $$\Phi(u) = \sum_{n\ge1}\big(2\pi^2n^4e^{9u} - 3\pi n^2e^{5u}\big)\exp(-\pi n^2e^{4u}).$$
- Deform it with a Gaussian in $u$:
  $$H_t(z) = \int_0^\infty e^{tu^2}\,\Phi(u)\cos(zu)\,du, \qquad H_0(z) = \tfrac18\,\Xi(z/2).$$
- $\partial_tH_t = -\partial_z^2H_t$, so $t$ is a heat-flow time. $\Phi$ decays super-exponentially, so $H_t$ exists for
  every real $t$.
- In this variable the critical strip is $\lvert\mathrm{Im}\,z\rvert < 1$, and RH says the zeros of $H_0$ are real.

**De Bruijn (1950): the plough.**
- If every zero of $H_{t_0}$ lies in $\lvert\mathrm{Im}\,z\rvert \le \Delta$, then for $t > t_0$ every zero of $H_t$ lies in
  $$\lvert\mathrm{Im}\,z\rvert \le \sqrt{\max\big(\Delta^2 - 2(t - t_0),\,0\big)} .$$
- The allowed band closes along a sideways parabola and pinches onto the real line at $t = t_0 + \Delta^2/2$.
- From the critical strip ($\Delta = 1$ at $t_0 = 0$): every zero of $H_t$ is real for $t \ge 1/2$.

**The zeros' dynamics.** Under the flow, the zeros move as a repulsive Calogero-type system. A conjugate pair off the
axis is drawn together until it collides on the real line, and then the two separate along it (Csordas, Smith and
Varga 1994). This is the plough's mechanism, zero by zero.

**Newman (1976) and Rodgers–Tao (2020): where $\zeta$ sits.**
- There is a constant $\Lambda$ such that $H_t$ has only real zeros exactly when $t \ge \Lambda$. RH is $\Lambda \le 0$.
- Newman conjectured $\Lambda \ge 0$: "the Riemann hypothesis, if true, is only barely so". Rodgers and Tao proved it.
- Polymath 15 has $\Lambda \le 0.22$.
- So **RH is equivalent to $\Lambda = 0$: $\zeta$ sits exactly at the apex of the plough.** It is not inside a
  comfortable region. Any mechanism that forces the zeros onto the line must act at exactly $t = 0$ and has no slack.

**Up the line: a plough for almost all zeros.**
- Bohr–Landau (1914): for any $\varepsilon > 0$, all but a vanishing proportion of zeros lie within $\varepsilon$ of the line.
- Selberg sharpened this to within $\Phi(t)/\log t$, for any $\Phi \to \infty$.
- So a funnel that narrows relative to height, sliding up the line, is a theorem for almost all zeros. It is not a
  theorem for every zero.

## The KS reading

- **$u$ is log-scale, and the zero's height is a frequency along it.** $\Phi$ is a function of $u$ through the theta
  variable $e^{4u}$. $\Xi$ is its Fourier transform in $u$, so the ordinate of a zero is the frequency conjugate to
  log-scale.
- **On the concentric stack, log-radius $u = \ln a$ is the advance** (the cylinder time, §4a.2). So "sliding up the
  critical line" is moving up in frequency along the advance. This is the dilation picture of Berry–Keating and Connes
  (zeros as the spectrum of the generator of dilations), with the dilation being the leaf's growth.
- **$t$ is a Gaussian in the advance's log-radius.** Canon reads the Gaussian as the measure and the stage operator's
  heat trace, which carries Riemann's $\Gamma$ (L17), and has the explicit formula on the stack (§44), Pólya's operator
  (§69.4), and rows 52–54.
- **The arrow.** The heat flow and the advance run one way, and the plough closes in the forward direction.

## The two questions

1. **What fixes $t = 0$?** Does KS's measure on the stack produce $\Phi$ with no extra Gaussian in $u$? And what would a
   nonzero $t$ be physically: a Gaussian smearing of the advance in log-radius, or a change of the wall's width? If the
   measure fixes $t = 0$ exactly, $\zeta$'s place at the apex is a statement about KS's measure.
2. **Does the forward-only advance supply the positivity that holds exactly for $t \ge 0$?**
   - The flow exists for $t < 0$, and Rodgers–Tao show non-real zeros there, so well-posedness alone cannot do it.
   - What is needed is a positivity on the stack, reflection positivity or one of its relatives, that puts $H_0$ in
     the Laguerre–Pólya class.
   - Known characterisations of that class:
     - the Jensen polynomials are hyperbolic in every degree (Pólya 1927; Griffin, Ono, Rolen and Zagier 2019, for
       large degree);
     - the Turán inequalities.
   - The target is to match one of these to a positivity KS's advance provides.

## Scripts to write

1. $H_0(z) = \Xi(z/2)/8$ numerically, and the first zeros of $H_t$ for $t \in [-0.1, 0.5]$. Off-axis collisions for
   $t < 0$ appear near Lehmer pairs at large height, not among the low zeros.
2. De Bruijn's band: start from an artificial off-axis pair and check $\lvert\mathrm{Im}\,z\rvert^2 \le \Delta^2 - 2t$.
3. On the stack: write the measure's Gaussian in $u = \ln a$ and read off which $t$ it gives.

## References

- de Bruijn, Duke Math. J. 17 (1950) 197.
- Newman, Proc. Amer. Math. Soc. 61 (1976) 245.
- Csordas, Smith and Varga, Constr. Approx. 10 (1994) 107.
- Rodgers and Tao, Forum Math. Pi 8 (2020) e6, arXiv:1801.05914.
- Polymath, Res. Math. Sci. 6 (2019) 31.
- Bohr and Landau, C. R. Acad. Sci. Paris 158 (1914) 106.
- Selberg, Skr. Norske Vid. Akad. Oslo (1942).
- Pólya, Math.-fys. Medd. 7 (1927).
- Griffin, Ono, Rolen and Zagier, PNAS 116 (2019) 11103.
- Berry and Keating, SIAM Rev. 41 (1999) 236.
- Connes, Selecta Math. 5 (1999) 29.

# Resolution limit of the streamline method (the paper's former Appendix B)

Dropped from the paper on 2026-12-07 at the author's request ("it seems excessive"); kept here with its findings.
It derives the axisymmetric stability of a uniform lattice of streamlines under self-gravity and pressure
(X(phi), Eqn. B1, the lattice limit R < 2), the viscous overstability growth rate on the lattice (theory O1-O7,
`notes/sympy/viscous_overstability.py`; P6-P7 in `notes/sympy/ring_pressure.py`), tests it with the seeded
epicyclic waves of `tests/overstability/` (diagnostics `tests/overstability_analysis.py`, notebook
`tests/overstability/overstability.ipynb`), and describes the numerical sawtooth (m ~ N_t/2), an open problem.

- Figures: `paper/figures/zigzag.py` (zigzag.pdf) and `paper/figures/overstability.py` (overstability.pdf).
- The overstability is parked for a follow-up paper (2026-12-25): `overstability_followup.md` has its results and how to resume.
- Numbers: the `\os...` macros were in `paper/numbers/overstability.tex`, now in git at `842ed3e`.
- The paper keeps only the lattice self-gravity X(k Delta) (now stated in Appendix E, for its wavenumber comparison;
  the derivation is `notes/numerics/bending_restoring_force.md`) and a one-clause description of the sawtooth in Section 4.3.

Findings, in brief: a cold lattice is axisymmetrically stable for R = 2 pi^2 G sigma/(kappa^2 Delta) < 2 (a viscous one
with nu_b = nu_s needs R < 2/7); at the grid scale self-gravity is half the continuum's and pressure and the viscous
fluxes vanish on the zigzag; the measured overstability growth rates agree with O7 to within about 1% for shear or
bulk viscosity alone and a few percent with both; the sawtooth grows even without ring gravity, its onset varies
non-monotonically with N_t, and it is presumably seeded by the 3-point Lagrange interpolation in longitude.

The appendix's LaTeX as it stood (it uses the paper's macros and labels):

```latex
\section{Resolution limit of the streamline method}
\label{sec:appendix_zigzag}
\setcounter{equation}{0}

%draft (2026-10-18); equations are sympy-checked P6, P7 in notes/sympy/ring_pressure.py
A streamline model represents a continuous ring by $N_r$ streamlines spaced $\Delta$ apart, and
that discreteness sets which wavelengths of the ring's response it can follow. This appendix
derives the axisymmetric stability of a uniform lattice of circular streamlines under the
self-gravity and pressure accelerations of \code{epi\_int\_lite} \citep{HS13, H25}, and compares it
with the continuum Toomre criterion.

Each streamline of linear density $\lambda$ exerts the acceleration $2G\lambda/d$ of a straight
wire on a particle a distance $d$ away \citep{HS13}. The pressure $p = c^2\sigma$ acts through
the surface density $\sigma_j = 2\lambda/(r_{j+1} - r_{j-1})$ of streamline $j$ and the central
difference $A_j = -(p_{j+1} - p_{j-1})/2\lambda$, which tends to $-\sigma^{-1}\partial p/\partial r$
as $\Delta \rightarrow 0$. Displace the streamlines radially by $\xi_j = \xi\cos(j\phi)$ where
$\phi = k\Delta$ and $k$ is the radial wavenumber, so that $0 < \phi \le \pi$; $\phi = \pi$ is
the shortest wave the lattice can carry, the zigzag $\xi_j = (-1)^j\xi$ of
Fig.~\ref{fig:zigzag}a. Linearizing in $\xi$, the streamlines at $j = \pm n$ add
$4G\lambda(1 - \cos n\phi)\xi/(n\Delta)^2$ to the acceleration of streamline 0, and summing over
$n$ with $\sigma = \lambda/\Delta$ gives
\begin{equation}
    \label{eqn:zigzag_X}
    X(\phi) = \frac{4G\sigma}{\Delta}\sum_{n=1}^\infty\frac{1 - \cos n\phi}{n^2}
            = \frac{4G\sigma}{\Delta}\left(\frac{\pi\phi}{2} - \frac{\phi^2}{4}\right),
\end{equation}
while pressure contributes
\begin{equation}
    \label{eqn:zigzag_p}
    \omega_p^2(\phi) = \left(\frac{c}{\Delta}\right)^2\sin^2\phi,
\end{equation}
so that each mode oscillates at the frequency
\begin{equation}
    \label{eqn:zigzag_disp}
    \omega^2 = \kappa^2 - X(\phi) + \omega_p^2(\phi).
\end{equation}
For $\phi \ll 1$ these recover the continuum terms $X \rightarrow 2\pi G\sigma k$ and
$\omega_p^2 \rightarrow c^2k^2$, and Eqn.\ (\ref{eqn:zigzag_disp}) becomes the dispersion relation
of a pressure-supported self-gravitating sheet, which is stable at all $k$ when
$Q = c\kappa/\pi G\sigma \ge 1$ \citep{T64, BT87}. At the grid scale the lattice departs from
the continuum in two ways (Fig.~\ref{fig:zigzag}b). Self-gravity peaks at
$X(\pi) = \pi^2G\sigma/\Delta$, half the continuum value $2\pi G\sigma k$ at $k = \pi/\Delta$.
And pressure vanishes there: in the zigzag, streamlines $j \pm 1$ move together, so
$r_{j+1} - r_{j-1}$ and hence $\sigma_j$ and $p_j$ do not change. The viscous fluxes of
\cite{HS13}, which are differenced in the same way, likewise exert no force on the zigzag.

A cold continuum disk ($c = 0$) is unstable to all wavelengths shorter than
$\lambda_{\rm crit} = 4\pi^2G\sigma/\kappa^2$, and the lattice hides these: by
Eqn.\ (\ref{eqn:zigzag_X}) a cold lattice is axisymmetrically stable as long as
\begin{equation}
    \label{eqn:zigzag_R}
    {\cal R} \equiv \frac{\lambda_{\rm crit}}{2\Delta} = \frac{2\pi^2G\sigma}{\kappa^2\Delta}
    \simeq \frac{\pi G m_r N_r}{\kappa^2a(\Delta a)^2} < 2,
\end{equation}
where $2\Delta$ is the shortest resolved wavelength, and the last form is for a ringlet of mass
$m_r$, semimajor axis $a$ and width $\Delta a$, with $\sigma \simeq m_r/2\pi a\Delta a$ and
$\Delta \simeq \Delta a/N_r$. Adding streamlines to a given ringlet raises ${\cal R}$ in
proportion to $N_r$.

%O1-O5 and O7, sympy-checked in notes/sympy/viscous_overstability.py
A viscous ringlet must also avoid the viscous overstability, the growth of axisymmetric epicyclic
oscillations that viscous stresses drive when the shear stress rises steeply enough with surface
density \citep{ST95, LR95, SSS01, S01, LO06, LO08}. For a cold ringlet with kinematic shear
and bulk viscosities $\nu_s$ and $\nu_b$ that do not depend on $\sigma$, as in \code{epi\_int\_lite}, a
mode with oscillation frequency $\omega \simeq \kappa(1 - x)^{1/2}$ grows to first order in the
viscosities at the rate
\begin{equation}
    \label{eqn:overstability}
    \gamma = -\frac{K}{2}\left[\nu_b + \frac{\nu_{\rm eff} - \nu_b - 4x\nu_s/3}{1 - x}\right],
\end{equation}
where $K = k^2$ and $x = 2\pi G\sigma k/\kappa^2$ in the continuum, and $\nu_{\rm eff}$ is the density wave's
effective viscosity, Eqn.\ (\ref{eqn:dw_nueff}); Appendix \ref{sec:appendix_viscous} derives both. In a Keplerian
ring, $\kappa = \Omega$, this is $\gamma = K[\nu_s(4x + 2) - 3\nu_b(1 - x)]/6(1 - x)$. Without self-gravity ($x = 0$)
that ringlet is stable when $\nu_b > 2\nu_s/3$, the onset found by \cite{ST95} and \cite{LSS17} for a
viscosity independent of $\sigma$, while self-gravity is destabilizing \citep{LSS17}: a mode is
stable only for $x < (3\nu_b - 2\nu_s)/(4\nu_s + 3\nu_b)$, which is $1/7$ for $\nu_b = \nu_s$ and
$0.4$ for $\nu_b = 2\nu_s$. The streamline lattice follows Eqn.\ (\ref{eqn:overstability}) with the
grid's versions of both terms: $K = \sin^2\phi/\Delta^2$, from the code's central differences of the
viscous stresses, and $x = X(\phi)/\kappa^2$. Both stresses vanish at the zigzag, $\phi = \pi$, where
self-gravity is strongest, $X(\pi)/\kappa^2 = {\cal R}/2$; so a viscous lattice is stable at every
wavelength when ${\cal R} < 2/7$ for $\nu_b = \nu_s$, or ${\cal R} < 4/5$ for $\nu_b = 2\nu_s$, more
stringent than Eqn.\ (\ref{eqn:zigzag_R}). Since $K\nu \sim \nu/\Delta^2$, an overstable lattice's
modes grow faster the more streamlines it has.

%tests/overstability (overstability.ipynb tests 14-15); numbers by tools/paper_numbers.py; figure by figures/overstability.py
Simulations confirm Eqn.\ (\ref{eqn:overstability}) on the lattice. The ring of Appendix \ref{sec:density_ring},
without the satellite and with \osNstreamlines\ streamlines, starts with one small axisymmetric epicyclic wave of
lattice wavenumber $\phi = \osPhiOne$, $\osPhiTwo$ or $\osPhiThree$: streamline $j$ is displaced radially by $\xi_0\cos j\phi$, at
fixed angular momentum, and given the radial velocity $\kappa\xi_0\sin j\phi$, with $\xi_0 = \osSeedSmall\,\Delta$ for
waves that grow and $\osSeedLarge\,\Delta$ for those that decay. Five mixes of viscosity are run for \osOrbits\ orbits:
shear viscosity alone, $\nu_s = \osNu$, with and without ring gravity; bulk viscosity alone, $\nu_b = \osNu$; and
$\nu_s = \osNu$ with $\nu_b = \nu_s$ (for \osOrbitsLong\ orbits, as its waves decay slowly) or $\nu_b = 2\nu_s$.
Because $\kappa$ falls outward, the wave winds up, its wavenumber rising by $1.5\kappa t/r$. So the growth rate is
measured locally: each streamline's amplitude is $|\xi_j - iv_{r,j}/\omega|$, where $\xi_j$ and $v_{r,j}$ are its mean
radial displacement and velocity less those of the same run without the wave, and $\gamma$ is fitted to the median
amplitude over the ring's middle \osWindowPercent\%, while $\phi$ is the slope of the amplitudes' phase against $j$.
Equation (\ref{eqn:overstability}) is evaluated at that $\phi$, with $K = \sin^2\phi/\Delta^2$ and $x = X(\phi)/\kappa^2$.

Figure \ref{fig:overstab} shows the measured rates. With shear viscosity alone every wave grows, at rates within
\osShearPercent\% of Eqn.\ (\ref{eqn:overstability}); without ring gravity the rate is $\osSZeroTwo$--$\osSZeroOne\,K\nu_s$,
against $-\nu_{\rm eff}/2 = \osSZeroTheory\,\nu_s$ from Eqn.\ (\ref{eqn:dw_nueff}), which a Keplerian ring's $K\nu_s/3$
would miss by \osKeplerPercent\%. With bulk viscosity alone every wave decays at $K\nu_b/2$ to within \osBulkPercent\%.
With both, the measured rates are within \osDPercent\% of Eqn.\ (\ref{eqn:overstability}) for $\nu_b = 2\nu_s$ and
\osAPercent\% for $\nu_b = \nu_s$, whose $\gamma$ is the small difference of the two viscosities' contributions; in
units of $K\nu_s$ all the rates are within \osMaxDiff\ of Eqn.\ (\ref{eqn:overstability}), the mixed ones damping
slightly faster than the sum of the separate viscosities' rates, for reasons not found. Self-gravity's destabilizing
effect shows in the $\nu_b = \nu_s$ runs repeated with \osNstreamlinesHigh\ streamlines and $\nu_s = \nu_b =
\osNuHigh$, which keeps $K\nu$ the same: their waves have $x = \osAHxOne$, \osAHxTwo\ and \osAHxThree, on either side
of the onset $x = \osOnset$ of Eqn.\ (\ref{eqn:overstability}), and the first decays while the other two grow, as
predicted, at \osAHRatioTwo\ and \osAHRatioThree\ times the predicted rates.

\begin{figure*}
\centering
\includegraphics[width=0.85\textwidth]{figures/overstability.pdf}
\caption{Growth rates $\gamma$ of axisymmetric epicyclic waves seeded in the viscous ring of
Appendix \ref{sec:density_ring}, in units of $K\nu$ ($K = \sin^2\phi/\Delta^2$, $\nu = \nu_s$, or $\nu_b$ for bulk
viscosity alone), vs.\ the self-gravity $x = X(\phi)/\kappa^2$ at each wave's lattice wavenumber $\phi = \osPhiOne$,
$\osPhiTwo$ or $\osPhiThree$ (dots; squares without ring gravity, triangles with \osNstreamlinesHigh\ streamlines), and
Eqn.\ (\ref{eqn:overstability}) (dashed). Waves above zero grow.}
\label{fig:overstab}
\end{figure*}

That limit matters because a ringlet's self-gravity must be strong enough to resist the
differential precession due to $J_2$. Across a ringlet of width $\Delta a$, $J_2$ drives a
differential precession $\propto J_2(R_p/a)^2\Omega_a\Delta a/a$, while for a small nonlinearity
parameter the ringlet's self-gravity drives one $\propto (m_r/M_p)\Omega_a\Delta\tilde{\omega}(a/\Delta a)^2$,
where $\Delta\tilde{\omega}$ is the periapse twist across it (cf.\ Eqn.\ C1 of \citealt{H25}).
%TODO: this scaling is an order-of-magnitude estimate that fits the runs below; derive it properly
So, by this estimate, keeping $J_2$ from winding up the ringlet requires $m_r \propto J_2\Delta a^3/\Delta\tilde{\omega}$,
and then ${\cal R} \propto J_2\Delta a N_r/\Delta\tilde{\omega}$, which suggests that a wider ringlet does not help.
The limit is explored here with simulations of a ringlet of width $\Delta a = 0.0125a$ whose edges are tapered, mass $m_r = 3\times10^{-8}M_p$,
eccentricity $e = 10^{-4}$, periapses twisted by $\pi$ from its inner to outer edge, and kinematic
viscosity $\nu = 7\times10^{-11}a^2\Omega_a$, with no pressure, $R_p = 0.5a$ and $J_2 = 0.01$. With
$N_r = 100$ streamlines (${\cal R} \simeq 0.09$ in the ringlet's middle, where the taper makes
$\sigma$ 1.25 times and $\Delta$ 0.8 times their ringlet-wide means) the ringlet stays smooth for $10^4$ orbits while
self-gravity, rather than $J_2$, controls its shape: within about 1000 orbits it
straightens the initial twist, and the ringlet's body then stays nearly aligned, as two sub-ringlets that precess slowly relative to each other. With $N_r = 300$ (${\cal R} \simeq 0.3$) and
$N_r = 1000$ (${\cal R} \simeq 0.9$) it becomes ragged and its streamlines cross after about
190 and 30 orbits. At $N_r = 1000$ the disturbance starts in the ringlet's interior, grows at the
same rate with 40 or 241 particles per streamline, and does not grow when ring gravity is turned
off, consistent with the self-gravity-assisted overstability for $\nu_b = \nu_s$ at
${\cal R} > 2/7$. Pressure with $Q \le 2$ delays the crossing by less than two orbits, as expected
from Fig.~\ref{fig:zigzag}b, where $\omega_p^2 \le 0.1\kappa^2$.

The crossings near ${\cal R} \simeq 0.3$ are mostly a different, numerical, problem. The same
ringlet without the initial twist, at $N_r = 333$ (${\cal R} \simeq 0.31$), crosses after 145
orbits, and its code's own linearized axisymmetric modes, computed from the reference implementation's
accelerations, grow by only $3.3\times10^{-3}$ per orbit, far too slowly. The disturbance that crosses is instead a sawtooth
along each streamline with azimuthal wavenumber $m \simeq N_t/2$ where $N_t$ is the number of
particles per streamline. It also grows more slowly in a circular ringlet, where the streamlines cross after about
220 orbits, in the ringlet without ring gravity, after about 170 orbits, and in the ringlet without viscosity,
after about 850 orbits. Its onset varies
non-monotonically with $N_t$ (with $N_t = 30$ or 50 the ringlet survives $10^4$ orbits, with 20, 40
or 320 it does not), and pressure with $Q \le 10$ delays it by at most 20\%. It is presumably seeded by
the 3-point Lagrange interpolation in longitude that couples neighboring streamlines' particles,
and it remains an open problem.

So Eqn.\ (\ref{eqn:zigzag_R}) is a necessary condition only. For viscous, self-gravitating ringlets like the one
here, ${\cal R} \lesssim 0.1$ avoided the overstability, but it does not control the sawtooth, which also grows without
ring gravity.

\begin{figure*}
\centering
\includegraphics[width=0.9\textwidth]{figures/zigzag.pdf}
\caption{(a) The zigzag mode of a lattice of streamlines (blue) displaced by $\pm\xi$ from their
unperturbed radii (dashed): the gaps alternate between $\Delta \pm 2\xi$, but
$r_{j+1} - r_{j-1} = 2\Delta$ does not change, so neither does the surface density that sets
streamline $j$'s pressure. (b) The terms of Eqn.\ (\ref{eqn:zigzag_disp}) versus
$\phi = k\Delta$, in units of $\kappa^2$, for $G\sigma/\kappa^2\Delta = 0.048$ (the ringlet of
the text with $N_r = 1000$): the destabilizing self-gravity $X$ (Eqn.\ \ref{eqn:zigzag_X}, solid red)
and its continuum value $2\pi G\sigma k$ (dashed red), and the restoring $\kappa^2 + \omega_p^2$
for $Q = 1$ and $2$ (blue; Eqn.\ \ref{eqn:zigzag_p}) and their continuum values
$\kappa^2 + c^2k^2$ (dotted blue). A mode is unstable where $X$ exceeds $\kappa^2 + \omega_p^2$.}
\label{fig:zigzag}
\end{figure*}
```

# The restoring force of a bending wave (the paper's former Appendix B, earlier Appendix C)

Dropped from the paper on 2026-12-07 at the author's request, kept here. It shows that summing the straight-wire pulls
of Section 3.2 (Eqn. wire_Ag) over a vertically displaced sheet of streamlines recovers the self-gravity term
2 pi G sigma |k| of the bending-wave dispersion relation (Shu et al. 1983; Shu 1984), and that on a lattice of
streamlines spaced Delta apart the sum becomes X(k Delta) = (4 G sigma/Delta)(pi k Delta/2 - k^2 Delta^2/4)
(sympy check P7 in `notes/sympy/ring_pressure.py`). The paper keeps X(k Delta), stated in Section 4.3 where the
simulated wavenumber is compared with the lattice's dispersion relation.

The appendix's LaTeX as it stood (it uses the paper's macros and labels):

```latex
\section{The restoring force of a bending wave}
\label{sec:wire_continuum}
\setcounter{equation}{0}

Equation (\ref{eqn:wire_Ag}) recovers the self-gravity of a bending wave. Consider a sheet of
surface density $\sigma$ made of streamlines with $\lambda = \sigma\,dr'$, displaced vertically to
$Z(r) = Z_0\cos kr$. When $|d_z| \ll |d_r|$ and the slopes are small,
$A_{g,z} \simeq 2G\lambda d_z/d_r^2$, and the sum of $A_{g,z}$ over the sheet is
\begin{equation}
    \label{eqn:wire_sheet}
    A_z = 2G\sigma Z_0\int_{-\infty}^{\infty}\frac{\cos kx - 1}{x^2}\,dx = -2\pi G\sigma|k|Z,
\end{equation}
where the integral is evaluated at a crest, $Z = Z_0$, and a shift of origin extends it to every $r$. This is the
self-gravity term of the bending-wave dispersion relation, Eqn.\ (\ref{eqn:bw_disp}) \citep{SCL83, S84}. So summing
the wires' pulls over the streamlines gives the vertical restoring force of a self-gravitating sheet, just as the same
sum gives the self-gravity term of a density wave in the plane, where self-gravity is destabilizing rather than
restoring. On a lattice of streamlines spaced $\Delta$ apart, the two streamlines at $\pm n\Delta$ from a crest pull
it back by $4G\lambda(1 - \cos nk\Delta)Z/(n\Delta)^2$, and the integral becomes the sum
%equation P7 of notes/sympy/ring_pressure.py
\begin{equation}
    \label{eqn:zigzag_X}
    X(k\Delta) = \frac{4G\sigma}{\Delta}\sum_{n=1}^\infty\frac{1 - \cos nk\Delta}{n^2}
            = \frac{4G\sigma}{\Delta}\left(\frac{\pi k\Delta}{2} - \frac{k^2\Delta^2}{4}\right)
\end{equation}
for $0 < k\Delta \le \pi$, so the restoring acceleration is $-X(k\Delta)Z$, which tends to $-2\pi G\sigma|k|Z$ as
$k\Delta \rightarrow 0$.
```

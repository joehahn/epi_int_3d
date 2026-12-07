#!/usr/bin/env python3
# Sympy (and numerical) verification of the linear theory of a spiral pressure wave launched at a satellite's inner
# Lindblad resonance in a non-gravitating, pressure-supported ring (S1-S4; notes/equations.md), the pressure counterpart
# of notes/sympy/density_wave.py (L1-L9), whose L1-L4 (the satellite, r_L, Psi, D = Dcal x) it shares. Ward (1986)
# solves this problem with the Airy and Scorer functions (his Eqns. 43 and B9, with i -> -i: his convention is this one's
# complex conjugate).
#
# Run:  uv run python notes/sympy/pressure_wave.py
#
# Each check prints PASS or raises AssertionError.
#
# Notation as density_wave.py: a perturbation is Re[f e^{i chi}], chi = m(theta - Omega_p t), omega_m = m(Omega_a - Omega_p),
# D = kappa_a^2 - omega_m^2 = Dcal x near r_L, x = (r - r_L)/r_L, L_L = -Psi/(r_L Dcal). The ring's pressure is
# p = c^2 sigma with c constant (fast/epi_int_3d.py sets one c for the whole ring, Section 3.2 of the paper).

import mpmath
import numpy as np
import sympy as sp


def check(name, expr):
    expr = sp.simplify(expr)
    assert expr == 0, f'{name}: residual {expr}'
    print('PASS', name)


def close(name, x, y, tol):
    err = abs(x - y)/abs(y)
    assert err < tol, f'{name}: {x} vs {y}, relative error {err:.3g}'
    print('PASS', name, f'(relative error {err:.2g})')


# --- S1: dispersion relation. A ring element displaced radially by xi(r) changes the surface density by
# sigma_1 = -sigma dxi/dr (uniform sigma, to first order), and the pressure acceleration -(1/sigma) dp/dr, p = c^2 sigma,
# changes by A_1 = -c^2 dsigma_1/dr/sigma = c^2 d^2xi/dr^2, which is -c^2 k^2 xi for xi ~ e^{ikr}. In the forced
# epicycle (L3), D xi = -Psi/r + (the extra radial acceleration), so free waves have D = -c^2 k^2: omega_m^2 =
# kappa^2 + c^2 k^2 (pressure stiffens the epicycle). Waves exist only where D < 0, i.e. x < 0 inside an inner Lindblad
# resonance (Dcal > 0), with k = (Dcal |x|)^{1/2}/c and wavelength lambda = 2 pi c/(Dcal |x|)^{1/2} ---
r, k, c, sg = sp.symbols('r k c sigma', positive=True)
xi = sp.Function('xi')(r)
sigma1 = -sg*sp.diff(xi, r)
A1 = -c**2*sp.diff(sigma1, r)/sg
check('S1: A_1 = c^2 xi\'\'', A1 - c**2*sp.diff(xi, r, 2))
check('S1: A_1 = -c^2 k^2 xi for xi = e^{ikr}', (A1.subs(xi, sp.exp(sp.I*k*r)).doit()
                                                 + c**2*k**2*sp.exp(sp.I*k*r)))
K, Dc, xa = sp.symbols('kappa Dcal xabs', positive=True)
kw = sp.sqrt(Dc*xa)/c
check('S1: D = Dcal x = -c^2 k^2 at x = -|x|', Dc*(-xa) + c**2*kw**2)
check('S1: lambda = 2 pi/k = 2 pi c/(Dcal|x|)^{1/2}', 2*sp.pi/kw - 2*sp.pi*c/sp.sqrt(Dc*xa))

# --- S2: group velocity. omega = m Omega - omega_m, omega_m = (kappa^2 + c^2 k^2)^{1/2} (as L6), so c_g = d omega/dk =
# -c^2 k/omega_m. The wave carries its angular momentum away from r_L, inward (x < 0), so c_g < 0 and k > 0: trailing,
# like the density wave, which travels the other way. Near r_L, omega_m ~ kappa_L ---
kk = sp.symbols('k', real=True)
mO = sp.symbols('mOmega', positive=True)
wm = sp.sqrt(K**2 + c**2*kk**2)
cg = sp.diff(mO - wm, kk)
check('S2: c_g = -c^2 k/omega_m', cg + c**2*kk/wm)

# --- S3: the forced wave. With k^2 xi = -d^2xi/dr^2 and D = Dcal x, D xi + c^2 k^2 xi = -Psi/r_L becomes
#   x xi - ell^3 d^2xi/dx^2 = L_L,   ell^3 = c^2/(r_L^2 Dcal),
# i.e. with z = x/ell, d^2xi/dz^2 - z xi = -L_L/ell. Scorer's Gi solves y'' - z y = -1/pi and Ai the homogeneous equation, so
#   xi = (pi L_L/ell)[Gi(z) - i Ai(z)]   (Ward 1986 Eqn. B9, conjugated).
# For z >> 1 (x > 0, no wave) Gi ~ 1/(pi z), so xi -> L_L/x, the test particle's forced response (L3); Ai decays.
# For z << -1, Gi - i Ai ~ 1/(pi z) + pi^{-1/2}|z|^{-1/4} e^{-i(2|z|^{3/2}/3 + pi/4)}: L_L/x plus a wave of
# amplitude |xi_w| = pi^{1/2}|L_L| ell^{-1}|z|^{-1/4} whose phase psi = -(2/3)|z|^{3/2} has dpsi/dr = |x|^{1/2}/(r_L ell^{3/2})
# = (Dcal|x|)^{1/2}/c = k of S1, > 0: trailing, so with S2 it carries energy inward, away from r_L (the radiation
# condition); -i Ai is the homogeneous part that makes it so ---
x, LL, ell = sp.symbols('x L_L ell')
Ldx = lambda f: x*f - ell**3*sp.diff(f, x, 2)
z = x/ell
y = sp.Function('y')
#the equation in z: x xi - ell^3 xi_xx = ell[z xi - xi_zz]
check('S3: Ai(x/ell) solves the homogeneous equation', sp.simplify(Ldx(sp.airyai(z))))
zz = sp.symbols('z')
xi_z = y(zz)
check('S3: ell(z y - y\'\') = L_L with y = (pi L_L/ell) Y, Y\'\' - zY = -1/pi',
      (ell*(zz*xi_z - sp.diff(xi_z, zz, 2))).subs(sp.Derivative(xi_z, (zz, 2)), zz*xi_z - LL/ell) - LL)
#numerically: Gi'' - z Gi = -1/pi, and the solution's limits
for zv in (-6.0, -1.0, 0.0, 2.0):
    d2 = mpmath.diff(mpmath.scorergi, zv, 2)
    close(f'S3: z = {zv}: Gi\'\' - z Gi = -1/pi', float(d2 - zv*mpmath.scorergi(zv)), -1/np.pi, 1e-10)
sol = lambda zv: complex(mpmath.pi*(mpmath.scorergi(zv) - 1j*mpmath.airyai(zv)))       #xi ell/L_L
for zv in (20.0, 60.0):
    #to next order Gi(z) = (1/pi z)(1 + 2/z^3 + ...)
    close(f'S3: z = {zv}: xi -> L_L/x on the nonwave side', sol(zv), (1/zv)*(1 + 2/zv**3), 1e-6)
for zv in (-30.0, -100.0):
    yv = -zv
    wkb = np.pi**0.5*yv**-0.25*np.exp(-1j*(2*yv**1.5/3 + np.pi/4))
    close(f'S3: z = {zv}: xi -> L_L/x plus the trailing WKB wave', sol(zv), 1/zv + wkb, 2e-3)
#the wave part's phase gradient: dpsi/dz = +|z|^{1/2} (psi decreases inward), so dpsi/dx = |x|^{1/2}/ell^{3/2}
zv, h = -40.0, 1e-5
dpsi = np.angle((sol(zv + h) - 1/(zv + h))/(sol(zv - h) - 1/(zv - h)))/(2*h)
close('S3: the wave\'s dpsi/dz = |z|^{1/2} > 0 (trailing)', dpsi, np.sqrt(-zv), 2e-3)
check('S3: |x|^{1/2}/(r_L ell^{3/2}) = (Dcal|x|)^{1/2}/c, k of S1',
      (sp.sqrt(xa)/(sp.Symbol('r_L', positive=True)*(c**2/(sp.Symbol('r_L', positive=True)**2*Dc))**sp.Rational(1, 2))
       - sp.sqrt(Dc*xa)/c))

# --- S4: travel time. With omega_m ~ kappa_L and k of S1, the wave reaches x < 0 after
#   tau(x) = int_0^{r_L|x|} dr/|c_g| = int kappa_L r_L dx'/(c^2 k) = 2 kappa_L r_L |x|^{1/2}/(c Dcal^{1/2}),
# so its front's distance from r_L grows as t^2 ---
rL, xp = sp.symbols('r_L xp', positive=True)
tau = sp.integrate(K*rL/(c**2*(sp.sqrt(Dc*xp)/c)), (xp, 0, xa))
check('S4: tau = 2 kappa r_L |x|^{1/2}/(c Dcal^{1/2})', tau - 2*K*rL*sp.sqrt(xa)/(c*sp.sqrt(Dc)))

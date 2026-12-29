# Equal lift, different pitching moments

A small load near the trailing edge can have a large moment about the quarter chord. What happens if we lower a flap and reduce incidence until the lift returns to its original value?

The [worked notebook](../notebooks/equal_lift.ipynb) reproduces the comparison. Angles passed to the solver are in degrees. In the equations below, angles are in radians. Positive lift is up, positive moment is nose up and a positive flap angle moves the trailing edge down.

## 1. Keep the mean line

Let $X=x/c$, $Z=z_c/c$ and $X=(1-\cos\theta)/2$. The first two digits of a cambered four-digit NACA section give the maximum camber ratio $m$ and its position $p$. For NACA 2412 they are 0.02 and 0.4. Differentiate the two parabolas of the mean line.

$$
Z'(X)=\frac{2m(p-X)}{q^2},
\qquad
q=\begin{cases}p & X<p,\\ 1-p & X\ge p.\end{cases}
$$

For a symmetric section the slope vanishes. The thickness digits do not enter this first-order lifting problem. A 0012 section and a flat plate therefore share the same prediction. The model omits viscous drag, separation, stall and finite-span effects.

The [NACA generator](https://github.com/abhiyanpaudel/panel-methods/blob/651e80efef82b8f50965a262c67a062b7a9eadce/python/panel_methods/geometry.py#L36) supplies this mean-line convention. The Fourier calculation here is a new implementation.

## 2. From slope to circulation

Replace the section by a vortex sheet on its chord. Linearized tangency imposes the normal velocity on the mean line to first order. With positive sheet strength corresponding to clockwise circulation, the principal-value equation is

$$
\frac{1}{2\pi U}\operatorname{PV}\int_0^1
\frac{\gamma(\xi)}{X-\xi}\,d\xi=\alpha-Z'(X).
$$

The cosine substitution clusters stations near both ends. Glauert’s expansion enforces zero trailing-edge sheet strength. See Katz and Plotkin, §5.3, pp. 104–106, Figs. 5.9–5.10, Eqs. (5.45), (5.47)–(5.52). Drela gives the tangency condition and cosine expansion in §D.2, pp. 254–255, Fig. D.4 and Eqs. (D.21), (D.24) and (D.27).

$$
A_0=\alpha-\frac{1}{\pi}\int_0^\pi Z'\,d\theta,\qquad
A_n=\frac{2}{\pi}\int_0^\pi Z'\cos(n\theta)\,d\theta\quad(n\ge1).
$$

$$
\frac{\gamma}{U}=2\left[A_0\cot\frac{\theta}{2}+
\sum_{n=1}^N A_n\sin(n\theta)\right].
$$

On each parabola the slope is $m(2p-1+\cos\theta)/q^2$. Write $J_n(t)=\sin(nt)/n$ for nonzero $n$ and $J_0(t)=t$. The antiderivative used on each interval is

$$
\frac{m}{q^2}\left[(2p-1)J_n(t)+\frac{J_{n-1}(t)+J_{n+1}(t)}{2}\right].
$$

Evaluate at the interval ends, splitting at $\arccos(1-2p)$. [Python](../python/thin_airfoil/theory.py) stores $A_0$ at index 0. [MATLAB](../matlab/thin_airfoil.m) stores it at index 1.

## 3. Pressure, lift and moment

Linearized Bernoulli gives the pressure jump, lower surface minus upper surface (Katz and Plotkin, §5.2, p. 103, Eq. (5.43)). The first-order model gives the difference directly. Dividing it into two absolute surface pressures would require additional information.

$$
\Delta C_p=\frac{2\gamma}{U},\qquad
c_l=\int_0^1\Delta C_p\,dX,\qquad
c_{m,c/4}=\int_0^1(1/4-X)\Delta C_p\,dX.
$$

The moment arm is negative aft of the quarter chord. Substituting $dX=\tfrac12\sin\theta\,d\theta$ and using sine orthogonality leaves

$$
c_l=\pi(2A_0+A_1),\qquad
c_{m,c/4}=\frac{\pi}{4}(A_2-A_1).
$$

~~~python
cl = np.pi*(2*A[0]+A[1])
cm = np.pi*(A[2]-A[1])/4
~~~

For lift see Katz and Plotkin, §5.4, p. 109, Eq. (5.62). For the quarter-chord moment see p. 110, Eq. (5.70). Drela gives both in §D.3, p. 256, Eqs. (D.33) and (D.38). Terms above $A_2$ change the loading distribution while leaving both integrals unchanged. Only $A_0$ changes with incidence. For a target lift, use $\alpha=\alpha_{L=0}+c_l/(2\pi)$.

At the nose $\cot(\theta/2)$ diverges when $A_0\ne0$. The integral remains finite because the Jacobian tends to zero. Both implementations sample interior midpoints in $\theta$ for numerical integration.

## 4. Lower the flap

Use a continuous mean line with hinge at $X=k$ and slope change $-\delta$ aft of the hinge. This is the small-angle, sealed-flap model. Let $h=\arccos(1-2k)$. Adding the flap to the camber line changes the coefficients by

$$
\Delta A_0=\delta(1-h/\pi),\qquad
\Delta A_n=\frac{2\delta\sin(nh)}{n\pi}.
$$

At fixed incidence the increments become

$$
\Delta c_l=2\delta(\pi-h+\sin h),\qquad
\Delta c_{m,c/4}=\delta\left(\frac{\sin 2h}{4}-\frac{\sin h}{2}\right).
$$

See Katz and Plotkin, §5.4, Example 3, pp. 113–114, Fig. 5.15 and Eqs. (5.90a)–(5.96). The lift and quarter-chord moment increments are Eqs. (5.94) and (5.96). Holding lift fixed offsets the first increment by reducing incidence. The moment increment remains. The ideal hinge has a slope discontinuity. A finite series smooths the local singularity, so a peak near the hinge is sensitive to truncation.

## Checks

| Mean line | Incidence for $c_l=0.5$ | $c_{m,c/4}$ | 100-panel DVM $c_l$ |
|---|---:|---:|---:|
| NACA 0012 | 4.55945° | 0.00000 | 0.49947 |
| NACA 2412 | 2.48221° | −0.05312 | 0.49753 |
| NACA 4412 | 0.40497° | −0.10624 | 0.49489 |

No flap is applied. The last column uses [the discrete-vortex solver](https://github.com/abhiyanpaudel/discrete-vortex-method/blob/7aeb3783619b07b0016c01403288bdfe96bed79d/python/discrete_vortex_method/dvm.py), with vortices on the actual mean line. It uses panel normals and trigonometric velocity components. The analytical model linearizes the boundary condition on the chord. This comparison checks consistency between the two models. It does not establish experimental accuracy.

To reproduce the last column, install the linked solver's Python package alongside this one.

~~~python
from thin_airfoil import incidence
from discrete_vortex_method import camberline

for code in ('0012', '2412', '4412'):
    alpha = incidence(code, .5)
    print(code, camberline(code, alpha, panels=100).cl)
~~~

[Python tests](../python/tests/test_theory.py) compare the analytical coefficients with independent Gauss–Legendre quadrature of the slope. [MATLAB checks](../matlab/check_thin_airfoil.m) include a flat plate, a parabolic mean line and a flap. For $p=1/2$, $A_1=4m$ and $c_{m,c/4}=-\pi m$. Both implementations integrate the pressure jump to check the loads.

## References

Page numbers refer to the printed editions. The figures in the notebook come from the calculations above.

1. J. Katz and A. Plotkin, [*Low-Speed Aerodynamics*](https://doi.org/10.1017/CBO9780511810329.007), 2nd ed., Cambridge University Press, 2001, Chapter 5, §§5.2–5.5. In §5.4, Example 1 covers the flat plate (pp. 110–111), Example 2 covers parabolic camber (pp. 112–113) and Example 3 covers the flap (pp. 113–114).
2. M. Drela, [*Flight Vehicle Aerodynamics*](https://mitpress.mit.edu/9780262526449/flight-vehicle-aerodynamics/), MIT Press, 2014, Appendix D, §§D.1–D.3, pp. 251–256. Only the first-order lifting solution is used here.
3. D. Darmofal, [Thin Airfoil Theory Summary](https://ocw.mit.edu/courses/16-100-aerodynamics-fall-2005/19168f669a6d0bcec410ea96ae34ad50_2thinairfoil.pdf), MIT OpenCourseWare, 16.100 Aerodynamics, Fall 2005. See also [Lecture 16](https://ocw.mit.edu/courses/16-100-aerodynamics-fall-2005/ff4a132896f0cf896b9f82929a55a40a_16100lectre16_cg.pdf) on the panel-method connection.
4. [Fluids, Lecture 3](https://web.mit.edu/16.unified/www/SPRING/fluids/Spring2008/LectureNotes/f03.pdf), MIT Unified Engineering, on cambered sections, and [Thin Airfoil Theory](https://www3.nd.edu/~atassi/Teaching/ame%2060639/Notes/thinair.pdf), University of Notre Dame, for the vortex-sheet formulation.

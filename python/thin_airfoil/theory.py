"""Thin-airfoil theory. Angles supplied and returned in degrees."""
from numbers import Integral
import numpy as np


def coefficients(series, alpha, flap=0., hinge=.75, modes=12):
    """A[0] through A[modes]. A positive flap angle lowers the trailing edge."""
    if not isinstance(series, str) or len(series) != 4 or not series.isascii() or not series.isdigit():
        raise ValueError('Use a four-digit NACA string.')
    m, p = int(series[0])/100, int(series[1])/10
    if bool(m) != bool(p):
        raise ValueError('Use 00 for a symmetric mean line or a nonzero camber location.')
    if not np.isfinite([alpha, flap, hinge]).all() or not 0 < hinge < 1:
        raise ValueError('Use finite angles and an interior hinge.')
    if not isinstance(modes, Integral) or modes < 2:
        raise ValueError('Include at least A1 and A2.')

    def integral(n, t):
        return t if n == 0 else np.sin(n*t)/n

    def segment(n, t):
        return (2*p-1)*integral(n, t) + (integral(n-1, t)+integral(n+1, t))/2

    b = np.arccos(1-2*p)
    h = np.arccos(1-2*hinge)
    delta = np.deg2rad(flap)
    A = np.zeros(modes+1)
    for n in range(modes+1):
        s = 0.
        if m:
            s = m*segment(n, b)/p**2 + m*(segment(n, np.pi)-segment(n, b))/(1-p)**2
        s -= delta*(integral(n, np.pi)-integral(n, h))
        A[n] = 2*s/np.pi
    A[0] = np.deg2rad(alpha) - A[0]/2
    return A


def loads(A):
    """Section lift and quarter-chord moment. Positive moment is nose up."""
    cl = np.pi*(2*A[0]+A[1])
    cm = np.pi*(A[2]-A[1])/4
    return cl, cm


def incidence(series, cl, flap=0., hinge=.75):
    """Incidence for a specified lift coefficient."""
    if not np.isfinite(cl):
        raise ValueError('Use a finite lift coefficient.')
    cl0, _ = loads(coefficients(series, 0., flap, hinge, 2))
    return np.rad2deg((cl-cl0)/(2*np.pi))


def pressure(A, theta):
    """Lower minus upper Cp. The chord angle theta is in radians."""
    theta = np.asarray(theta, dtype=float)
    if not np.isfinite(theta).all() or np.any((theta <= 0) | (theta > np.pi)):
        raise ValueError('Use 0 < theta <= pi. The leading edge can be singular.')
    g = A[0]/np.tan(theta/2)
    for n in range(1, len(A)):
        g += A[n]*np.sin(n*theta)
    return 4*g

from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import numpy as np
from numpy.testing import assert_allclose

from thin_airfoil import coefficients, incidence, loads, pressure


class ThinAirfoil(unittest.TestCase):
    def test_symmetric_section(self):
        for alpha in (-3., 0., 4.):
            A = coefficients('0012', alpha)
            assert_allclose(loads(A), [2*np.pi*np.deg2rad(alpha), 0])
            assert_allclose(A[1:], 0)
            assert_allclose(pressure(A, np.pi), 0, atol=1e-14)

    def test_parabolic_camber(self):
        # p = 0.5 gives z/c = 4m x/c (1-x/c)
        A = coefficients('2512', 0)
        assert_allclose(A[:3], (0, .08, 0), atol=1e-14)
        assert_allclose(loads(A), [.08*np.pi, -.02*np.pi])

    def test_flap(self):
        for k in (.55, .75, .9):
            h = np.arccos(1-2*k)
            delta = np.deg2rad(5)
            dcl = 2*delta*(np.pi-h+np.sin(h))
            dcm = delta*(np.sin(2*h)/4-np.sin(h)/2)
            assert_allclose(loads(coefficients('0012', 0, 5, k)), [dcl, dcm])

    def test_equal_lift(self):
        for code, angle, moment in [('0012', 4.55945, 0.), ('2412', 2.48221, -.05312),
                                    ('4412', .40497, -.10624)]:
            a = incidence(code, .5)
            self.assertAlmostEqual(a, angle, delta=1e-5)
            assert_allclose(loads(coefficients(code, a)), [.5, moment], atol=1e-5)
            self.assertAlmostEqual(incidence(code, 0), a-np.rad2deg(.5/(2*np.pi)))
        assert_allclose(coefficients('2412', 3), coefficients('2406', 3))

    def test_pressure_integrals(self):
        t = (np.arange(1024)+.5)*np.pi/1024
        x = (1-np.cos(t))/2
        for modes in (2, 12, 40):
            for series in ('0012', '2412', '4412'):
                for flap in (-6., 0., 4.):
                    A = coefficients(series, incidence(series, .5, flap), flap, modes=modes)
                    dcl = pressure(A, t)*np.sin(t)*np.pi/(2*len(t))
                    assert_allclose([dcl.sum(), dcl@(.25-x)], loads(A), atol=2e-13)

    def test_independent_quadrature(self):
        # Integrate the mean-line slope separately on each smooth interval.
        u, w = np.polynomial.legendre.leggauss(48)
        edges = np.arccos(1-2*np.array([0., .4, .75, 1.]))
        integral = np.zeros(21)
        for a, b in zip(edges, edges[1:]):
            t = (a+b)/2+(b-a)*u/2
            x = (1-np.cos(t))/2
            slope = .04*(.4-x)/np.where(x < .4, .4, .6)**2
            slope[x > .75] -= np.deg2rad(5)
            integral += np.cos(np.outer(np.arange(21), t))@(slope*w)*(b-a)/2
        expected = 2*integral/np.pi
        expected[0] = np.deg2rad(3)-integral[0]/np.pi
        assert_allclose(coefficients('2412', 3, 5, modes=20), expected, atol=1e-13)

    def test_inputs(self):
        for args in [('ABC', 0), ('1012', 0), ('0212', 0), ('2412', np.nan),
                     ('2412', 0, 0, 1), ('2412', 0, 0, .5, 1)]:
            with self.assertRaises(ValueError):
                coefficients(*args)
        with self.assertRaises(ValueError):
            pressure(coefficients('2412', 2), 0)

    @unittest.skipUnless(shutil.which('octave-cli'), 'GNU Octave unavailable')
    def test_matlab(self):
        matlab = Path(__file__).resolve().parents[2]/'matlab'
        cases = [('0012', 3, 0), ('2412', 2, -5), ('4412', -1, 7)]
        script = ''
        expected = []
        for series, alpha, flap in cases:
            script += f"[l,m,A,a]=thin_airfoil('{series}',{alpha},{flap});"
            script += "dlmwrite('values.csv',[l m a A pressure_jump(A,[.1 1 3])],'-append','precision',17);"
            A = coefficients(series, alpha, flap)
            expected.append([*loads(A), incidence(series, 0, flap), *A, *pressure(A, [.1, 1, 3])])
        with tempfile.TemporaryDirectory() as tmp:
            subprocess.run(['octave-cli', '-qHf', '--path', str(matlab), '--eval', script],
                           cwd=tmp, check=True, timeout=30)
            assert_allclose(np.loadtxt(Path(tmp)/'values.csv', delimiter=','), expected, atol=1e-12)


if __name__ == '__main__':
    unittest.main()

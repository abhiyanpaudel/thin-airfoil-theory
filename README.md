# Thin airfoil theory

Can two airfoils produce the same lift and different pitching moments?

Compare NACA 0012, 2412 and 4412 at the same section lift coefficient. Change the camber, incidence or flap deflection and integrate the pressure jump. The model uses the mean line and assumes small angles and attached, incompressible flow.

- [Notes](notes/theory.md) · equations, assumptions, sources and numerical checks
- [MATLAB](matlab/) · run **equal_lift** or **check_thin_airfoil** in the matlab folder
- [Python](python/thin_airfoil/theory.py) · coefficients, pressure jump, lift and moment
- [Notebook](notebooks/equal_lift.ipynb) · compare loads and move the flap

## Python 3.10+

~~~sh
python -m pip install -e .
python -m thin_airfoil
python -m unittest discover -s python/tests
~~~

For the notebook, install the optional dependencies and open it from the repository root.

~~~sh
python -m pip install -e '.[notebook]'
jupyter lab notebooks/equal_lift.ipynb
~~~

## Use and attribution

These examples are intended for education and numerical experimentation. The [MIT License](LICENSE) covers the original code, including notebook code cells. Original notes, notebook text and illustrations by Abhiyan Paudel are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Third-party material retains its original terms.

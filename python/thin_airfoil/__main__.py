from . import coefficients, incidence, loads

for code in ('0012', '2412', '4412'):
    alpha = incidence(code, .5)
    cl, cm = loads(coefficients(code, alpha))
    print(f'NACA {code}    alpha = {alpha:7.4f} deg    cl = {cl:.4f}    cm_c4 = {cm:8.5f}')

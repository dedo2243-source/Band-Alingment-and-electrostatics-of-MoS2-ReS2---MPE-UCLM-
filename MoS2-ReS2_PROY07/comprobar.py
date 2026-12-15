"""Casos límite para comprobar las ecuaciones sin usar datos experimentales."""
import numpy as np
from Heterounion.alineamiento_N1 import cargar, clasificar
from Heterounion.bandas_curvadas import perfil

# Ejemplos sencillos con energías relativas y gaps positivos.
for bandas, esperado in [((0, 3, 1, 2), 'I'), ((0, 3, 1, 4), 'II'),
                          ((0, 1, 2, 3), 'III'), ((0, 3, 0, 3), 'Frontera')]:
    dc, dv, gap, tipo = clasificar(*bandas)
    assert tipo.item() == esperado

rows = {r['id']: r for r in cargar()['registros']}
for caso, esperado in [('bellus', [-.21, .13]), ('wadhwa', [-.28, -.10])]:
    mo, re = [rows[f'{caso}_{mat}'] for mat in ('mo', 're')]
    dc, dv, *_ = clasificar(mo['Ev_eV'], mo['Ec_eV'], re['Ev_eV'], re['Ec_eV'])
    assert np.allclose([dc, dv], esperado)

# Si las funciones de trabajo coinciden, no hay campo ni carga en este modelo.
f = perfil(5, 5, 10, 10, .65, 6, 6, 1)
assert all(np.allclose(p, 0) for p in f['psi'] + f['E'] + f['rho'])

# Las interfaces deben conservar el potencial y el desplazamiento eléctrico.
for l1, l2, d in [(10, 10, .65), (5, 15, .65), (10, 10, 0)]:
    f = perfil(5, 5.29, l1, l2, d, 6, 6, 1)
    p1, pg, p2 = f['psi']
    E1, Eg, E2 = f['E']
    assert np.isclose(f['V'], -.29)
    assert np.isclose(p1[-1], pg[0]) and np.isclose(pg[-1], p2[0])
    assert np.isclose(6*E1[-1], Eg[0]) and np.isclose(Eg[-1], 6*E2[0])
    assert np.isclose(f['sigma1'] + f['sigma2'], 0)
print('Pruebas de bandas, potencial, continuidad y neutralidad: correctas.')

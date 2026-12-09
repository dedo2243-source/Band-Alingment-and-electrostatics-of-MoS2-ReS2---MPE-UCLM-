from pathlib import Path
import numpy as np

BASE = Path(__file__).resolve().parent
N = 2  # Número de puntos de cada extremo


def medias(nombre):
    datos = np.genfromtxt(BASE / nombre, skip_header=3,
                         missing_values='-', filling_values=np.nan, ndmin=2)
    oro, material = [], []
    for i in range(0, datos.shape[1], 2):
        x, y = datos[:, i], datos[:, i+1]
        ok = np.isfinite(x) & np.isfinite(y)
        x, y = x[ok], y[ok]
        y = y[np.argsort(x)]
        if len(y) < 2*N:
            raise ValueError(f'{nombre}: perfil {i//2+1} demasiado corto')
        oro.append(np.mean(y[:N]))
        material.append(np.mean(y[-N:]))
    v_oro = np.mean(oro)
    v_material = np.mean(material)
    return v_oro, v_material, 1000*(v_material-v_oro)


au_mo, mo, d_mo = medias('Mo_oro.txt')
au_re, re, d_re = medias('oro_Re.txt')

print(f'Potencial medio Au (perfiles Mo): {au_mo:.4f} V')
print(f'Potencial medio Mo: {mo:.4f} V')
print(f'Diferencia Mo - Au: {d_mo:.2f} mV')
print()
print(f'Potencial medio Au (perfiles Re): {au_re:.4f} V')
print(f'Potencial medio Re: {re:.4f} V')
print(f'Diferencia Re - Au: {d_re:.2f} mV')
print()
print(f'Diferencia Re - Mo (referencia Au): {d_re-d_mo:.2f} mV')

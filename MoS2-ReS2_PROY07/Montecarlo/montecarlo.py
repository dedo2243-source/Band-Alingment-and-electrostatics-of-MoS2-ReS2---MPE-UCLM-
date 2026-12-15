# Monte Carlo: cómo cambian los offsets según los datos bibliográficos.
from pathlib import Path
import json
import csv
import numpy as np
import matplotlib.pyplot as plt

carpeta = Path(__file__).resolve().parent
salida = carpeta / 'figuras'
salida.mkdir(exist_ok=True)
datos = json.loads((carpeta.parent / 'Heterounion' / 'datos_bibliograficos.json').read_text(encoding='utf-8'))
N = 100000
semilla = 2026
clases = ['I', 'II', 'III', 'Frontera']


def sortear_bandas(material, metodo, rng):
    # Sorteamos EC y EV juntos para no cambiar el gap de cada artículo.
    bandas = [(r['Ev_eV'], r['Ec_eV']) for r in datos['registros']
              if r['material'] == material and r['grupo'] == metodo]
    bandas = np.array(bandas)
    pesos = np.ones(len(bandas)) / len(bandas)
    indices = rng.choice(len(bandas), N, p=pesos)
    return bandas[indices].T


resultados = []
escenarios = ['monocapas_GGA', 'monocapas_HSE06',
              'Wadhwa_uniforme_HIPOTESIS', 'Wadhwa_normal_HIPOTESIS']

for nombre, indice in zip(escenarios, [0, 1, 10, 11]):
    # Una semilla fija por escenario permite repetir los mismos sorteos.
    rng = np.random.default_rng([semilla, indice])
    if indice < 2:
        metodo = ['GGA', 'HSE06'][indice]
        ev_mo, ec_mo = sortear_bandas('MoS2', metodo, rng)
        ev_re, ec_re = sortear_bandas('ReS2', metodo, rng)
    else:
        # Wadhwa: probamos dos interpretaciones del VBO = 0.12 ± 0.10 eV.
        w = datos['wadhwa_offsets']
        media = w['VBO_Mo_menos_Re_eV']
        error = w['mas_menos_eV']
        if indice == 10:
            vbo = rng.uniform(media-error, media+error, N)
        else:
            vbo = rng.normal(media, error, N)
        # Tomamos EV de MoS2 como cero y calculamos EC con los gaps.
        ev_mo, ec_mo = 0, w['Eg_Mo_eV']
        ev_re = -vbo
        ec_re = ev_re + w['Eg_Re_eV']

    # Offsets ReS2 - MoS2 y clasificación de cada realización.
    dc = ec_re - ec_mo
    dv = ev_re - ev_mo
    gap = np.minimum(ec_mo, ec_re) - np.maximum(ev_mo, ev_re)
    frontera = (abs(dc) <= 1e-10) | (abs(dv) <= 1e-10) | (abs(gap) <= 1e-10)
    tipo = np.select([gap < -1e-10, frontera, dc*dv < 0],
                     ['III', 'Frontera', 'I'], default='II')
    porcentajes = [100*np.mean(tipo == c) for c in clases]

    # Dos histogramas de offsets y una gráfica con las fracciones.
    fig, axs = plt.subplots(1, 3, figsize=(10, 3.1))
    for ax, valores, etiqueta in zip(axs[:2], [dc, dv], ['ΔEC', 'ΔEV']):
        ax.hist(valores, bins=25, color='#b6003c', alpha=.85)
        ax.axvline(0, color='black', lw=.8)
        ax.set(xlabel=f'{etiqueta} (ReS₂ − MoS₂), eV', ylabel='Realizaciones')
    axs[2].bar(clases, porcentajes, color=['#156082', '#b6003c', '#b58700', '.5'])
    axs[2].set(ylabel='Fracción del escenario (%)', ylim=(0, 116))
    for i, porcentaje in enumerate(porcentajes):
        axs[2].text(i, porcentaje+2, f'{porcentaje:.1f}', ha='center', fontsize=8)
    fig.suptitle(nombre.replace('_', ' '), fontsize=11)
    fig.tight_layout()
    for ext in ['png', 'pdf']:
        fig.savefig(salida / f'{nombre}.{ext}', dpi=250)

    resultados.append([nombre, *porcentajes, dc.mean(), dv.mean(),
                       dc.min(), dc.max(), dv.min(), dv.max()])
    print(nombre, '|', ', '.join(f'{c}: {p:.1f} %' for c, p in zip(clases, porcentajes)))

# Guardamos los números además de las figuras.
with (salida / 'resumen.csv').open('w', newline='', encoding='utf-8-sig') as archivo:
    tabla = csv.writer(archivo)
    tabla.writerow(['escenario', 'I_pct', 'II_pct', 'III_pct', 'Frontera_pct',
                    'DeltaEc_media', 'DeltaEv_media', 'DeltaEc_min', 'DeltaEc_max',
                    'DeltaEv_min', 'DeltaEv_max'])
    tabla.writerows(resultados)
plt.show()

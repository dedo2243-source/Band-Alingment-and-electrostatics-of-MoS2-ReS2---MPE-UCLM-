"""Dispersión bibliográfica de los offsets de MoS₂/ReS₂."""
import argparse
import csv
import json
from itertools import product
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

BASE = Path(__file__).resolve().parent
# Usamos los mismos datos y la misma clasificación que en la heterounión.
sys.path.insert(0, str(BASE.parent / 'Heterounion'))
from alineamiento_N1 import cargar, clasificar, CLASES


def pesos(registros):
    # Cada artículo pesa lo mismo; no contamos sus métodos como nuevas fuentes.
    fuentes = [r['fuente'] for r in registros]
    return np.array([1 / len(set(fuentes)) / fuentes.count(f) for f in fuentes])


def muestrear(registros, n, rng):
    # Sorteamos parejas completas Ev, Ec para conservar el gap de cada registro.
    bandas = np.array([[r['Ev_eV'], r['Ec_eV']] for r in registros])
    indices = rng.choice(len(registros), n, p=pesos(registros))
    return bandas[indices].T


def fracciones(tipo):
    return {c: float(np.mean(tipo == c)) for c in CLASES}


def resumen(nombre, dc, dv, tipo, salida):
    fr = fracciones(tipo)
    fig, axs = plt.subplots(1, 3, figsize=(10, 3.1))
    for ax, values, label in zip(axs[:2], [dc, dv], ['ΔEC', 'ΔEV']):
        ax.hist(values, bins=25, color='#b6003c', alpha=.85)
        ax.axvline(0, color='black', lw=.8)
        ax.set(xlabel=f'{label} (ReS₂ − MoS₂), eV', ylabel='Realizaciones')
    axs[2].bar(CLASES, [100*fr[c] for c in CLASES], color=['#156082', '#b6003c', '#b58700', '.5'])
    axs[2].set(ylabel='Fracción del escenario (%)', ylim=(0, 116))
    for i, c in enumerate(CLASES):
        axs[2].text(i, 100*fr[c]+2, f'{100*fr[c]:.1f}', ha='center', fontsize=8)
    fig.suptitle(nombre.replace('_', ' '), fontsize=11)
    fig.tight_layout()
    for ext in ['pdf', 'png']:
        fig.savefig(salida / f'{nombre}.{ext}', dpi=250)
    plt.close(fig)
    return dict(escenario=nombre, **{f'{c}_pct': 100*fr[c] for c in CLASES},
                DeltaEc_media=float(np.mean(dc)), DeltaEv_media=float(np.mean(dv)),
                DeltaEc_min=float(np.min(dc)), DeltaEc_max=float(np.max(dc)),
                DeltaEv_min=float(np.min(dv)), DeltaEv_max=float(np.max(dv)))


def enumerar(mo, re):
    # Con pocos registros podemos comprobar el Monte Carlo sin hacer sorteos.
    fr = dict.fromkeys(CLASES, 0.)
    for (a, wa), (b, wb) in product(zip(mo, pesos(mo)), zip(re, pesos(re))):
        *_, tipo = clasificar(a['Ev_eV'], a['Ec_eV'], b['Ev_eV'], b['Ec_eV'])
        fr[tipo.item()] += wa*wb
    return fr


def sensibilidad(mo, re, nombre):
    # Variamos un borde cada vez y fijamos los demás en su media ponderada.
    arrays = [np.array([r[k] for r in grupo])
              for grupo in (mo, re) for k in ('Ev_eV', 'Ec_eV')]
    centro = [np.dot(v, pesos(mo if i < 2 else re)) for i, v in enumerate(arrays)]
    filas = []
    for i, parametro in enumerate(('Ev_Mo', 'Ec_Mo', 'Ev_Re', 'Ec_Re')):
        x = np.linspace(arrays[i].min(), arrays[i].max(), 201)
        punto = centro.copy()
        punto[i] = x
        *_, tipo = clasificar(*punto)
        filas.append(dict(escenario=nombre, parametro=parametro, minimo=float(x.min()),
                          maximo=float(x.max()), clases=';'.join(c for c in CLASES if np.any(tipo == c))))
    return filas


def guardar_csv(path, filas):
    with path.open('w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, fieldnames=filas[0].keys())
        w.writeheader()
        w.writerows(filas)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--n', type=int, default=100000)
    p.add_argument('--seed', type=int, default=2026)
    p.add_argument('--exploratorio-cinco', action='store_true', help='Mezcla condiciones; no es el resultado principal.')
    p.add_argument('--salida', type=Path, default=BASE/'resultados')
    args = p.parse_args()
    if args.n < 100:
        p.error('Usar al menos 100 realizaciones.')
    args.salida.mkdir(parents=True, exist_ok=True)
    datos = cargar()
    grupos = {'monocapas_GGA': ['GGA'], 'monocapas_HSE06': ['HSE06']}
    if args.exploratorio_cinco:
        grupos['EXPLORATORIO_cinco_articulos'] = ['GGA', 'HSE06', 'experimental', 'solo_exploratorio']
    resultados, exactas, barridos = [], [], []

    def rng(indice):
        return np.random.default_rng(np.random.SeedSequence([args.seed, indice]))

    for indice, (nombre, gs) in enumerate(grupos.items()):
        mo, re = ([r for r in datos['registros'] if r['grupo'] in gs and r['material'] == mat]
                  for mat in ('MoS2', 'ReS2'))
        generador = rng(indice)
        vm, cm = muestrear(mo, args.n, generador)
        vr, cr = muestrear(re, args.n, generador)
        dc, dv, _, tipo = clasificar(vm, cm, vr, cr)
        resultados.append(resumen(nombre, dc, dv, tipo, args.salida))
        exactas.append(dict(escenario=nombre, **{f'{c}_pct': 100*v for c, v in enumerar(mo, re).items()}))
        barridos.extend(sensibilidad(mo, re, nombre))

    # Wadhwa: el CBO se deduce del VBO y los gaps; no se sortean por separado.
    w = datos['wadhwa_offsets']
    mu, u = w['VBO_Mo_menos_Re_eV'], w['mas_menos_eV']
    for nombre, x in [
        ('Wadhwa_uniforme_HIPOTESIS', rng(10).uniform(mu-u, mu+u, args.n)),
        ('Wadhwa_normal_HIPOTESIS', rng(11).normal(mu, u, args.n))]:
        # Ponemos Ev de MoS₂ a cero para trabajar con energías relativas.
        dc, dv, _, tipo = clasificar(0., w['Eg_Mo_eV'], -x, -x+w['Eg_Re_eV'])
        resultados.append(resumen(nombre, dc, dv, tipo, args.salida))

    for nombre, filas in [('resumen', resultados), ('fracciones_exactas', exactas),
                          ('sensibilidad_un_parametro', barridos)]:
        guardar_csv(args.salida / f'{nombre}.csv', filas)
    meta = dict(n=args.n, seed=args.seed, grupos=grupos, numpy=np.__version__, datos=datos,
                supuestos=['Igual peso por artículo y reparto entre sus métodos.',
                           'Mo y Re se sortean independientemente dentro de cada grupo.',
                           'GGA reúne Bellus GGA y PBE de Kang/Özçelik; no son cálculos idénticos.',
                           'Varghese solo en escenario exploratorio: EV óptico aproximado.',
                           'Uniforme y normal de Wadhwa son hipótesis, no distribuciones publicadas.',
                           'Los porcentajes no se mezclan en una probabilidad universal.'])
    (args.salida/'metadatos.json').write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding='utf-8')
    for r in resultados:
        print(r['escenario'], ' | '.join(f'{c}: {r[c+"_pct"]:.1f} %' for c in CLASES))


if __name__ == '__main__':
    main()

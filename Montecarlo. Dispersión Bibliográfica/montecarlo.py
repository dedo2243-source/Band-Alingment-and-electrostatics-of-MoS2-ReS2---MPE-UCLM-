"""Dispersión bibliográfica MoS2/ReS2 mediante remuestreo de registros completos.
Ejecutar: python montecarlo.py
Opcional: python montecarlo.py --exploratorio-cinco
No se inventan desviaciones estándar. Consultar LEEME.md para los supuestos.
"""
from pathlib import Path
from itertools import product
import argparse
import csv
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from alineamiento_N1 import cargar, clasificar, CLASES, BASE


def pesos(rows):
    """Igual peso a cada artículo; sus métodos se reparten ese peso.
    No es una estimación de la calidad ni de la frecuencia de muestras reales.
    """
    fuentes = {r['fuente'] for r in rows}
    return np.array([1 / len(fuentes) / sum(t['fuente'] == r['fuente'] for t in rows)
                     for r in rows])


def muestrear(rows, n, rng):
    indices = rng.choice(len(rows), n, p=pesos(rows))
    # Se conserva la pareja Ec-Ev del mismo material, método, capas y artículo.
    ec = np.array([r['Ec_eV'] for r in rows])[indices]
    ev = np.array([r['Ev_eV'] for r in rows])[indices]
    return ev, ec


def resumen(nombre, dc, dv, tipo, salida):
    fr = {c: float(np.mean(tipo == c)) for c in CLASES}
    fig, axs = plt.subplots(1, 3, figsize=(10, 3.1))
    for ax, values, label in zip(axs[:2], [dc, dv], ['ΔEC', 'ΔEV']):
        ax.hist(values, bins=25, color='#b6003c', alpha=.85)
        ax.axvline(0, color='black', lw=.8)
        ax.set(xlabel=f'{label} (ReS₂ − MoS₂), eV', ylabel='Realizaciones')
    axs[2].bar(CLASES, [100*fr[c] for c in CLASES], color=['#156082', '#b6003c', '#b58700', '.5'])
    axs[2].set(ylabel='Fracción del escenario (%)', ylim=(0, 116))
    for i,c in enumerate(CLASES):
        axs[2].text(i, 100*fr[c]+2, f'{100*fr[c]:.1f}', ha='center', fontsize=8)
    fig.suptitle(nombre.replace('_', ' '), fontsize=11)
    fig.tight_layout()
    for ext in ['pdf', 'png']:
        fig.savefig(salida / f'{nombre}.{ext}', dpi=250)
    plt.close(fig)
    return dict(escenario=nombre, **{f'{c}_pct':100*fr[c] for c in CLASES},
                DeltaEc_media=float(np.mean(dc)), DeltaEv_media=float(np.mean(dv)),
                DeltaEc_min=float(np.min(dc)), DeltaEc_max=float(np.max(dc)),
                DeltaEv_min=float(np.min(dv)), DeltaEv_max=float(np.max(dv)))


def enumerar(mo, re):
    """Probabilidad exacta de cada clase bajo los pesos elegidos: control del MC."""
    fr = {c: 0. for c in CLASES}
    for (a, wa), (b, wb) in product(zip(mo, pesos(mo)), zip(re, pesos(re))):
        *_, tipo = clasificar(a['Ev_eV'], a['Ec_eV'], b['Ev_eV'], b['Ec_eV'])
        fr[tipo.item()] += wa*wb
    return fr


def sensibilidad(mo, re, nombre):
    """Barrido un parámetro cada vez, otros en medias ponderadas: diagnóstico,
    NO distribución de errores ni trayectorias físicas de una muestra.
    """
    vm,cm = (np.array([r[k] for r in mo]) for k in ['Ev_eV','Ec_eV'])
    vr,cr = (np.array([r[k] for r in re]) for k in ['Ev_eV','Ec_eV'])
    arrays = [vm,cm,vr,cr]
    centro = [np.dot(v, pesos(mo if i<2 else re)) for i,v in enumerate(arrays)]
    filas=[]
    for i,nom in enumerate(['Ev_Mo','Ec_Mo','Ev_Re','Ec_Re']):
        x=np.linspace(arrays[i].min(), arrays[i].max(),201)
        punto=list(centro);punto[i]=x
        _,_,_,t=clasificar(*punto)
        filas.append(dict(escenario=nombre, parametro=nom, minimo=float(x.min()),
                          maximo=float(x.max()), clases=';'.join(c for c in CLASES if np.any(t==c))))
    return filas


def csv_escribir(path, rows):
    with path.open('w', newline='', encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--n',type=int,default=100000)
    p.add_argument('--seed',type=int,default=2026)
    p.add_argument('--exploratorio-cinco',action='store_true',help='Mezcla condiciones e incluye Varghese condicional; no resultado principal.')
    p.add_argument('--salida',type=Path,default=BASE/'resultados_MC')
    args=p.parse_args()
    if args.n<100: p.error('Usar al menos 100 realizaciones.')
    args.salida.mkdir(parents=True,exist_ok=True)
    d=cargar()
    grupos={'monocapas_GGA': ['GGA'], 'monocapas_HSE06': ['HSE06']}
    if args.exploratorio_cinco:
        grupos['EXPLORATORIO_cinco_articulos']=['GGA','HSE06','experimental','solo_exploratorio']
    resultados=[]; exactas=[]; barridos=[]
    for indice,(nombre,gs) in enumerate(grupos.items()):
        rng=np.random.default_rng(np.random.SeedSequence([args.seed,indice]))
        mo=[r for r in d['registros'] if r['grupo'] in gs and r['material']=='MoS2']
        re=[r for r in d['registros'] if r['grupo'] in gs and r['material']=='ReS2']
        vm,cm=muestrear(mo,args.n,rng);vr,cr=muestrear(re,args.n,rng)
        dc,dv,_,tipo=clasificar(vm,cm,vr,cr)
        resultados.append(resumen(nombre,dc,dv,tipo,args.salida))
        exactas.append(dict(escenario=nombre,**{f'{c}_pct':100*v for c,v in enumerar(mo,re).items()}))
        barridos+=sensibilidad(mo,re,nombre)
    # Wadhwa: VBO y CBO no son independientes. No es el modelo de afinidades de N1.
    w=d['wadhwa_offsets'];mu=w['VBO_Mo_menos_Re_eV'];u=w['mas_menos_eV']
    for nombre,x in [
        ('Wadhwa_uniforme_HIPOTESIS',np.random.default_rng(np.random.SeedSequence([args.seed,10])).uniform(mu-u,mu+u,args.n)),
        ('Wadhwa_normal_HIPOTESIS',np.random.default_rng(np.random.SeedSequence([args.seed,11])).normal(mu,u,args.n))]:
        # Referencia relativa EV_Mo=0; se preservan exactamente ambos gaps.
        dc,dv,_,tipo=clasificar(0.,w['Eg_Mo_eV'],-x,-x+w['Eg_Re_eV'])
        resultados.append(resumen(nombre,dc,dv,tipo,args.salida))
    csv_escribir(args.salida/'resumen.csv',resultados)
    csv_escribir(args.salida/'fracciones_exactas.csv',exactas)
    csv_escribir(args.salida/'sensibilidad_un_parametro.csv',barridos)
    meta=dict(n=args.n,seed=args.seed,grupos=grupos,numpy=np.__version__,datos=d,
              supuestos=['Remuestreo discreto: igual peso por fuente y reparto entre sus métodos.',
                         'Mo y Re se seleccionan independientemente dentro de cada grupo.',
                         'GGA reúne Bellus GGA y PBE de Kang/Özçelik; no son cálculos idénticos.',
                         'Varghese solo en escenario exploratorio explícito: EV óptico aproximado.',
                         'Uniforme y normal de Wadhwa son dos interpretaciones, no PDFs publicadas.',
                         'No se combinan todos los porcentajes en una probabilidad universal.'])
    (args.salida/'metadatos.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf-8')
    for r in resultados: print(r)
    print('Fracciones condicionales al modelo de muestreo; más sorteos no equivalen a más artículos.')


if __name__=='__main__':
    main()

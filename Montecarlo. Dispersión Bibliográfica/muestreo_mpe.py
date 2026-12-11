"""Monte Carlo del alineamiento MoS2/ReS2. Energias en eV.

Ejecutar: python muestreo_mpe.py
Dependencias: numpy, matplotlib. Consultar LEEME.md antes de interpretar.
Las distribuciones son HIPOTESIS; los articulos NO proporcionan sus PDF.
"""
from pathlib import Path
import argparse
import csv
import json
import math
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

CLASES = ['I', 'II', 'III', 'Frontera']
COLORES = ['#2878b5', '#e88724', '#b64b67', '#999999']


def clasificar(ev_a, ec_a, ev_b, ec_b, tol=1e-10):
    """A=MoS2, B=ReS2. Prioridad: gap roto, fronteras, I/II.

    'tol' es tolerancia numerica, NO incertidumbre experimental.
    Admite arrays; exige gaps individuales positivos y energias finitas.
    """
    va, ca, vb, cb = np.broadcast_arrays(ev_a, ec_a, ev_b, ec_b)
    if not all(np.isfinite(v).all() for v in (va, ca, vb, cb)):
        raise ValueError('Hay energias no finitas.')
    if np.any(ca <= va) or np.any(cb <= vb):
        raise ValueError('Cada material debe tener gap positivo.')
    dc, dv = cb - ca, vb - va
    gap = np.minimum(ca, cb) - np.maximum(va, vb)
    tipo = np.full(gap.shape, 'Frontera', dtype='<U8')
    tipo[gap < -tol] = 'III'
    regular = (gap > tol) & (np.abs(dc) > tol) & (np.abs(dv) > tol)
    tipo[regular & (dc * dv < 0)] = 'I'
    tipo[regular & (dc * dv > 0)] = 'II'
    return dc, dv, gap, tipo


def desde_vbo(x, eg_a, eg_b):
    """x=EV_MoS2-EV_ReS2 (convencion de Wadhwa).

    EV_MoS2=0 es una referencia relativa, no el vacio.
    Se conserva exactamente CBO=VBO+Eg_MoS2-Eg_ReS2.
    """
    x = np.asarray(x)
    va = np.zeros_like(x)
    ca = va + eg_a
    vb = -x
    cb = vb + eg_b
    return clasificar(va, ca, vb, cb)


def desde_bellus(s, b):
    """Desplazamiento rigido hipotetico de ambas bandas de ReS2.

    Mantiene gaps fijos; no simula de forma autoconsistente carga o strain.
    """
    s = np.asarray(s)
    va = np.full_like(s, b['Ev_MoS2'])
    ca = np.full_like(s, b['Ec_MoS2'])
    return clasificar(va, ca, b['Ev_ReS2'] + s, b['Ec_ReS2'] + s)


def wilson(k, n):
    """Intervalo Wilson 95% SOLO del error numerico de Monte Carlo."""
    z = 1.959963984540054
    p = k / n
    centro = (p + z*z/(2*n)) / (1 + z*z/n)
    radio = z * math.sqrt(p*(1-p)/n + z*z/(4*n*n)) / (1 + z*z/n)
    return max(0., centro-radio), min(1., centro+radio)


def guardar_csv(path, filas):
    with path.open('w', newline='', encoding='utf-8-sig') as f:
        writer = csv.DictWriter(f, fieldnames=list(filas[0]))
        writer.writeheader()
        writer.writerows(filas)


def analizar(nombre, etiqueta, entrada, datos, destino, guardar_muestras):
    dc, dv, gap, tipo = datos
    n = len(tipo)
    filas = []
    for clase in CLASES:
        k = int(np.sum(tipo == clase))
        lo, hi = wilson(k, n)
        filas.append(dict(escenario=nombre, clase=clase, n=n, cuenta=k,
                          porcentaje=100*k/n, MC95_inferior_pct=100*lo,
                          MC95_superior_pct=100*hi))
    estadisticas = []
    for magnitud, v in [('DeltaEc_Re_menos_Mo', dc),
                        ('DeltaEv_Re_menos_Mo', dv), ('gap_global', gap)]:
        q = np.quantile(v, [0.025, 0.5, 0.975])
        estadisticas.append(dict(escenario=nombre, magnitud= magnitud,
                                 media_eV=float(v.mean()), sd_eV=float(v.std(ddof=1)),
                                 q025_eV=q[0], mediana_eV=q[1], q975_eV=q[2]))
    if guardar_muestras:
        with (destino / f'muestras_{nombre}.csv').open('w', newline='', encoding='utf-8') as f:
            w = csv.writer(f)
            w.writerow(['entrada_eV', 'DeltaEc_Re_menos_Mo_eV',
                        'DeltaEv_Re_menos_Mo_eV', 'gap_global_eV', 'tipo'])
            w.writerows(zip(entrada, dc, dv, gap, tipo))
    fig, axs = plt.subplots(1, 3, figsize=(13, 3.9))
    axs[0].hist(dc, bins=70, alpha=.7, label='Delta Ec')
    axs[0].hist(dv, bins=70, alpha=.7, label='Delta Ev')
    axs[0].axvline(0, color='black', linewidth=.8)
    axs[0].set(xlabel='Offset ReS2 - MoS2 (eV)', ylabel='Numero de muestras')
    axs[0].legend()
    for clase, color in zip(CLASES, COLORES):
        ix = np.flatnonzero(tipo == clase)[::max(1, n//3500)]
        axs[1].scatter(dc[ix], dv[ix], s=6, color=color, label=clase)
    axs[1].axhline(0, color='black', linewidth=.8)
    axs[1].axvline(0, color='black', linewidth=.8)
    axs[1].set(xlabel='Delta Ec (eV)', ylabel='Delta Ev (eV)')
    axs[1].legend(title='Tipo')
    porcentajes = [r['porcentaje'] for r in filas]
    axs[2].bar(CLASES, porcentajes, color=COLORES)
    axs[2].set(ylabel='Fraccion del escenario (%)', ylim=(0, 110))
    for i, p in enumerate(porcentajes):
        axs[2].text(i, p+2, f'{p:.2f}%', ha='center', fontsize=9)
    fig.suptitle(etiqueta, fontsize=11)
    fig.tight_layout()
    for ext in ['png', 'pdf']:
        fig.savefig(destino / f'{nombre}.{ext}', dpi=180)
    plt.close(fig)
    print(nombre, '|', ', '.join(f"{r['clase']}: {r['porcentaje']:.3f}%" for r in filas))
    return filas, estadisticas


def comprobar():
    # Casos conocidos: I en B, I en A, II en ambos sentidos, III en ambos sentidos.
    casos = [(0, 3, 1, 2, 'I'), (1, 2, 0, 3, 'I'),
             (0, 2, 1, 3, 'II'), (1, 3, 0, 2, 'II'),
             (0, 1, 2, 3, 'III'), (2, 3, 0, 1, 'III'),
             (0, 2, 0, 3, 'Frontera'), (0, 1, 1, 2, 'Frontera')]
    for va, ca, vb, cb, esperado in casos:
        assert clasificar(va, ca, vb, cb)[3].item() == esperado
    x = np.array([-.3, -.1, .12, 1.6])
    dc, dv, _, tipo = desde_vbo(x, 1.73, 1.55)
    assert np.allclose(dc-dv, -.18)
    assert list(tipo) == ['II', 'I', 'II', 'III']
    # Trasladar todas las energias no cambia offsets ni clasificacion.
    assert clasificar(10, 12, 11, 13)[3].item() == 'II'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--n', type=int, default=100_000)
    parser.add_argument('--seed', type=int, default=2026)
    parser.add_argument('--bellus-window', type=float, default=0.20,
                        help='Semianchura HIPOTETICA de s uniforme, en eV.')
    parser.add_argument('--datos', type=Path, default=Path(__file__).with_name('datos_papers.json'))
    parser.add_argument('--salida', type=Path, default=Path('resultados'))
    parser.add_argument('--guardar-muestras', action='store_true')
    args = parser.parse_args()
    if args.n < 2 or not np.isfinite(args.bellus_window) or args.bellus_window < 0:
        parser.error('n debe ser >=2 y bellus-window finito y >=0.')
    comprobar()
    d = json.loads(args.datos.read_text(encoding='utf-8'))
    w, b = d['Wadhwa'], d['Bellus']
    rng = np.random.default_rng(args.seed)
    args.salida.mkdir(parents=True, exist_ok=True)
    mu, u = w['VBO_Mo_menos_Re'], w['mas_menos_publicado']
    print('HIPOTESIS: gaps fijos; escenarios separados; no son probabilidades universales.')
    nominales = []
    for nombre, datos in [
        ('Bellus_nominal', desde_bellus(np.array([0.]), b)),
        ('Wadhwa_XPS_nominal', desde_vbo(np.array([mu]), w['Eg_MoS2'], w['Eg_ReS2'])),
        ('Wadhwa_afinidad_nominal', clasificar(
            -w['chi_MoS2']-w['Eg_MoS2'], -w['chi_MoS2'],
            -w['chi_ReS2']-w['Eg_ReS2'], -w['chi_ReS2']))]:
        dc, dv, g, t = datos
        nominales.append(dict(escenario=nombre, DeltaEc_eV=float(np.asarray(dc).item()),
                             DeltaEv_eV=float(np.asarray(dv).item()),
                             gap_global_eV=float(np.asarray(g).item()), tipo=np.asarray(t).item()))
    guardar_csv(args.salida / 'nominales.csv', nominales)
    escenarios = [
        ('wadhwa_uniforme', 'Wadhwa: VBO uniforme en [0.02, 0.22] eV; HIPOTESIS',
         rng.uniform(mu-u, mu+u, args.n), 'w'),
        ('wadhwa_normal_sigma010', 'Wadhwa: VBO normal, sigma=0.10 eV; HIPOTESIS',
         rng.normal(mu, u, args.n), 'w'),
        ('wadhwa_normal_k2', 'Wadhwa: VBO normal, sigma=0.05 eV (k=2 supuesto); HIPOTESIS',
         rng.normal(mu, u/2, args.n), 'w'),
        ('bellus_sensibilidad', f'Bellus: desplazamiento s uniforme +/-{args.bellus_window:g} eV; HIPOTETICO',
         rng.uniform(-args.bellus_window, args.bellus_window, args.n), 'b')]
    filas, stats = [], []
    for nombre, etiqueta, x, origen in escenarios:
        datos = desde_vbo(x, w['Eg_MoS2'], w['Eg_ReS2']) if origen == 'w' else desde_bellus(x, b)
        f, s = analizar(nombre, etiqueta, x, datos, args.salida, args.guardar_muestras)
        filas.extend(f); stats.extend(s)
    guardar_csv(args.salida / 'fracciones.csv', filas)
    guardar_csv(args.salida / 'estadisticas.csv', stats)
    # Barrido de semianchuras para no depender de una sola hipotesis arbitraria.
    barrido = []
    z = rng.uniform(-1, 1, args.n)
    for h in [0., .05, .10, .13, .15, .20, .25, .30, .40]:
        t = desde_bellus(h*z, b)[3]
        barrido.append(dict(semianchura_s_eV=h, **{c:float(np.mean(t==c)*100) for c in CLASES}))
    guardar_csv(args.salida / 'sensibilidad_bellus.csv', barrido)
    fig, ax = plt.subplots(figsize=(7,4))
    for c, color in zip(CLASES, COLORES):
        ax.plot([r['semianchura_s_eV'] for r in barrido], [r[c] for r in barrido], 'o-', label=c, color=color)
    ax.set(xlabel='Semianchura hipotetica del desplazamiento s (eV)',
           ylabel='Fraccion (%)', title='Bellus: sensibilidad; no incertidumbre publicada', ylim=(-2,102))
    ax.legend(title='Tipo');fig.tight_layout()
    fig.savefig(args.salida/'barrido_bellus.png', dpi=180);plt.close(fig)
    meta = dict(n=args.n, seed=args.seed, bellus_window=args.bellus_window,
                numpy=np.__version__, matplotlib=matplotlib.__version__, datos=d,
                supuestos=['Gaps fijos; no se conoce aqui su incertidumbre.',
                           'La distribucion del +/-0.10 eV no esta especificada en el pasaje revisado.',
                           'Offsets correlacionados por construccion; no se muestrean por separado.',
                           'Bellus: desplazamiento rigido elegido por el usuario, no medido.',
                           'Wilson mide solo error de Monte Carlo, no incertidumbre fisica total.'])
    (args.salida/'metadatos.json').write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding='utf-8')
    print('Resultados en:', args.salida.resolve())


if __name__ == '__main__':
    main()

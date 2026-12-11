"""N1: alineamiento respecto al vacío. No resuelve electrostática del contacto.
Ejecutar: python alineamiento_N1.py --caso bellus
Solo requiere numpy y matplotlib. Los datos se leen del JSON adjunto.
"""
from pathlib import Path
import argparse
import csv
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parent
CASOS = {
    'bellus': ('bellus_mo', 'bellus_re'),
    'ozcelik_pbe': ('oz_pbe_mo', 'oz_pbe_re'),
    'ozcelik_hse': ('oz_hse_mo', 'oz_hse_re'),
    'wadhwa': ('wadhwa_mo', 'wadhwa_re'),
    'kang_oz_pbe': ('kang_pbe_mo', 'oz_pbe_re'),
    'kang_oz_hse': ('kang_hse_mo', 'oz_hse_re'),
}
CLASES = ['I', 'II', 'III', 'Frontera']


def cargar():
    return json.loads((BASE / 'datos_cinco_articulos.json').read_text(encoding='utf-8'))


def clasificar(ev_mo, ec_mo, ev_re, ec_re, tol=1e-10):
    """Admite escalares o arrays. El tipo III tiene prioridad sobre I/II."""
    vm, cm, vr, cr = np.broadcast_arrays(ev_mo, ec_mo, ev_re, ec_re)
    if not all(np.isfinite(a).all() for a in (vm, cm, vr, cr)):
        raise ValueError('Las energías deben ser finitas.')
    if np.any(cm <= vm) or np.any(cr <= vr):
        raise ValueError('Cada material debe tener gap positivo.')
    dc, dv = cr - cm, vr - vm
    gap = np.minimum(cm, cr) - np.maximum(vm, vr)
    tipo = np.full(gap.shape, 'Frontera', dtype='<U8')
    tipo[gap < -tol] = 'III'
    regular = (gap > tol) & (np.abs(dc) > tol) & (np.abs(dv) > tol)
    tipo[regular & (dc * dv < 0)] = 'I'
    tipo[regular & (dc * dv > 0)] = 'II'
    return dc, dv, gap, tipo


def calcular(mo, re):
    return clasificar(mo['Ev_eV'], mo['Ec_eV'], re['Ev_eV'], re['Ec_eV'])


def dibujar(mo, re, caso, salida):
    dc, dv, gap, tipo = calcular(mo, re)
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.7), sharey=True)
    for ax, titulo in zip(axs, ['Materiales aislados', f'Alineamiento ideal: tipo {tipo.item()}']):
        for x, r, color in [(0, mo, '#156082'), (1, re, '#b6003c')]:
            ev, ec = r['Ev_eV'], r['Ec_eV']
            ax.fill_between([x-.31, x+.31], ev, ec, color=color, alpha=.08)
            ax.hlines([ev, ec], x-.31, x+.31, color=color, lw=2.5)
            ax.text(x, ec+.035, f'$E_C={ec:.2f}$', ha='center', fontsize=15)
            ax.text(x, ev-.17, f'$E_V={ev:.2f}$', ha='center', fontsize=15)
            if r['Phi_eV'] is not None:
                ef = -r['Phi_eV']
                ax.hlines(ef, x-.26, x+.26, color=color, ls=':', lw=1.2)
                ax.text(x, ef+.025, f'$E_F={ef:.2f}$', ha='center', fontsize=12)
        ax.set(xticks=[0, 1], xticklabels=['MoS₂', 'ReS₂'], xlim=(-.48, 1.48), title=titulo)
        ax.tick_params(labelsize=12)
        ax.title.set_fontsize(14)
        ax.grid(axis='y', alpha=.15)
        ax.spines[['top', 'right']].set_visible(False)
    for key in ['Ec_eV', 'Ev_eV']:
        axs[1].plot([.31, .69], [mo[key], re[key]], ls='--', color='.5', lw=1)
    axs[0].set_ylabel('Energía respecto al vacío (eV)', fontsize=12)
    axs[0].set_ylim(min(mo['Ev_eV'], re['Ev_eV'])-.28, max(mo['Ec_eV'], re['Ec_eV'])+.3)
    fig.suptitle(f'{caso} | ΔEC={dc:+.2f} eV; ΔEV={dv:+.2f} eV', fontsize=14)
    fig.text(.5, .012, 'Evac = 0. Regla del vacío; sin dipolos, curvatura de bandas ni transferencia calculada.', ha='center', fontsize=8)
    fig.tight_layout(rect=(0, .04, 1, .95))
    for ext in ['pdf', 'png']:
        fig.savefig(salida / f'N1_{caso}.{ext}', dpi=250)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--caso', choices=list(CASOS), default='bellus')
    p.add_argument('--salida', type=Path, default=BASE / 'resultados_N1')
    args = p.parse_args()
    args.salida.mkdir(parents=True, exist_ok=True)
    rows = {r['id']: r for r in cargar()['registros']}
    tabla = []
    for nombre, (a, b) in CASOS.items():
        mo, re = rows[a], rows[b]
        dc, dv, gap, tipo = calcular(mo, re)
        tabla.append(dict(caso=nombre, fuente_Mo=mo['fuente'], fuente_Re=re['fuente'],
                          DeltaEc_eV=float(dc), DeltaEv_eV=float(dv),
                          gap_global_eV=float(gap), tipo=tipo.item()))
    with (args.salida / 'alineamientos.csv').open('w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, fieldnames=tabla[0].keys()); w.writeheader(); w.writerows(tabla)
    a, b = CASOS[args.caso]
    dibujar(rows[a], rows[b], args.caso, args.salida)
    print(next(r for r in tabla if r['caso'] == args.caso))
    print('El tipo de bandas I/II/III no determina el dopaje n/p ni la carga transferida.')
    print('Salida:', args.salida)


if __name__ == '__main__':
    main()

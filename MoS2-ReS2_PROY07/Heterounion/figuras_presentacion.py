"""Reconstrucción de las figuras de bandas y capas de las diapositivas 7 y 11."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from alineamiento_N1 import cargar
from bandas_curvadas import perfil

BASE = Path(__file__).resolve().parent
SALIDA = BASE/'resultados_presentacion'


def guardar(fig, nombre):
    for ext in ('png', 'pdf'):
        fig.savefig(SALIDA/f'{nombre}.{ext}', dpi=250)
    plt.close(fig)


def bandas():
    rows = {r['id']: r for r in cargar()['registros']}
    materiales = [rows['wadhwa_mo'], rows['wadhwa_re']]
    phi1, phi2 = [r['Phi_eV'] for r in materiales]
    f = perfil(phi1, phi2, 10, 10, .65, 6, 6, 1)
    fig, axs = plt.subplots(1, 2, figsize=(11.03, 4.73), sharey=True)
    fig.subplots_adjust(left=.094, right=.989, top=.907, bottom=.263, wspace=.059)
    for j, ax in enumerate(axs):
        ax.axvspan(0, .65, color='#d7cba9', alpha=.85)
        for i, r, color, etiqueta in zip((0, 2), materiales, ('#13799e', '#b51048'), ('MoS₂', 'ReS₂')):
            x = f['x'][i]*1e9
            # En el panel aislado no hay curvatura: el potencial es cero.
            psi = f['psi'][i] if j else np.zeros_like(x)
            ec, ev = r['Ec_eV']-psi, r['Ev_eV']-psi
            ax.plot(x, ec, color=color, lw=3)
            ax.plot(x, ev, color=color, lw=3, ls='--')
            ax.fill_between(x, ev, ec, color=color, alpha=.08)
            ax.text(x.mean(), -6.72, etiqueta, ha='center', color=color, fontsize=15, weight='bold')
            if not j:
                ax.plot(x, np.full_like(x, -r['Phi_eV']), color=color, ls='-.', lw=1.6)
                ax.text(x.mean()-12, -r['Phi_eV']+.03, r'$E_{F,Mo}$' if i == 0 else r'$E_{F,Re}$', fontsize=14)
        if j:
            ax.axhline(-phi1, color='black', ls='-.', lw=1.6)
            ax.text(30, -phi1+.03, r'$E_F$', fontsize=14)
        ax.set(xlim=(-77, 77.65), ylim=(-6.90, -4.35), xticks=[-60,-30,0,30,60], xlabel='x (nm)')
        ax.xaxis.label.set_size(14)
        ax.tick_params(labelsize=14)
        ax.grid(axis='y', alpha=.15)
        ax.spines[['top', 'right']].set_visible(False)
    axs[0].set_ylabel('Energía (eV)', fontsize=14)
    axs[0].set_title('(a) Aislados · vacío común', fontsize=18)
    axs[1].set_title(r'(b) Contacto · $E_F$ común', fontsize=18)
    fig.text(.5, .045, 'Continua: conducción · Discontinua: valencia · Trazo-punto: Fermi', ha='center', fontsize=13)
    guardar(fig, 'bandas_poster')


def capas():
    # Lectura aproximada de la gráfica de capas de la diapositiva 11.
    with (BASE/'capas_mos2.csv').open(encoding='utf-8') as f:
        datos = list(csv.DictReader(f))
    etiquetas = [r['capas'] for r in datos]
    ec = np.array([float(r['Ec_eV']) for r in datos])
    ev = np.array([float(r['Ev_eV']) for r in datos])
    x = np.arange(len(datos))
    azul, violeta, gris = '#496da8', '#9360a9', '#454d69'
    fig, ax = plt.subplots(figsize=(11.26, 6.55))
    fig.subplots_adjust(left=.16, right=.98, bottom=.15, top=.96)
    ax.fill_between(x, ev, ec, color=azul, alpha=.14)
    ax.plot(x, ec, 'o-', color=azul, lw=5, ms=14)
    ax.plot(x, ev, 's-', color=violeta, lw=5, ms=14)
    ax.text(.10, -4.16, 'Conducción', fontsize=22, color=azul, weight='bold')
    ax.text(1.43, -5.82, 'Valencia', fontsize=22, color=violeta, weight='bold')
    for i, label in [(0, '1,59 eV'), (3, '≈0,88 eV')]:
        ax.annotate('', xy=(i, ec[i]-.05), xytext=(i, ev[i]+.05), arrowprops=dict(arrowstyle='<->', color=gris, lw=2))
        ax.text(i+.12 if i == 0 else i-.56, (ec[i]+ev[i])/2, label, fontsize=20, color=gris, va='center')
    ax.set(xticks=x, xticklabels=etiquetas, xlim=(-.16, 3.17), ylim=(-6.07,-4.02), ylabel='Energía respecto al vacío (eV)')
    ax.yaxis.label.set_size(22)
    ax.tick_params(labelsize=21, colors='#36394c')
    ax.grid(axis='y', alpha=.22)
    ax.spines[['top','right']].set_visible(False)
    for s in ('left','bottom'):
        ax.spines[s].set_color('#9e9ab3')
    guardar(fig, 'capas_mos2_aproximadas')


if __name__ == '__main__':
    SALIDA.mkdir(exist_ok=True)
    bandas()
    capas()
    print('Guardado en', SALIDA)

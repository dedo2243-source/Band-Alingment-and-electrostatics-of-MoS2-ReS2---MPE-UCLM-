# Bandas de MoS2 y ReS2 antes y después del contacto.
from pathlib import Path
import json
import numpy as np
import matplotlib.pyplot as plt

carpeta = Path(__file__).resolve().parent
salida = carpeta / 'figuras'
salida.mkdir(exist_ok=True)
datos = json.loads((carpeta / 'datos_bibliograficos.json').read_text(encoding='utf-8'))
registros = {r['id']: r for r in datos['registros']}
mo = registros['wadhwa_mo']
re = registros['wadhwa_re']
materiales = [mo, re]
phi1, phi2 = mo['Phi_eV'], re['Phi_eV']

# Parámetros ilustrativos: longitudes en nm y permitividades relativas.
l_mo, l_re = 10, 10
d = 0.65
eps_mo, eps_re, eps_vdw = 6, 6, 1

# El Fermi común fija el salto de potencial lejos de la interfaz.
V = phi1 - phi2
A = V / (1 + eps_mo*l_re/(eps_re*l_mo) + eps_mo*d/(eps_vdw*l_mo))
B = -eps_mo*l_re*A/(eps_re*l_mo)

# El potencial decae exponencialmente dentro de cada material.
x_mo = np.linspace(-7*l_mo, 0, 500)
x_re = np.linspace(d, d + 7*l_re, 500)
psi_mo = A * np.exp(x_mo/l_mo)
psi_re = V + B * np.exp(-(x_re-d)/l_re)

# Dibujamos las bandas aisladas y en contacto (E = E inicial - psi).
fig, axs = plt.subplots(1, 2, figsize=(11.03, 4.73), sharey=True)
fig.subplots_adjust(left=.094, right=.989, top=.907, bottom=.263, wspace=.059)
for j, ax in enumerate(axs):
    ax.axvspan(0, d, color='#d7cba9', alpha=.85)
    for i, (x, potencial, r, color, etiqueta) in enumerate(zip(
            [x_mo, x_re], [psi_mo, psi_re], materiales,
            ['#13799e', '#b51048'], ['MoS₂', 'ReS₂'])):
        # En el panel aislado no hay curvatura: el potencial es cero.
        psi = potencial if j else np.zeros_like(x)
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

# Guardamos la figura en los dos formatos.
for ext in ['png', 'pdf']:
    fig.savefig(salida / f'bandas_poster.{ext}', dpi=250)

# Cambiar a True si queremos ver también potencial, campo y carga.
ver_electrostatica = False
if ver_electrostatica:
    eps0 = 8.8541878128e-12
    x_gap = np.linspace(0, d, 80)
    pendiente = eps_mo*A/(eps_vdw*l_mo)
    psi_gap = A + pendiente*x_gap
    # Derivadas del potencial, pasando las longitudes de nm a metros.
    campo = [-psi_mo/(l_mo*1e-9), np.full_like(x_gap, -pendiente*1e9),
             (psi_re-V)/(l_re*1e-9)]
    carga = [-eps0*eps_mo*psi_mo/(l_mo*1e-9)**2, np.zeros_like(x_gap),
             -eps0*eps_re*(psi_re-V)/(l_re*1e-9)**2]
    sigma = -eps0*eps_mo*A/(l_mo*1e-9)
    fig, axs = plt.subplots(2, 2, figsize=(13, 9))
    for ax in axs.flat:
        ax.axvspan(0, d, color='#eee5cd')
        ax.grid(alpha=.15)
        ax.set_xlabel('Coordenada normal a las capas (nm)')
    band, pot, field, charge = axs.flat
    for x, psi, r, c in zip([x_mo, x_re], [psi_mo, psi_re], materiales, ['#1479a5', '#ba1249']):
        ec, ev = r['Ec_eV']-psi, r['Ev_eV']-psi
        band.plot(x, ec, color=c, lw=2.3, label=r['material']+' Ec')
        band.plot(x, ev, color=c, lw=2.3, ls='--', label=r['material']+' Ev')
        band.fill_between(x, ev, ec, color=c, alpha=.07)
        band.hlines([r['Ec_eV'], r['Ev_eV']], x.min(), x.max(), color=c, alpha=.35, ls=':')
    band.axhline(-phi1, color='black', ls='-.', label='EF común')
    band.set(title='Bandas en contacto; punteadas: aisladas', ylabel='Energía (eV); vacío remoto de MoS₂ = 0')
    band.legend(fontsize=8, ncol=2, loc='lower right')
    for x, psi, e, rho, c in zip([x_mo, x_gap, x_re], [psi_mo, psi_gap, psi_re], campo, carga,
                                  ['#1479a5', '#aa8a38', '#ba1249']):
        pot.plot(x, psi, color=c, lw=2)
        field.plot(x, e/1e6, color=c, lw=2)
        charge.plot(x, rho/1e6, color=c, lw=2)
    pot.set(title=f'Potencial: ψ derecha − ψ izquierda = {V:+.3f} V', ylabel='ψ (V)')
    field.set(title='Campo eléctrico E = −dψ/dx', ylabel='Campo (MV/m)')
    charge.set(title=f'Carga integrada Mo: {sigma*1e3:+.3f} mC/m²; Re: opuesta', ylabel='ρ (10⁶ C/m³)')
    fig.suptitle('MoS₂ / ReS₂ · wadhwa · apantallamiento lineal 1D', fontsize=17)
    fig.tight_layout(rect=(0, .04, 1, .95))
    fig.text(.08, .015, 'λ y ε: parámetros ilustrativos. Zona beige: separación vdW, sin bandas asignadas. Modelo efectivo, no cálculo atomístico.', fontsize=9)
    for ext in ['png', 'pdf']:
        fig.savefig(salida / f'bandas_wadhwa.{ext}', dpi=220)

plt.show()

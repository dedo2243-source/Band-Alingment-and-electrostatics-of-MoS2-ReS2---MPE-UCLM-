"""Modelo 1D de apantallamiento y separación de van der Waals."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
import numpy as np

BASE = Path(__file__).resolve().parent
EPS0 = 8.8541878128e-12
CASOS = {'wadhwa': ('wadhwa_mo', 'wadhwa_re'),
         'bellus': ('bellus_mo', 'bellus_re'),
         'ozcelik_pbe': ('oz_pbe_mo', 'oz_pbe_re'),
         'ozcelik_hse': ('oz_hse_mo', 'oz_hse_re')}


def perfil(phi1, phi2, l1, l2, d, er1, er2, erg):
    # Recibimos longitudes en nm y resolvemos las ecuaciones en unidades SI.
    if not np.isfinite([phi1, phi2, l1, l2, d, er1, er2, erg]).all() or min(l1, l2, er1, er2, erg) <= 0 or d < 0:
        raise ValueError('Longitudes o permitividades no válidas.')
    L1, L2, D = np.array([l1, l2, d])*1e-9
    e1, e2, eg = EPS0*np.array([er1, er2, erg])
    # El Fermi común fija la diferencia de potencial lejos de la unión.
    V = phi1-phi2
    A = V/(1+e1*L2/(e2*L1)+e1*D/(eg*L1))
    B = -e1*L2*A/(e2*L1)
    x1 = np.linspace(-7*L1, 0, 500)
    x2 = np.linspace(D, D+7*L2, 500)
    xg = np.linspace(0, D, 80)
    # Exponenciales en los materiales y potencial lineal en el hueco vdW.
    p1 = A*np.exp(x1/L1)
    p2 = V+B*np.exp(-(x2-D)/L2)
    pg = A+e1*A*xg/(eg*L1)
    E1, E2 = -p1/L1, (p2-V)/L2
    Eg = np.full_like(xg, -e1*A/(eg*L1))
    # Campo y densidad de carga salen de las derivadas del potencial.
    r1, r2 = -e1*p1/L1**2, -e2*(p2-V)/L2**2
    return dict(x=[x1, xg, x2], psi=[p1, pg, p2], E=[E1, Eg, E2],
                rho=[r1, np.zeros_like(xg), r2], V=V, A=A, B=B,
                sigma1=-e1*A/L1, sigma2=-e2*B/L2,
                salto_vdw=e1*A*D/(eg*L1))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--caso', choices=CASOS, default='wadhwa')
    p.add_argument('--phi-mo', type=float)
    p.add_argument('--phi-re', type=float)
    p.add_argument('--l-mo', type=float, default=10)
    p.add_argument('--l-re', type=float, default=10)
    p.add_argument('--d', type=float, default=.65)
    p.add_argument('--eps-mo', type=float, default=6)
    p.add_argument('--eps-re', type=float, default=6)
    p.add_argument('--eps-gap', type=float, default=1)
    modo = p.add_mutually_exclusive_group()
    modo.add_argument('--ventana', action='store_true', help='Abrir los deslizadores interactivos.')
    modo.add_argument('--sin-ventana', action='store_true', help='Exportar sin abrir ventana (por defecto).')
    p.add_argument('--salida', type=Path, default=BASE/'resultados_curvatura')
    a = p.parse_args()
    if not a.ventana:
        matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.widgets import Slider, Button

    datos = json.loads((BASE/'datos_bibliograficos.json').read_text(encoding='utf-8'))
    rows = {r['id']: r for r in datos['registros']}
    mo, re = [rows[k] for k in CASOS[a.caso]]
    phi1 = mo['Phi_eV'] if a.phi_mo is None else a.phi_mo
    phi2 = re['Phi_eV'] if a.phi_re is None else a.phi_re
    if phi1 is None or phi2 is None:
        p.error('Faltan funciones de trabajo: indica --phi-mo y --phi-re como hipótesis.')
    perfil(phi1, phi2, a.l_mo, a.l_re, a.d, a.eps_mo, a.eps_re, a.eps_gap)

    fig, axes = plt.subplots(2, 2, figsize=(13, 9))
    fig.subplots_adjust(left=.08, right=.96, top=.89, bottom=.24, hspace=.37, wspace=.27)
    sliders = []
    for i, (name, lo, hi, val) in enumerate([
        ('λ MoS₂ (nm)', .2, max(40, a.l_mo), a.l_mo),
        ('λ ReS₂ (nm)', .2, max(40, a.l_re), a.l_re),
        ('Separación vdW (nm)', 0, max(2, a.d), a.d)]):
        sliders.append(Slider(fig.add_axes([.25, .13-i*.035, .48, .018]), name, lo, hi, valinit=val))

    def calcular():
        l1, l2, d = [s.val for s in sliders]
        return perfil(phi1, phi2, l1, l2, d, a.eps_mo, a.eps_re, a.eps_gap)

    def actualizar(_=None):
        f = calcular()
        d = sliders[2].val
        for ax in axes.flat:
            ax.clear()
            ax.axvspan(0, d, color='#eee5cd')
            ax.grid(alpha=.15)
            ax.set_xlabel('Coordenada normal a las capas (nm)')
        band, pot, field, charge = axes.flat
        # Las dos bandas se desplazan juntas por la energía electrostática -eψ.
        for i, r, c in [(0, mo, '#1479a5'), (2, re, '#ba1249')]:
            x, psi = f['x'][i]*1e9, f['psi'][i]
            ec, ev = r['Ec_eV']-psi, r['Ev_eV']-psi
            band.plot(x, ec, color=c, lw=2.3, label=r['material']+' Ec')
            band.plot(x, ev, color=c, lw=2.3, ls='--', label=r['material']+' Ev')
            band.fill_between(x, ev, ec, color=c, alpha=.07)
            band.hlines([r['Ec_eV'], r['Ev_eV']], x.min(), x.max(), color=c, alpha=.35, ls=':')
        band.axhline(-phi1, color='black', ls='-.', label='EF común')
        band.set(title='Bandas en contacto; punteadas: aisladas', ylabel='Energía (eV); vacío remoto de MoS₂ = 0')
        band.legend(fontsize=8, ncol=2, loc='lower right')
        for i, c in enumerate(['#1479a5', '#aa8a38', '#ba1249']):
            x = f['x'][i]*1e9
            pot.plot(x, f['psi'][i], color=c, lw=2)
            field.plot(x, f['E'][i]/1e6, color=c, lw=2)
            charge.plot(x, f['rho'][i]/1e6, color=c, lw=2)
        pot.set(title=f'Potencial: ψ derecha − ψ izquierda = {f["V"]:+.3f} V', ylabel='ψ (V)')
        field.set(title='Campo eléctrico E = −dψ/dx', ylabel='Campo (MV/m)')
        charge.set(title=f'Carga integrada Mo: {f["sigma1"]*1e3:+.3f} mC/m²; Re: opuesta', ylabel='ρ (10⁶ C/m³)')
        fig.suptitle(f'MoS₂ / ReS₂ · {a.caso} · apantallamiento lineal 1D', fontsize=17)
        fig.canvas.draw_idle()

    def guardar(_=None):
        a.salida.mkdir(parents=True, exist_ok=True)
        f = calcular()
        l1, l2, d = [s.val for s in sliders]
        for ext in ['png', 'pdf']:
            fig.savefig(a.salida/f'bandas_{a.caso}.{ext}', dpi=220)
        metadata = dict(caso=a.caso, materiales=[mo, re], fuentes=datos['fuentes'], phi_mo=phi1, phi_re=phi2,
                        phi_sustituida=[a.phi_mo is not None, a.phi_re is not None], l_mo_nm=l1, l_re_nm=l2, d_nm=d,
                        eps_r=[a.eps_mo, a.eps_gap, a.eps_re], potencial_contacto_V=f['V'],
                        carga_Mo_C_m2=f['sigma1'], carga_Re_C_m2=f['sigma2'],
                        alcance='Lineal, continuo, semiinfinito; longitudes y epsilon supuestas. No Poisson-Fermi 2D ni ajuste KPFM.')
        (a.salida/'parametros.json').write_text(json.dumps(metadata, indent=2, ensure_ascii=False), encoding='utf-8')
        with (a.salida/'perfiles.csv').open('w', newline='', encoding='utf-8') as out:
            w = csv.writer(out)
            w.writerow(['region', 'x_nm', 'psi_V', 'E_V_m', 'rho_C_m3'])
            for i, region in enumerate(['MoS2', 'vdW', 'ReS2']):
                w.writerows((region, x, psi, E, rho) for x, psi, E, rho in
                            zip(f['x'][i]*1e9, f['psi'][i], f['E'][i], f['rho'][i]))
        print('Guardado en', a.salida)

    actualizar()
    for s in sliders:
        s.on_changed(actualizar)
    boton = Button(fig.add_axes([.80, .08, .14, .045]), 'Guardar figura')
    boton.on_clicked(guardar)
    fig.text(.08, .015, 'λ y ε: parámetros ilustrativos. Zona beige: separación vdW, sin bandas asignadas. Modelo efectivo, no cálculo atomístico.', fontsize=9)
    guardar()
    if a.ventana:
        plt.show()


if __name__ == '__main__':
    main()

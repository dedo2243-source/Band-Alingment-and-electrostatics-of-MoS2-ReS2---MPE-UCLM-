# Alineamiento de bandas respecto al vacío (sin contacto electrostático).
from pathlib import Path
import json
import csv
import matplotlib.pyplot as plt

carpeta = Path(__file__).resolve().parent
salida = carpeta / 'figuras'
salida.mkdir(exist_ok=True)
datos = json.loads((carpeta / 'datos_bibliograficos.json').read_text(encoding='utf-8'))
registros = {r['id']: r for r in datos['registros']}
casos = {'bellus': ('bellus_mo', 'bellus_re'),
         'ozcelik_pbe': ('oz_pbe_mo', 'oz_pbe_re'),
         'ozcelik_hse': ('oz_hse_mo', 'oz_hse_re'),
         'wadhwa': ('wadhwa_mo', 'wadhwa_re'),
         'kang_oz_pbe': ('kang_pbe_mo', 'oz_pbe_re'),
         'kang_oz_hse': ('kang_hse_mo', 'oz_hse_re')}
caso = 'bellus'  # Cambiar aquí para representar otra pareja de la lista.

# Calculamos los offsets de todas las parejas, siempre ReS2 menos MoS2.
resultados = []
for nombre, (a, b) in casos.items():
    mo, re = registros[a], registros[b]
    dc = re['Ec_eV'] - mo['Ec_eV']
    dv = re['Ev_eV'] - mo['Ev_eV']
    gap = min(mo['Ec_eV'], re['Ec_eV']) - max(mo['Ev_eV'], re['Ev_eV'])
    if gap < -1e-10:
        tipo = 'III'
    elif min(abs(dc), abs(dv), abs(gap)) <= 1e-10:
        tipo = 'Frontera'
    elif dc*dv < 0:
        tipo = 'I'
    else:
        tipo = 'II'
    resultados.append([nombre, mo['fuente'], re['fuente'], dc, dv, gap, tipo])
    print(nombre, f'ΔEC={dc:+.2f} eV, ΔEV={dv:+.2f} eV: tipo {tipo}')

with (salida / 'alineamientos.csv').open('w', newline='', encoding='utf-8-sig') as archivo:
    tabla = csv.writer(archivo)
    tabla.writerow(['caso', 'fuente_Mo', 'fuente_Re', 'DeltaEc_eV', 'DeltaEv_eV', 'gap_global_eV', 'tipo'])
    tabla.writerows(resultados)

# Representamos el caso elegido. Solo dibujamos Fermi si conocemos Phi.
mo, re = [registros[k] for k in casos[caso]]
_, _, _, dc, dv, gap, tipo = next(r for r in resultados if r[0] == caso)
fig, axs = plt.subplots(1, 2, figsize=(9, 3.7), sharey=True)
for ax, titulo in zip(axs, ['Materiales aislados', f'Alineamiento ideal: tipo {tipo}']):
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
for ext in ['png', 'pdf']:
    fig.savefig(salida / f'N1_{caso}.{ext}', dpi=250)
plt.show()

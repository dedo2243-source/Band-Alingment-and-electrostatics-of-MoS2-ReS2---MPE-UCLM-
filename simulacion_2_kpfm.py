from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d
from scipy.constants import epsilon_0, elementary_charge

salida = Path(__file__).resolve().parent / "resultados_kpfm_transferencia"
salida.mkdir(parents=True, exist_ok=True)

def guardar_figura(nombre):
    plt.savefig(salida / (nombre + ".png"), dpi=300)
    plt.savefig(salida / (nombre + ".svg"))

# Parámetros: funciones de trabajo de Wadhwa et al. (2021).
phi_mo, phi_re = 5.00, 5.29  # eV
DV = phi_mo - phi_re  # V, convención CPD punta - muestra
sigma = 20.0  # nm, respuesta instrumental hipotética
lam_mo, lam_re = 15.0, 40.0  # nm, longitudes efectivas hipotéticas
f = 0.7  # fracción electrostática del contraste, no fracción de electrones
# Permitividad relativa efectiva ilustrativa, no medida.
er_mo, er_re = 7.0, 7.0
assert 0 <= f <= 1 and min(sigma, lam_mo, lam_re, er_mo, er_re) > 0

dx = 0.1  # nm
x = (np.arange(-8000, 8000) + 0.5) * dx
left = x < 0
H = (~left).astype(float)

def convolucion(v):
    return gaussian_filter1d(v, sigma/dx, mode='nearest', truncate=8)

def modelo(fraccion):
    dpsi = fraccion * DV
    k1, k2 = er_mo/lam_mo, er_re/lam_re
    A = dpsi*k2/(k1+k2)
    B = -dpsi*k1/(k1+k2)
    psi = np.empty_like(x)
    psi[left] = A*np.exp(x[left]/lam_mo)
    psi[~left] = dpsi+B*np.exp(-x[~left]/lam_re)
    # Derivadas analíticas; conversión de nm a m.
    E = np.empty_like(x)
    rho = np.empty_like(x)
    E[left] = -A/ (lam_mo*1e-9)*np.exp(x[left]/lam_mo)
    E[~left] = B/(lam_re*1e-9)*np.exp(-x[~left]/lam_re)
    rho[left] = -epsilon_0*er_mo*A/(lam_mo*1e-9)**2*np.exp(x[left]/lam_mo)
    rho[~left] = -epsilon_0*er_re*B/(lam_re*1e-9)**2*np.exp(-x[~left]/lam_re)
    v = psi+(1-fraccion)*DV*H
    return v, convolucion(v), E, rho, A, B

ideal = DV*H
base = convolucion(ideal)
v, medido, E, rho, A, B = modelo(f)

def metricas(y):
    p = y/DV
    a,b = np.interp([.1,.9],p,x)
    return b-a, np.interp(.5,p,x), np.max(np.abs(np.gradient(y*1000,dx)))

for nombre,y in [('Solo resolución',base),('Carga + resolución',medido)]:
    w,c,g=metricas(y)
    print(f'{nombre}: anchura={w:.2f} nm, x50={c:.2f} nm, gradiente={g:.3f} mV/nm')
Q = -epsilon_0*er_mo*A/(lam_mo*1e-9)
print(f'Carga integrada efectiva: MoS2={Q:.3e}, ReS2={-Q:.3e} C/m²')
print(f'Campo máximo del modelo: {max(abs(E)):.3e} V/m')
assert np.allclose(modelo(0)[1],base)
assert np.isclose(A, f*DV+B)
assert np.isclose(er_mo*A/lam_mo,-er_re*B/lam_re)

plt.figure(figsize=(9,5))
plt.plot(x,ideal*1000,'--',label='Escalón ideal')
plt.plot(x,base*1000,label='Solo resolución instrumental')
plt.plot(x,v*1000,':',label='Perfil intrínseco con carga')
plt.plot(x,medido*1000,label='Carga + resolución instrumental')
plt.ylabel('CPD relativo (mV)')
plt.xlabel('Posición (nm)')
plt.axvline(0,linestyle=':'); plt.xlim(-180,180); plt.legend(); plt.tight_layout()
guardar_figura('kpfm_comparacion')

plt.figure(figsize=(9,5))
for frac in [0,.25,.5,.75,1]:
    plt.plot(x,modelo(frac)[1]*1000,label=f'f = {frac:g}')
plt.axvline(0,linestyle=':'); plt.xlim(-180,180)
plt.xlabel('Posición (nm)'); plt.ylabel('CPD relativo (mV)'); plt.legend(); plt.tight_layout()
guardar_figura('kpfm_sensibilidad')

plt.figure(figsize=(9,5))
plt.plot(x,rho)
plt.axhline(0,linestyle=':'); plt.axvline(0,linestyle=':'); plt.xlim(-180,180)
plt.xlabel('Posición (nm)'); plt.ylabel('Densidad volumétrica efectiva (C/m³)'); plt.tight_layout()
guardar_figura('kpfm_carga')

plt.figure(figsize=(9,5))
plt.plot(x,E/1e6)
plt.axvline(0,linestyle=':'); plt.xlim(-180,180)
plt.xlabel('Posición (nm)'); plt.ylabel('Campo electrostático del modelo (MV/m)'); plt.tight_layout()
guardar_figura('kpfm_campo')
np.savetxt(salida / 'kpfm_transferencia.csv',np.column_stack((x,ideal*1000,base*1000,v*1000,medido*1000,E,rho)),delimiter=',',header='x_nm,ideal_mV,base_mV,intrinseco_mV,medido_mV,E_V_m,rho_C_m3',comments='')
# Exportar métricas y parámetros para reproducibilidad.
import csv
with (salida / 'metricas.csv').open('w', newline='', encoding='utf-8') as archivo:
    escritor = csv.writer(archivo)
    escritor.writerow(['modelo', 'contraste_mV', 'anchura_nm', 'x50_nm', 'gradiente_max_mV_nm'])
    for nombre, perfil in [('solo_resolucion', base), ('carga_y_resolucion', medido)]:
        escritor.writerow([nombre, DV*1000, *metricas(perfil)])
with (salida / 'parametros.txt').open('w', encoding='utf-8') as archivo:
    for nombre, valor in [('phi_MoS2_eV', phi_mo), ('phi_ReS2_eV', phi_re), ('sigma_nm', sigma), ('lambda_MoS2_nm', lam_mo), ('lambda_ReS2_nm', lam_re), ('f', f), ('epsilon_r_MoS2', er_mo), ('epsilon_r_ReS2', er_re), ('dx_nm', dx), ('Q_MoS2_C_m2', Q), ('Q_ReS2_C_m2', -Q), ('E_max_V_m', max(abs(E)))]:
        archivo.write(f'{nombre} = {valor}\n')
    archivo.write('Funciones de trabajo: Wadhwa et al. (2021). Otros parametros fisicos efectivos: hipoteticos.\n')
fracciones = [0, .25, .5, .75, 1]
np.savetxt(salida / 'sensibilidad.csv', np.column_stack([x] + [modelo(frac)[1]*1000 for frac in fracciones]), delimiter=',', header='x_nm,' + ','.join(f'f_{frac:g}_mV' for frac in fracciones), comments='')
print(f'\nResultados guardados en: {salida}')
plt.show()

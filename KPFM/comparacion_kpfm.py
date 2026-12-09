"""KPFM: comparación de los datos con un escalón de potencial ensanchado.
Ejecutar junto a grafica_1.txt y media.txt. Requiere numpy, scipy, matplotlib.
Salida: tres figuras principales, ajustes individuales, residuos, tablas y resumen.
"""
from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import least_squares
from scipy.special import ndtr

BASE = Path(__file__).resolve().parent
OUT = BASE / 'resultados_kpfm_modelo1'
MOSTRAR = True
VENTANA = (10.5, 17.5)  # micras, selección para estos datos
IZQ = (10.5, 13.45)
DER = (14.8, 17.5)
FACTOR = 2.563103131
PASO = .36  # micras, similar al muestreo original
plt.rcParams.update({'font.size': 11, 'axes.grid': True, 'grid.alpha': .20,
                     'figure.dpi': 130, 'savefig.dpi': 250})


def leer(nombre, columnas):
    a = np.genfromtxt(BASE / nombre, skip_header=3, missing_values='-',
                      filling_values=np.nan, ndmin=2)
    if a.shape[1] != columnas:
        raise ValueError(f'{nombre}: se esperaban {columnas} columnas; hay {a.shape[1]}.')
    return a


def curva(a, i):
    x, y = a[:, 2*i]*1e6, a[:, 2*i+1]
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    j = np.argsort(x)
    x, y = x[j], y[j]
    if len(x) < 2 or np.any(np.diff(x) <= 0):
        raise ValueError(f'Curva {i+1}: coordenadas insuficientes o duplicadas.')
    return x, y


def dentro(x, limites):
    return (x >= limites[0]) & (x <= limites[1])


def m1(x, v, d, x0, s):
    return v + d*ndtr((x-x0)/s)


def ajustar(fun, x, y, starts, low, high):
    best = None
    for p in starts:
        p = np.clip(p, np.array(low)+1e-8, np.array(high)-1e-8)
        fit = least_squares(lambda q: fun(x,*q)-y, p, bounds=(low,high), max_nfev=1500)
        if fit.success and (best is None or fit.cost < best.cost):
            best = fit
    if best is None:
        raise RuntimeError('Ajuste sin convergencia: revisar el perfil antes de continuar.')
    return best.x


def rmse(y, pred):
    return 1000*np.sqrt(np.mean((y-pred)**2))


def fit_modelo(x, y):
    l, r = dentro(x, IZQ), dentro(x, DER)
    if min(l.sum(), r.sum()) < 2 or len(x) < 9:
        raise ValueError('Mesetas o puntos de ajuste insuficientes; revisar datos.')
    v = y[l].mean()
    d = y[r].mean()-v
    if d >= 0:
        raise ValueError('Contraste inesperado; revisar datos.')
    return ajustar(m1, x, y, [[v,d,13.8,.3]], [v-2,-4,13,.001], [v+2,-.01,15,3])


def parametros(p):
    return dict(V0_V=p[0], deltaV_mV=p[1]*1000, x0_um=p[2],
                sigma_ef_nm=p[3]*1000, ancho_10_90_nm=FACTOR*p[3]*1000)


def tabla(titulo, subtitulo, columnas, filas, salida, nota='', destacadas=(), doble=False):
    """Tabla de estilo común: azul, cabecera gris y filas alternas."""
    fig, ax = plt.subplots(figsize=(max(8.5, 1.65*len(columnas)), 2.5+len(filas)*(.53 if doble else .36)))
    ax.axis('off')
    ax.text(.5,.98,titulo,ha='center',va='top',fontsize=16,transform=ax.transAxes)
    ax.add_patch(plt.Rectangle((0,.82),1,.075,transform=ax.transAxes,facecolor='#1f77b4',edgecolor='none'))
    ax.text(.5,.8575,subtitulo,ha='center',va='center',fontsize=11,color='white',weight='bold',transform=ax.transAxes)
    t=ax.table(cellText=filas,colLabels=columnas,cellLoc='center',bbox=[0,.13,1,.69])
    t.auto_set_font_size(False); t.set_fontsize(10)
    for (r,c),cell in t.get_celld().items():
        cell.set_edgecolor('#d5d9de'); cell.set_linewidth(.65)
        if r==0 or r in destacadas:
            cell.set_facecolor('#e9edf1' if r==0 else '#e2edf7'); cell.set_text_props(weight='bold')
        else:
            cell.set_facecolor('white' if r%2 else '#f7f8fa')
    ax.text(0,.085,nota,ha='left',va='top',fontsize=9,transform=ax.transAxes)
    fig.subplots_adjust(left=.035,right=.965,top=.98,bottom=.03)
    for ext in ('png','pdf'):
        fig.savefig(salida.with_suffix('.'+ext),bbox_inches='tight',pad_inches=.15)
    plt.close(fig)


def csv_out(nombre, rows):
    with (OUT/nombre).open('w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


def guardar(fig, nombre):
    fig.tight_layout()
    for ext in ('png','pdf'):
        fig.savefig(OUT/f'{nombre}.{ext}', bbox_inches='tight')
    print('Guardada:', OUT/f'{nombre}.png', flush=True)


def main():
    raw = leer('grafica_1.txt', 18)
    perfiles = [curva(raw,i) for i in range(8)]
    media = curva(leer('media.txt',2),0)
    # Comprobación antes del ajuste: datos finitos, suficientes y salto descendente.
    for i,(x,y) in enumerate(perfiles,1):
        l,r,w = [dentro(x,v) for v in (IZQ,DER,VENTANA)]
        if min(l.sum(),r.sum())<2 or w.sum()<9:
            raise ValueError(f'P{i}: faltan puntos de meseta/ajuste; detener y revisar.')
        if y[r].mean() >= y[l].mean():
            raise ValueError(f'P{i}: signo del contraste inesperado; detener y revisar.')
    OUT.mkdir(exist_ok=True)
    print('Archivos leídos: 8 perfiles y media de Gwyddion.', flush=True)
    fig1,ax = plt.subplots(figsize=(8,4.7))
    for i,(x,y) in enumerate(perfiles,1):
        w=dentro(x,VENTANA)
        ax.plot(x[w],y[w],'.-',lw=1,ms=4,label=f'P{i}')
    w=dentro(media[0],VENTANA)
    ax.plot(media[0][w],media[1][w],'k--',lw=1.5,label='Media Gwyddion (exportada)')
    ax.set(xlabel='Distancia exportada (µm)',ylabel='Potencial exportado (V)',
           title='1. Datos originales en el borde de la superposición',xlim=VENTANA)
    ax.legend(ncol=3,fontsize=8)
    guardar(fig1,'01_perfiles_experimentales')

    datos=[]; rows=[]; residuos=[]
    for i,(x,y) in enumerate(perfiles,1):
        l,r,w=[dentro(x,v) for v in (IZQ,DER,VENTANA)]
        xx,yy=x[w],y[w]
        d=y[r].mean()-y[l].mean()
        p=fit_modelo(xx,yy)
        pred=m1(xx,*p)
        error=rmse(yy,pred)
        datos.append((xx,yy,p))
        rows.append(dict(perfil=i,n=len(xx),paso_nm=np.median(np.diff(x))*1000,
                         delta_mesetas_mV=d*1000,**parametros(p),RMSE_mV=error))
        residuos.extend(dict(perfil=i,x_um=xi,V_exp_V=yi,V_ajuste_V=vi,residuo_mV=(yi-vi)*1000)
                        for xi,yi,vi in zip(xx,yy,pred))
        print(f'P{i}: RMSE={error:.2f} mV',flush=True)
    csv_out('ajustes_individuales.csv',rows)
    csv_out('residuos.csv',residuos)

    def grupo(indices):
        D=[datos[i] for i in indices]
        # Mismo grupo en todos los puntos; sin extrapolar. Centrado y referencia de M1.
        lo=max(x[0]-p[2] for x,y,p in D); hi=min(x[-1]-p[2] for x,y,p in D)
        grid=np.arange(np.ceil(lo/PASO),np.floor(hi/PASO)+1)*PASO
        if len(grid)<4: raise ValueError('Intervalo común insuficiente; revisar alineación.')
        vals=np.array([np.interp(grid,x-p[2],(y-p[0])*1000) for x,y,p in D])
        mean=vals.mean(axis=0); sd=vals.std(axis=0,ddof=1)
        t=np.linspace(grid[0],grid[-1],1500)
        y1=np.mean([(m1(t+p[2],*p)-p[0])*1000 for x,y,p in D],axis=0)
        return grid,mean,sd,t,y1
    G=grupo(range(8)); H=grupo([0,1,2,3,4,6,7])
    csv_out('medias_alineadas.csv',[dict(grupo=lab,x_nm=x*1000,media_mV=y,DE_mV=s,n=n)
            for lab,n,R in [('todos',8,G),('sin_P6_sensibilidad',7,H)]
            for x,y,s in zip(*R[:3])])
    grid,mean,sd,t,y1=G
    fig2,ax=plt.subplots(figsize=(8,4.8))
    ax.errorbar(grid*1000,mean,yerr=sd,fmt='ko',ms=4,capsize=3,label='Experimento: media ± DE (8 perfiles)')
    ax.plot(t*1000,m1(t,0,-.29,0,.020)*1000,lw=2,label='Modelo original (hipótesis)')
    ax.set(xlabel='Distancia relativa a la transición (nm)',ylabel='Potencial relativo (mV)',
           title='2. Experimento frente al modelo original')
    ax.legend(fontsize=9); guardar(fig2,'02_comparacion_teoria_original')

    fig3,ax=plt.subplots(figsize=(8,4.8))
    ax.errorbar(grid*1000,mean,yerr=sd,fmt='ko',ms=4,capsize=3,label='Experimento: media ± DE (8 perfiles)')
    ax.plot(t*1000,y1,lw=2,label='Modelo ajustado: media de ajustes')
    ax.set(xlabel='Distancia relativa a la transición (nm)',ylabel='Potencial relativo (mV)',
           title='3. Comparación después de ajustar cada perfil')
    ax.legend(fontsize=8); guardar(fig3,'03_comparacion_modelo_ajustado')

    # Diagnósticos adicionales guardados sin abrir ventanas extra.
    fig,axes=plt.subplots(2,4,figsize=(13,6.6),sharex=True,sharey=True)
    fig_r,axes_r=plt.subplots(2,4,figsize=(13,6.6),sharex=True,sharey=True)
    for i,(x,y,p) in enumerate(datos):
        ax=axes.flat[i]; ar=axes_r.flat[i]
        t=np.linspace(x.min(),x.max(),500)
        ax.plot(t,m1(t,*p),color='#1f77b4',lw=2,label='Modelo ajustado')
        ax.plot(x,y,'k.',label='Experimento')
        ax.set_title(f'P{i+1}: RMSE = {rows[i]["RMSE_mV"]:.1f} mV')
        ar.axhline(0,color='gray',ls='--',lw=1)
        ar.plot(x,(y-m1(x,*p))*1000,'.-',color='#1f77b4')
        ar.set_title(f'P{i+1}')
    axes[0,0].legend(fontsize=8)
    for f, titulo, ylabel, nombre in [(fig,'Ajustes individuales','Potencial exportado (V)','04_ajustes_individuales'),
                  (fig_r,'Residuos: experimento menos ajuste','Residuo (mV)','05_residuos')]:
        f.supxlabel('Distancia exportada (µm)'); f.supylabel(ylabel); f.suptitle(titulo)
        guardar(f,nombre); plt.close(f)

    campos=list(parametros(datos[0][2]))
    cols=['Perfil','N',r'$V_0$ (V)',r'$\Delta V$ (mV)',r'$x_0$ (µm)',r'$\sigma_{ef}$ (nm)',r'$w_{10-90}$ (nm)','RMSE (mV)']
    dec=[4,2,4,2,2,2]
    keys=campos+['RMSE_mV']
    filas=[[f'P{r["perfil"]}',str(r['n']),*[f'{r[k]:.{d}f}' for k,d in zip(keys,dec)]] for r in rows]
    global_rmse=np.sqrt(np.average([r['RMSE_mV']**2 for r in rows],weights=[r['n'] for r in rows]))
    filas.append(['Media / global',str(sum(r['n'] for r in rows)),
                  *[f'{np.mean([r[k] for r in rows]):.{d}f}' for k,d in zip(campos,dec)],f'{global_rmse:.2f}'])
    tabla('Parámetros de los ajustes individuales','Modelo de escalón ensanchado',cols,filas,
          OUT/'tabla_parametros', 'Última fila: media de parámetros y RMSE agrupado. N: puntos originales.',destacadas=(len(filas),))

    lines=['RESULTADOS KPFM','Los ajustes se hacen sobre los puntos originales, no sobre la media interpolada.',
           'La media se centra y referencia con el ajuste; la línea es la media de los ajustes individuales.',
           'DE = desviación estándar entre perfiles; no incertidumbre instrumental.','']
    for label,rr in [('Todos los perfiles',rows),('Sin P6 (sensibilidad)',[r for r in rows if r['perfil']!=6])]:
        lines.append(label)
        for key in campos:
            a=[r[key] for r in rr]; lines.append(f'{key}: {np.mean(a):.4f} ± {np.std(a,ddof=1):.4f}')
    lines.extend([f'RMSE agrupado del ajuste: {global_rmse:.2f} mV','',
                  'El ensanchamiento es efectivo; no se conoce la resolución instrumental.',
                  'La teoría original usa -290 mV entre materiales aislados y sigma = 20 nm como hipótesis, no como predicción de esta geometría.',
                  'La región suspendida y el oro no están modelados explícitamente.'])
    resumen='\n'.join(lines); (OUT/'resumen.txt').write_text(resumen,encoding='utf-8')
    print('\n'+resumen+'\n\nResultados en: '+str(OUT),flush=True)
    if MOSTRAR: plt.show()
    else: plt.close('all')

if __name__=='__main__':
    main()


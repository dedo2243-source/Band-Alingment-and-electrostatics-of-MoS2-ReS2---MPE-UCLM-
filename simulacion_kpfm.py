"""Modelo 1D KPFM MoS2/ReS2. Python 3, numpy, scipy, matplotlib.
Wadhwa et al. (2021), doi:10.1016/j.apsusc.2021.150949: Phi=5.00,5.29 eV.
Gaussian PSF is a model assumption, not an instrument calibration.
Run: python simulacion_kpfm.py. Outputs in script directory.
"""
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.special import erf
import matplotlib.pyplot as plt

OUT = Path(__file__).resolve().parent
PHI_MO, PHI_RE = 5.00, 5.29 # eV, isolated materials
DV = 1000*(PHI_MO-PHI_RE) # mV, tip minus sample convention
DX = 0.1 # nm
X = np.arange(-400+DX/2,400,DX) # cell centers, interface at zero
SIGMAS = [5,10,20,50] # nm, illustrative
V1 = 0.0 # mV relative to MoS2

def ideal(x, dv=DV, v1=V1):
    return v1+dv*(x>=0)

def analytic(x,sigma,dv=DV,v1=V1):
    if sigma == 0: return ideal(x,dv,v1)
    return v1+dv/2*(1+erf(x/(np.sqrt(2)*sigma)))

def smooth(v,sigma):
    return gaussian_filter1d(v,sigma/DX,mode='nearest',truncate=8) if sigma>0 else v.copy()

def width(x,v,v1=V1,dv=DV):
    if dv == 0: return np.nan
    p=(v-v1)/dv
    return np.interp(.9,p,x)-np.interp(.1,p,x)

def save(fig,name):
    fig.tight_layout()
    fig.savefig(OUT/(name+'.png'),dpi=220)
    fig.savefig(OUT/(name+'.svg'))
    plt.close(fig)

def main():
    v=ideal(X)
    fig,ax=plt.subplots(figsize=(8,4.7))
    ax.plot(X,v,'--',label='Escalón ideal')
    data=[X,v]; headers=['x_nm','ideal_mV']; metrics=[]
    for s in SIGMAS:
        y=smooth(v,s); ya=analytic(X,s)
        err=np.max(np.abs(y-ya)); w=width(X,y)
        grad=np.max(np.abs(np.gradient(y,DX)))
        metrics.append([s,w,grad,err,y[-1]-y[0]])
        data.extend([y,ya]); headers.extend([f'numerico_sigma_{s}_mV',f'analitico_sigma_{s}_mV'])
        ax.plot(X,y,label=f'σ = {s} nm')
    ax.axvline(0,ls=':',lw=1); ax.set(xlim=(-180,180),xlabel='Posición x (nm)',ylabel='CPD relativo (mV)',title='MoS₂ → ReS₂: respuesta instrumental')
    ax.legend(); ax.grid(alpha=.2); save(fig,'01_perfiles')
    np.savetxt(OUT/'perfiles.csv',np.column_stack(data),delimiter=',',header=','.join(headers),comments='')
    np.savetxt(OUT/'metricas.csv',metrics,delimiter=',',header='sigma_nm,ancho_10_90_nm,gradiente_max_mV_nm,error_max_mV,contraste_mV',comments='')
    fig,ax=plt.subplots(figsize=(8,4.7))
    for s in SIGMAS:
        ax.plot(X,np.gradient(smooth(v,s),DX),label=f'σ = {s} nm')
    ax.axvline(0,ls=':',lw=1); ax.set(xlim=(-150,150),xlabel='Posición x (nm)',ylabel='dV/dx (mV/nm)',title='Gradiente de la señal KPFM'); ax.legend(); ax.grid(alpha=.2); save(fig,'02_gradientes')
    fig,ax=plt.subplots(figsize=(8,4.7))
    for sint,sinst in [(0,25),(15,20),(20,15),(25,0)]:
        y=smooth(analytic(X,sint),sinst)
        ax.plot(X,y,label=f'σ física={sint}, σ instrumental={sinst} nm',alpha=.85)
    ax.set(xlim=(-100,100),xlabel='Posición x (nm)',ylabel='CPD relativo (mV)',title='Perfiles indistinguibles: anchura efectiva σ = 25 nm'); ax.legend(); ax.grid(alpha=.2); save(fig,'03_identificabilidad')
    print('sigma, ancho, gradiente, error, contraste')
    print(np.array(metrics))
    assert max(m[3] for m in metrics)<0.01
    assert all(abs(m[1]-2.563103*m[0])<0.02 for m in metrics)
if __name__=='__main__': main()

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Heterounión abrupta MoS2 / ReS2 (capa inferior x < 0, capa superior x > 0)
Solver Poisson–Boltzmann 1D (volúmenes finitos + Newton amortiguado)

Soporta uniones n-p, n-N y p-P, parámetros configurables de MoS2 y ReS2,
espesores reales, carga de interfaz (--sigma), offsets (--dEc),
ionización incompleta (--incompleta) y curvas C-V.
"""
import argparse
import re
from dataclasses import dataclass, field
from typing import List, Optional

import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import brentq

# ----------------------------------------------------------------------------
# Constantes
# ----------------------------------------------------------------------------
q = 1.602176634e-19        # C
eps0 = 8.8541878128e-12    # F/m
kB_eV = 8.617333262e-5     # eV/K
kB_J = 1.380649e-23        # J/K
hP = 6.62607015e-34        # J s
m0 = 9.1093837015e-31      # kg


# ----------------------------------------------------------------------------
# Materiales y estructura (MoS2 y ReS2)
# ----------------------------------------------------------------------------
@dataclass
class Material:
    name: str
    eps_r: float
    chi: float          # afinidad electrónica (eV)
    Eg: float           # gap (eV)
    me: float           # masa efectiva DOS electrones (m0)
    mh: float           # masa efectiva DOS huecos (m0)
    Ed: Optional[float] = None   # energía de ionización donor desde Ec (eV); None = ionización completa
    Ea: Optional[float] = None   # energía de ionización aceptor desde Ev (eV)
    gD: float = 2.0
    gA: float = 4.0

    def Nc(self, T):
        return 2.0 * (2 * np.pi * self.me * m0 * kB_J * T / hP**2) ** 1.5

    def Nv(self, T):
        return 2.0 * (2 * np.pi * self.mh * m0 * kB_J * T / hP**2) ** 1.5


# Valores de referencia de primer orden para MoS2 y ReS2 (ajustables por CLI o código)
MOS2 = Material("MoS2", eps_r=5.2, chi=4.15, Eg=1.80, me=0.45, mh=0.55)
RES2 = Material("ReS2", eps_r=6.0, chi=4.40, Eg=1.48, me=0.30, mh=0.90)


@dataclass
class Layer:
    t: float            # espesor (m)
    mat: Material
    ND: float = 0.0     # m^-3
    NA: float = 0.0     # m^-3


@dataclass
class Device:
    layers: List[Layer]
    T: float = 300.0
    sigma: List[float] = field(default_factory=list)  # C/m^2 en cada interfaz (len = nlayers-1)
    dx: float = 0.10e-9
    junction_type: str = "nN"  # "np", "nN", "pP"

    def __post_init__(self):
        if not self.sigma:
            self.sigma = [0.0] * (len(self.layers) - 1)


def infer_junction_type(ND1: float, NA1: float, ND2: float, NA2: float, explicit: Optional[str]) -> str:
    if explicit and explicit != "auto":
        return explicit
    s1 = "n" if ND1 >= NA1 else "p"
    s2 = "n" if ND2 >= NA2 else "p"
    if s1 == "n" and s2 == "p":
        return "np"
    if s1 == "n" and s2 == "n":
        return "nN"
    if s1 == "p" and s2 == "p":
        return "pP"
    return "np"


def default_device(
    ND1=1e23, NA1=0.0, ND2=1e23, NA2=0.0,
    t1=5.0e-9, t2=5.0e-9,
    top_mat: str = "ReS2",
    T=300.0, sigma=0.0, dEc=None, incomplete=False, dx=0.10e-9,
    junction_type="nN",
    eps1=None, chi1=None, Eg1=None, me1=None, mh1=None,
    eps2=None, chi2=None, Eg2=None, me2=None, mh2=None,
):
    m_mos2 = Material(**MOS2.__dict__)
    m_res2 = Material(**RES2.__dict__)

    # Capa inferior (x < 0) y capa superior (x > 0)
    if top_mat.lower() == "res2":
        m1, m2 = m_mos2, m_res2
    else:
        m1, m2 = m_res2, m_mos2

    if eps1 is not None:
        m1.eps_r = eps1
    if chi1 is not None:
        m1.chi = chi1
    if Eg1 is not None:
        m1.Eg = Eg1
    if me1 is not None:
        m1.me = me1
    if mh1 is not None:
        m1.mh = mh1

    if eps2 is not None:
        m2.eps_r = eps2
    if chi2 is not None:
        m2.chi = chi2
    if Eg2 is not None:
        m2.Eg = Eg2
    if me2 is not None:
        m2.me = me2
    if mh2 is not None:
        m2.mh = mh2

    if dEc is not None:
        m2.chi = m1.chi + dEc

    if incomplete:
        if m1.Ed is None:
            m1.Ed = 0.060
        if m1.Ea is None:
            m1.Ea = 0.080
        if m2.Ed is None:
            m2.Ed = 0.060
        if m2.Ea is None:
            m2.Ea = 0.080

    jtype = infer_junction_type(ND1, NA1, ND2, NA2, junction_type)
    return Device(
        [Layer(t1, m1, ND=ND1, NA=NA1), Layer(t2, m2, ND=ND2, NA=NA2)],
        T=T,
        sigma=[sigma],
        dx=dx,
        junction_type=jtype,
    )


# ----------------------------------------------------------------------------
# Física local
# ----------------------------------------------------------------------------
def fd12(eta):
    """Integral de Fermi-Dirac normalizada (2/sqrt(pi)) F_{1/2}(eta), aprox. de Bednarczyk."""
    eta = np.clip(eta, -700.0, 700.0)
    nu = eta**4 + 50.0 + 33.6 * eta * (1.0 - 0.68 * np.exp(-0.17 * (eta + 1.0) ** 2))
    return 1.0 / (np.exp(-eta) + 0.75 * np.sqrt(np.pi) * nu ** (-3.0 / 8.0))


def build(dev: Device):
    """Malla de volúmenes finitos y propiedades por celda."""
    keys = ["h", "eps", "chi", "Eg", "Nc", "Nv", "ND", "NA", "Ed", "Ea", "gD", "gA"]
    A = {k: [] for k in keys}
    first_cell = [0]
    for L in dev.layers:
        n = max(4, int(round(L.t / dev.dx)))
        m = L.mat
        vals = dict(
            h=L.t / n,
            eps=m.eps_r * eps0,
            chi=m.chi,
            Eg=m.Eg,
            Nc=m.Nc(dev.T),
            Nv=m.Nv(dev.T),
            ND=L.ND,
            NA=L.NA,
            Ed=np.nan if m.Ed is None else m.Ed,
            Ea=np.nan if m.Ea is None else m.Ea,
            gD=m.gD,
            gA=m.gA,
        )
        for k in keys:
            A[k].append(np.full(n, vals[k]))
        first_cell.append(first_cell[-1] + n)
    S = {k: np.concatenate(v) for k, v in A.items()}
    edges = np.r_[0.0, np.cumsum(S["h"])]
    x0 = edges[first_cell[1]] if len(first_cell) > 2 else 0.0   # primera interfaz en x = 0
    S["xc"] = 0.5 * (edges[1:] + edges[:-1]) - x0
    S["xe"] = edges - x0
    sheet = np.zeros_like(S["h"])
    for k, s in enumerate(dev.sigma):
        i = first_cell[k + 1]
        sheet[i - 1] += s / (2 * S["h"][i - 1])
        sheet[i] += s / (2 * S["h"][i])
    S["sheet"] = sheet
    S["iface"] = first_cell[1:-1]
    S["T"] = dev.T
    S["junction_type"] = dev.junction_type
    return S


def quasi_fermi_profiles(S, V):
    """Define E_Fn(x) y E_Fp(x) (en eV) según el tipo de unión y la polarización V."""
    N = len(S["h"])
    i0 = S["iface"][0] if len(S["iface"]) > 0 else N
    jtype = S.get("junction_type", "np")

    if jtype == "np":
        # Lado n (x < 0): E_Fn = 0; Lado p (x > 0): E_Fp = -V
        EFn = np.zeros(N)
        EFp = np.full(N, -V)
    elif jtype == "nN":
        # Ambos lados tipo n: E_Fn cae de 0 (izq) a -V (der); E_Fp sigue E_Fn - V
        EFn = np.zeros(N)
        EFn[i0:] = -V
        EFp = EFn - V
    elif jtype == "pP":
        # Ambos lados tipo p: E_Fp cae de 0 (izq) a -V (der); E_Fn sigue E_Fp + V
        EFp = np.zeros(N)
        EFp[i0:] = -V
        EFn = EFp + V
    else:
        EFn = np.zeros(N)
        EFp = np.full(N, -V)
    return EFn, EFp


def carriers(phi, S, V, sl=slice(None)):
    kT = kB_eV * S["T"]
    chi, Eg = S["chi"][sl], S["Eg"][sl]
    EFn_all, EFp_all = quasi_fermi_profiles(S, V)
    EFn, EFp = EFn_all[sl], EFp_all[sl]

    Ec = -chi - phi
    Ev = Ec - Eg
    eta_n = (EFn - Ec) / kT
    eta_p = (Ev - EFp) / kT

    n = S["Nc"][sl] * fd12(eta_n)
    p = S["Nv"][sl] * fd12(eta_p)
    ND, NA = S["ND"][sl], S["NA"][sl]
    Ed, Ea = S["Ed"][sl], S["Ea"][sl]
    Dp = np.where(
        np.isnan(Ed),
        ND,
        ND / (1.0 + S["gD"][sl] * np.exp(np.clip(eta_n - np.nan_to_num(Ed) / kT, -700, 700))),
    )
    Am = np.where(
        np.isnan(Ea),
        NA,
        NA / (1.0 + S["gA"][sl] * np.exp(np.clip(eta_p + np.nan_to_num(Ea) / kT, -700, 700))),
    )
    return n, p, Dp, Am


def rho_of(phi, S, V, sl=slice(None)):
    n, p, Dp, Am = carriers(phi, S, V, sl)
    return q * (p - n + Dp - Am) + S["sheet"][sl]


def neutral_phi(S, i, V):
    """phi en el contacto (celda i) por neutralidad de carga."""
    N = len(S["h"])
    idx = i if i >= 0 else N - 1
    sl = slice(idx, idx + 1)
    S0 = dict(S)
    S0["sheet"] = np.zeros_like(S["sheet"])
    chi, Eg = S["chi"][idx], S["Eg"][idx]
    EFn_all, EFp_all = quasi_fermi_profiles(S, V)
    ref_e = max(0.0, float(EFn_all[idx]))
    ref_p = min(-V, float(EFp_all[idx]))
    f = lambda ph: float(rho_of(np.array([ph]), S0, V, sl)[0])
    pad = abs(V) + 2.0
    lo = -chi - Eg + ref_p - pad
    hi = -chi + ref_e + pad
    return brentq(f, lo, hi, xtol=1e-14)


def solve(S, V=0.0, phi0=None, tol=1e-11, maxit=400, verbose=False):
    h, eps = S["h"], S["eps"]
    N = len(h)
    kT = kB_eV * S["T"]
    phiL, phiR = neutral_phi(S, 0, V), neutral_phi(S, -1, V)
    G = 1.0 / (h[:-1] / (2 * eps[:-1]) + h[1:] / (2 * eps[1:]))
    GL, GR = 2 * eps[0] / h[0], 2 * eps[-1] / h[-1]
    Gl, Gr = np.r_[GL, G], np.r_[G, GR]
    if phi0 is None:
        split = S["iface"][0] if len(S["iface"]) > 0 else N // 2
        phi = np.where(np.arange(N) < split, phiL, phiR).astype(float)
    else:
        phi = phi0.copy()
    d = 1e-6
    mx = np.inf
    it = 0
    for it in range(maxit):
        rho = rho_of(phi, S, V)
        dr = (rho_of(phi + d, S, V) - rho_of(phi - d, S, V)) / (2 * d)
        phim = np.r_[phiL, phi[:-1]]
        phip = np.r_[phi[1:], phiR]
        F = Gr * (phip - phi) - Gl * (phi - phim) + rho * h
        ab = np.zeros((3, N))
        ab[0, 1:] = Gr[:-1]
        ab[1] = -(Gl + Gr) + dr * h
        ab[2, :-1] = Gl[1:]
        dphi = solve_banded((1, 1), ab, -F)
        mx = float(np.max(np.abs(dphi)))
        lam = min(1.0, 3 * kT / mx) if mx > 0 else 1.0
        phi = phi + lam * dphi
        if verbose:
            print(f"  it {it:3d}  max|dphi| = {mx:.3e}")
        if mx < tol:
            break
    else:
        print(f"  [aviso] Newton no convergió (V={V:.3f}, max|dphi|={mx:.2e})")
    out = dict(S)
    EFn_all, EFp_all = quasi_fermi_profiles(S, V)
    phim = np.r_[phiL, phi[:-1]]
    phip = np.r_[phi[1:], phiR]
    out.update(
        V=V,
        phi=phi,
        phiL=phiL,
        phiR=phiR,
        iters=it + 1,
        EFn=EFn_all,
        EFp=EFp_all,
    )
    n, p, Dp, Am = carriers(phi, S, V)
    rho = rho_of(phi, S, V)
    out.update(
        n=n,
        p=p,
        Dp=Dp,
        Am=Am,
        rho=rho,
        Ec=-S["chi"] - phi,
        Ev=-S["chi"] - phi - S["Eg"],
    )
    Dl = Gl * (phim - phi)
    Dr = Gr * (phi - phip)
    out["E"] = 0.5 * (Dl + Dr) / eps
    return out


def total_charge_left(sol):
    """Carga por unidad de área de la capa 1 (x < 0), excluyendo carga de interfaz."""
    i0 = sol["iface"][0] if len(sol["iface"]) > 0 else len(sol["h"])
    r = sol["rho"] - sol["sheet"]
    return float(np.sum(r[:i0] * sol["h"][:i0]))


def capacitance(S, V, dV=5e-3, phi0=None):
    """Capacidad diferencial por unidad de área (F/m^2) a partir de dQ_left/dV."""
    s0 = solve(S, V, phi0)
    sp = solve(S, V + dV, s0["phi"])
    sm = solve(S, V - dV, s0["phi"])
    dQ = total_charge_left(sp) - total_charge_left(sm)
    C = abs(dQ / (2 * dV))
    return C, s0


def cv_sweep(S, Vs):
    Vs = np.asarray(Vs, float)
    order = np.argsort(-Vs)
    Cs = np.zeros_like(Vs)
    phi = None
    for k in order:
        Cs[k], s = capacitance(S, Vs[k], phi0=phi)
        phi = s["phi"]
    return Cs


# ----------------------------------------------------------------------------
# Solución analítica de referencia (solo válida para unión n-p abrupta)
# ----------------------------------------------------------------------------
def analytic(dev: Device, V, x):
    if dev.junction_type != "np" or len(dev.layers) < 2:
        return None
    L1, L2 = dev.layers[0], dev.layers[1]
    if L1.ND <= 0 or L2.NA <= 0:
        return None
    m1, m2 = L1.mat, L2.mat
    ND, NA = L1.ND, L2.NA
    e1, e2 = m1.eps_r * eps0, m2.eps_r * eps0
    kT = kB_eV * dev.T
    Vbi = m2.chi - m1.chi + m2.Eg - kT * np.log(m1.Nc(dev.T) * m2.Nv(dev.T) / (ND * NA))
    Vt = Vbi - V
    if Vt <= 1e-6:
        return None
    den = e1 * ND + e2 * NA
    xn = np.sqrt(2 * e1 * e2 * NA * Vt / (q * ND * den))
    xp = np.sqrt(2 * e1 * e2 * ND * Vt / (q * NA * den))
    psi = np.where(
        x < -xn, Vt,
        np.where(x < 0, Vt - q * ND * (x + xn) ** 2 / (2 * e1),
        np.where(x < xp, q * NA * (x - xp) ** 2 / (2 * e2), 0.0)),
    )
    phi_p = -m2.chi - m2.Eg + V + kT * np.log(m2.Nv(dev.T) / NA)
    phi = phi_p + psi
    chi = np.where(x < 0, m1.chi, m2.chi)
    Eg = np.where(x < 0, m1.Eg, m2.Eg)
    Ec = -chi - phi
    C = np.sqrt(q * e1 * e2 * ND * NA / (2 * den * Vt))
    return dict(Vbi=Vbi, xn=xn, xp=xp, phi=phi, Ec=Ec, Ev=Ec - Eg, C=C)


# ----------------------------------------------------------------------------
# Datos experimentales C-V
# ----------------------------------------------------------------------------
def load_cv(path):
    """Lee V, C de un CSV/TXT (separador coma, ;, tab o espacio; cabecera opcional)."""
    V, C = [], []
    with open(path, encoding="utf-8", errors="ignore") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if ";" in line:
                parts = [p.replace(",", ".") for p in line.split(";")]
            else:
                parts = [p for p in re.split(r"[,\t ]+", line) if p]
            try:
                V.append(float(parts[0]))
                C.append(float(parts[1]))
            except (ValueError, IndexError):
                continue
    V, C = np.array(V), np.array(C)
    o = np.argsort(V)
    return V[o], C[o]


def linfit_invC2(V, C, vmin, vmax):
    m = (V >= vmin) & (V <= vmax) & (C > 0)
    a, b = np.polyfit(V[m], 1.0 / C[m] ** 2, 1)
    return a, b, -b / a, m


# ----------------------------------------------------------------------------
# Gráficas
# ----------------------------------------------------------------------------
def make_plots(dev, S, args, cv=None):
    import matplotlib
    if not args.show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    V = args.V
    sol = solve(S, V)
    an = analytic(dev, V, sol["xc"])
    if an is not None:
        w = max(4 * max(an["xn"], an["xp"]), 0.4 * max(dev.layers[0].t, dev.layers[1].t))
        win = (sol["xc"] >= -w) & (sol["xc"] <= w)
    else:
        win = np.ones_like(sol["xc"], dtype=bool)
    x = sol["xc"] * 1e9

    fig, ax = plt.subplots(2, 2, figsize=(12, 8))
    a = ax[0, 0]
    a.plot(x[win], sol["Ec"][win], "C0", label="Ec (PB)")
    a.plot(x[win], sol["Ev"][win], "C1", label="Ev (PB)")
    if an is not None:
        a.plot(x[win], an["Ec"][win], "C0--", lw=1, label="Ec (Schottky)")
        a.plot(x[win], an["Ev"][win], "C1--", lw=1, label="Ev (Schottky)")
    a.axvline(0, color="k", lw=0.7, ls="--", alpha=0.6)
    a.plot(x[win], sol["EFn"][win], "k:", lw=0.9, label="E_Fn")
    if np.any(np.abs(sol["EFp"][win] - sol["EFn"][win]) > 1e-9) or V != 0:
        a.plot(x[win], sol["EFp"][win], color="gray", lw=0.9, ls="-.", label="E_Fp")
    a.set(xlabel="x (nm)", ylabel="E (eV)", title=f"Bandas ({dev.layers[0].mat.name}/{dev.layers[1].mat.name}), V = {V:g} V")
    a.legend(fontsize=8)

    a = ax[0, 1]
    a.plot(x[win], sol["rho"][win] / (q * 1e6), "C2")
    a.axvline(0, color="k", lw=0.7, ls="--", alpha=0.6)
    a.set(xlabel="x (nm)", ylabel="rho/q (cm^-3)", title="Densidad de carga")

    a = ax[1, 0]
    a.plot(x[win], sol["E"][win] / 1e5, "C3")
    a.axvline(0, color="k", lw=0.7, ls="--", alpha=0.6)
    a.set(xlabel="x (nm)", ylabel="E (kV/cm)", title="Campo eléctrico")

    a = ax[1, 1]
    a.semilogy(x[win], sol["n"][win] / 1e6, label="n")
    a.semilogy(x[win], sol["p"][win] / 1e6, label="p")
    a.axvline(0, color="k", lw=0.7, ls="--", alpha=0.6)
    a.set(xlabel="x (nm)", ylabel="cm^-3", title="Portadores libres", ylim=(1e0, None))
    a.legend()
    fig.tight_layout()
    f1 = f"{args.out}_bandas.png"
    fig.savefig(f1, dpi=150)

    Vs = np.linspace(args.vmin, args.vmax, args.nv)
    if cv is not None:
        Vs = np.unique(np.r_[Vs, cv[0]])
    Cn = cv_sweep(S, Vs)
    Ca_dict = analytic(dev, Vs, np.zeros_like(Vs))
    Ca = Ca_dict["C"] if Ca_dict is not None else None

    fig2, ax2 = plt.subplots(1, 2, figsize=(12, 4.5))
    ax2[0].plot(Vs, Cn * 1e-4 * 1e9, "C0", label="Poisson–Boltzmann")
    if Ca is not None:
        ax2[0].plot(Vs, Ca * 1e-4 * 1e9, "k--", lw=1, label="Schottky")
    ax2[1].plot(Vs, 1 / np.maximum(Cn * 1e-4, 1e-30) ** 2 * 1e-18, "C0", label="Poisson–Boltzmann")
    if Ca is not None:
        ax2[1].plot(Vs, 1 / np.maximum(Ca * 1e-4, 1e-30) ** 2 * 1e-18, "k--", lw=1, label="Schottky")

    rep = {}
    if cv is not None:
        Vx, Cx = cv
        area = args.area
        csc = {"F": 1.0, "nF": 1e-9, "pF": 1e-12}[args.cunits]
        Cx = Cx * csc
        Csim_x = np.interp(Vx, Vs, Cn)
        if area is None:
            area = np.sum(Cx * Csim_x) / np.sum(Csim_x**2) * 1e4
            print(f"  Área efectiva ajustada: {area:.3e} cm^2")
        Cx_a = Cx / (area * 1e-4)
        ax2[0].plot(Vx, Cx_a * 1e-4 * 1e9, "o", ms=4, color="C3", label="Experimento")
        ax2[1].plot(Vx, 1 / (Cx_a * 1e-4) ** 2 * 1e-18, "o", ms=4, color="C3", label="Experimento")
        v1 = args.fitrange[0] if args.fitrange else Vx.min()
        v2 = args.fitrange[1] if args.fitrange else Vx.max()
        for nm, VV, CC in (("exp", Vx, Cx_a), ("PB", Vs, Cn)):
            sl, b, V0, m = linfit_invC2(VV, CC * 1e-4, v1, v2)
            rep[nm] = (sl, V0)
        if Ca is not None:
            sl, b, V0, m = linfit_invC2(Vs, Ca * 1e-4, v1, v2)
            rep["Schottky"] = (sl, V0)
        rms = np.sqrt(np.mean((np.log(Cx_a) - np.log(Csim_x)) ** 2)) * 100
        print(f"\n--- Comparación con experimento (ventana {v1:.2f}..{v2:.2f} V) ---")
        for nm, (sl, V0) in rep.items():
            print(f"  {nm:9s} pendiente d(1/C^2)/dV = {sl:.3e} (cm^2/F)^2/V ; V_bi aparente = {V0:.3f} V")
        print(f"  Desviación rms relativa de C (PB vs exp): {rms:.1f} %")

    ax2[0].set(xlabel="V (V)", ylabel="C (nF/cm^2)", title="Capacidad")
    ax2[1].set(xlabel="V (V)", ylabel="1/C^2 (cm^4 / nF^2)", title="1/C^2 vs V")
    for a_ in ax2:
        a_.legend()
        a_.grid(alpha=0.3)
    fig2.tight_layout()
    f2 = f"{args.out}_CV.png"
    fig2.savefig(f2, dpi=150)
    if args.show:
        plt.show()
    return sol, an, f1, f2


# ----------------------------------------------------------------------------
# Informe de validación
# ----------------------------------------------------------------------------
def report(dev, S, sol, an):
    L1, L2 = dev.layers[0], dev.layers[1]
    i0 = S["iface"][0] if len(S["iface"]) > 0 else len(S["h"])
    q1 = total_charge_left(sol)
    q2 = float(np.sum((sol["rho"] - sol["sheet"])[i0:] * sol["h"][i0:]))
    Vbi_num = sol["phiL"] - sol["phiR"] + sol["V"]
    kT = kB_eV * dev.T
    print("=" * 66)
    print(f"Estructura: {L1.mat.name} (abajo) / {L2.mat.name} (arriba) | Tipo: {dev.junction_type}")
    print(f"T = {dev.T:g} K, kT = {kT*1e3:.2f} meV, V = {sol['V']:g} V, "
          f"celdas = {len(S['h'])}, iteraciones Newton = {sol['iters']}")
    print(f"Δφ_contacto (phiL - phiR + V) : {Vbi_num:.4f} V")
    print(f"Carga capa 1 (x < 0)            : {q1:.3e} C/m^2 ({q1/q*1e-4:.3e} e/cm^2)")
    print(f"Carga capa 2 (x > 0)            : {q2:.3e} C/m^2 ({q2/q*1e-4:.3e} e/cm^2)")
    if an is not None:
        xn_num = q1 / (q * L1.ND)
        xp_num = -q2 / (q * L2.NA)
        print(f"V_bi (analítico Schottky)       : {an['Vbi']:.4f} V")
        print(f"x_n analítico = {an['xn']*1e9:7.2f} nm | PB = {xn_num*1e9:7.2f} nm")
        print(f"x_p analítico = {an['xp']*1e9:7.2f} nm | PB = {xp_num*1e9:7.2f} nm")
        d = np.abs(sol["Ec"] - an["Ec"])
        if 0 < i0 < len(d):
            d[max(0, i0 - 1):min(len(d), i0 + 1)] = 0
        print(f"max |Ec_PB - Ec_Schottky|       : {d.max()*1e3:.1f} meV")
    print(f"Salto Ec en interfaz (ΔEc)      : {L2.mat.chi - L1.mat.chi:.3f} eV ; "
          f"ΔEv = {(L1.mat.Eg - L2.mat.Eg) - (L2.mat.chi - L1.mat.chi):.3f} eV")
    print("=" * 66)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--top", choices=["ReS2", "MoS2"], default="ReS2",
                    help="material colocado encima (x > 0); el otro va debajo (x < 0)")
    ap.add_argument("--tipo", choices=["auto", "np", "nN", "pP"], default="nN",
                    help="tipo de unión: np, nN, pP o auto")
    ap.add_argument("--ND1", type=float, default=1e17, help="cm^-3 (donadores capa 1, x < 0)")
    ap.add_argument("--NA1", type=float, default=0.0, help="cm^-3 (aceptores capa 1, x < 0)")
    ap.add_argument("--ND2", type=float, default=1e17, help="cm^-3 (donadores capa 2, x > 0)")
    ap.add_argument("--NA2", type=float, default=0.0, help="cm^-3 (aceptores capa 2, x > 0)")
    ap.add_argument("--t1", type=float, default=5.0, help="espesor capa 1 (nm)")
    ap.add_argument("--t2", type=float, default=5.0, help="espesor capa 2 (nm)")
    ap.add_argument("--dx", type=float, default=0.10, help="paso de malla (nm)")
    ap.add_argument("--T", type=float, default=300.0)
    ap.add_argument("--dEc", type=float, default=None, help="ΔEc experimental (eV); por defecto Anderson (chi2-chi1)")
    ap.add_argument("--sigma", type=float, default=0.0, help="carga de interfaz (cm^-2, en unidades de e)")
    ap.add_argument("--incompleta", action="store_true", help="activa ionización incompleta")
    ap.add_argument("--eps1", type=float, default=None)
    ap.add_argument("--chi1", type=float, default=None)
    ap.add_argument("--Eg1", type=float, default=None)
    ap.add_argument("--me1", type=float, default=None)
    ap.add_argument("--mh1", type=float, default=None)
    ap.add_argument("--eps2", type=float, default=None)
    ap.add_argument("--chi2", type=float, default=None)
    ap.add_argument("--Eg2", type=float, default=None)
    ap.add_argument("--me2", type=float, default=None)
    ap.add_argument("--mh2", type=float, default=None)
    ap.add_argument("--V", type=float, default=0.0, help="polarización para perfiles de bandas")
    ap.add_argument("--vmin", type=float, default=-2.0)
    ap.add_argument("--vmax", type=float, default=0.5)
    ap.add_argument("--nv", type=int, default=40)
    ap.add_argument("--exp", type=str, default=None, help="CSV con columnas V, C")
    ap.add_argument("--area", type=float, default=None, help="área del dispositivo en cm^2")
    ap.add_argument("--cunits", choices=["F", "nF", "pF"], default="pF", help="unidades de C en el CSV")
    ap.add_argument("--fitrange", type=float, nargs=2, default=None, help="ventana de V para ajuste lineal 1/C^2")
    ap.add_argument("--out", type=str, default="mos2_res2")
    ap.add_argument("--show", action="store_true")
    args = ap.parse_args()

    dev = default_device(
        ND1=args.ND1 * 1e6,
        NA1=args.NA1 * 1e6,
        ND2=args.ND2 * 1e6,
        NA2=args.NA2 * 1e6,
        t1=args.t1 * 1e-9,
        t2=args.t2 * 1e-9,
        top_mat=args.top,
        T=args.T,
        sigma=args.sigma * q * 1e4,
        dEc=args.dEc,
        incomplete=args.incompleta,
        dx=args.dx * 1e-9,
        junction_type=args.tipo,
        eps1=args.eps1,
        chi1=args.chi1,
        Eg1=args.Eg1,
        me1=args.me1,
        mh1=args.mh1,
        eps2=args.eps2,
        chi2=args.chi2,
        Eg2=args.Eg2,
        me2=args.me2,
        mh2=args.mh2,
    )
    S = build(dev)
    cv = load_cv(args.exp) if args.exp else None
    sol, an, f1, f2 = make_plots(dev, S, args, cv)
    report(dev, S, sol, an)
    print(f"Figuras: {f1}, {f2}")


if __name__ == "__main__":
    main()
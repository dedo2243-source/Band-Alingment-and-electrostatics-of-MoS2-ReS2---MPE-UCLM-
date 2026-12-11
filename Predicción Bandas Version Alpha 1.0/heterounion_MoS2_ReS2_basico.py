#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Estimación analítica de primer orden para heterounión MoS2 / ReS2
(capa inferior x < 0 y capa superior x > 0) en equilibrio (V = 0).

Soporta uniones n-p (agotamiento clásico), n-N y p-P (calculando V_bi
a partir de afinidades, gaps, masas efectivas y dopajes).
"""
import numpy as np
import matplotlib.pyplot as plt

# Constantes
q = 1.602176634e-19     # C
eps0 = 8.8541878128e-12  # F/m
kB_eV = 8.617333262e-5   # eV/K
kB_J = 1.380649e-23      # J/K
hP = 6.62607015e-34      # J s
m0 = 9.1093837015e-31    # kg


def dos_c(me, mh, T):
    Nc = 2.0 * (2.0 * np.pi * me * m0 * kB_J * T / hP**2) ** 1.5
    Nv = 2.0 * (2.0 * np.pi * mh * m0 * kB_J * T / hP**2) ** 1.5
    return Nc, Nv


# --- Parámetros: capa 1 (abajo, x < 0) y capa 2 (arriba, x > 0) ---
mat1_name, mat2_name = "MoS2", "ReS2"
eps_r1, eps_r2 = 5.2, 6.0
chi1, chi2 = 4.15, 4.40     # eV
Eg1, Eg2 = 1.80, 1.48       # eV
me1, mh1 = 0.45, 0.55       # m0
me2, mh2 = 0.30, 0.90       # m0
T = 300.0                   # K

# Tipo de unión: "np", "nN" o "pP"
junction_type = "nN"

# Dopajes (en m^-3; p. ej. 1e17 cm^-3 = 1e23 m^-3)
ND1, NA1 = 1e23, 0.0
ND2, NA2 = 1e23, 0.0

# Espesores físicos de cada capa (en m)
t1, t2 = 5.0e-9, 5.0e-9

eps1, eps2 = eps_r1 * eps0, eps_r2 * eps0
Nc1, Nv1 = dos_c(me1, mh1, T)
Nc2, Nv2 = dos_c(me2, mh2, T)
kT = kB_eV * T

if junction_type == "np":
    V_bi = chi2 - chi1 + Eg2 - kT * np.log(Nc1 * Nv2 / (ND1 * NA2))
    den = eps1 * ND1 + eps2 * NA2
    xn = np.sqrt(2.0 * eps1 * eps2 * NA2 * max(V_bi, 1e-6) / (q * ND1 * den))
    xp = np.sqrt(2.0 * eps1 * eps2 * ND1 * max(V_bi, 1e-6) / (q * NA2 * den))
    w_left = min(t1, max(4.0 * xn, 0.5 * t1))
    w_right = min(t2, max(4.0 * xp, 0.5 * t2))
    x = np.linspace(-w_left, w_right, 2000)

    psi = np.where(
        x < -xn, V_bi,
        np.where(x < 0.0, V_bi - q * ND1 * (x + xn) ** 2 / (2.0 * eps1),
        np.where(x < xp, q * NA2 * (x - xp) ** 2 / (2.0 * eps2), 0.0)),
    )
    print(f"[{mat1_name}/{mat2_name} | n-p] V_bi = {V_bi:.3f} V, xn = {xn*1e9:.2f} nm, xp = {xp*1e9:.2f} nm")

elif junction_type == "nN":
    phi_n1 = -chi1 - kT * np.log(Nc1 / ND1)
    phi_n2 = -chi2 - kT * np.log(Nc2 / ND2)
    V_bi = phi_n1 - phi_n2
    x = np.linspace(-t1, t2, 2000)

    ld1 = np.sqrt(eps1 * kT / (q * ND1))
    ld2 = np.sqrt(eps2 * kT / (q * ND2))
    l_eff = max(0.5 * (ld1 + ld2), 0.1e-9)
    psi = np.where(
        x < 0.0,
        V_bi * (1.0 - 0.5 * np.exp(x / l_eff)),
        V_bi * (0.5 * np.exp(-x / l_eff)),
    )
    print(f"[{mat1_name}/{mat2_name} | n-N] V_bi = {V_bi:.3f} V (L_D1 = {ld1*1e9:.2f} nm, L_D2 = {ld2*1e9:.2f} nm)")
    print("  Nota: estimación de orden cero; para acumulación fuerte en interfaz use el solver PB.")

elif junction_type == "pP":
    phi_p1 = -chi1 - Eg1 + kT * np.log(Nv1 / NA1)
    phi_p2 = -chi2 - Eg2 + kT * np.log(Nv2 / NA2)
    V_bi = phi_p1 - phi_p2
    x = np.linspace(-t1, t2, 2000)

    ld1 = np.sqrt(eps1 * kT / (q * NA1))
    ld2 = np.sqrt(eps2 * kT / (q * NA2))
    l_eff = max(0.5 * (ld1 + ld2), 0.1e-9)
    psi = np.where(
        x < 0.0,
        V_bi * (1.0 - 0.5 * np.exp(x / l_eff)),
        V_bi * (0.5 * np.exp(-x / l_eff)),
    )
    print(f"[{mat1_name}/{mat2_name} | p-P] V_bi = {V_bi:.3f} V (L_D1 = {ld1*1e9:.2f} nm, L_D2 = {ld2*1e9:.2f} nm)")
    print("  Nota: estimación de orden cero; para acumulación fuerte en interfaz use el solver PB.")

else:
    raise ValueError(f"Tipo de unión no soportado: {junction_type}")

chi = np.where(x < 0.0, chi1, chi2)
Eg = np.where(x < 0.0, Eg1, Eg2)
Ec = -chi - psi
Ev = Ec - Eg

# Referencia: Ec del lado inferior neutro (x[0]) en 0 eV
Ec0 = Ec[0]
Ec = Ec - Ec0
Ev = Ec - Eg

plt.figure(figsize=(7, 4.5))
plt.plot(x * 1e9, Ec, label="Ec")
plt.plot(x * 1e9, Ev, label="Ev")
plt.axvline(0.0, color="k", ls="--", lw=0.8, label="Interfaz (x = 0)")
plt.xlabel("x (nm)")
plt.ylabel("E (eV)")
plt.title(f"Bandas {mat1_name} (x<0) / {mat2_name} (x>0) [{junction_type}]")
plt.legend()
plt.tight_layout()
plt.show()
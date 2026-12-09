#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Heterounión MoS2 / ReS2: diagrama de bandas (versión final)
(capa inferior x < 0 = MoS2, capa superior x > 0 = ReS2), equilibrio V = 0.

Contenido:
  1. Base de datos bibliográfica (chi, E_V, E_g) y elección de un conjunto coherente.
  2. Diagrama de bandas de los materiales aislados respecto al vacío (E_vac = 0).
  3. Offsets dEc, dEv (ReS2 - MoS2) y clasificación I/II/III.
  4. Estimación analítica de primer orden de la curvatura de bandas (n-p, n-N, p-P).
  5. Sensibilidad a la dispersión bibliográfica (muestreo uniforme en intervalos).

Convención del proyecto:  E_vac = 0,  E_C = -chi,  E_V = -IP = E_C - E_g,
                          dEc = E_C(ReS2) - E_C(MoS2),  dEv = E_V(ReS2) - E_V(MoS2).
"""
import numpy as np
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# Constantes
# ---------------------------------------------------------------------------
q = 1.602176634e-19      # C
eps0 = 8.8541878128e-12  # F/m
kB_eV = 8.617333262e-5   # eV/K
kB_J = 1.380649e-23      # J/K
hP = 6.62607015e-34      # J s
m0 = 9.1093837015e-31    # kg


def dos_c(me, mh, T):
    Nc = 2.0 * (2.0 * np.pi * me * m0 * kB_J * T / hP**2) ** 1.5
    Nv = 2.0 * (2.0 * np.pi * mh * m0 * kB_J * T / hP**2) ** 1.5
    return Nc, Nv


# ---------------------------------------------------------------------------
# 1. DATOS BIBLIOGRÁFICOS  (chi = -CBM, IP = -VBM, ambos respecto al vacío, en eV)
#    Solo se emparejan valores de la MISMA fuente y método (conjunto coherente).
# ---------------------------------------------------------------------------
BIB = {
    # (chi, IP)   monocapa, cálculo DFT, referido al nivel de vacío
    "Ozcelik2016_PBE":   {"MoS2": (4.25, 5.84), "ReS2": (4.40, 5.73)},   # Özçelik et al., PRB 94, 035125
    "Ozcelik2016_HSE06": {"MoS2": (4.18, 6.33), "ReS2": (4.28, 6.24)},   # idem
}
# Otros valores localizados (no emparejables; se usan para fijar intervalos y contrastar):
#  MoS2 1L  Kang 2013 APL 102, 012111:  CBM ~ -4.3 (PBE y HSE06); VBM -5.87 (PBE) / -6.27 (HSE06)
#  MoS2     Sci. Rep. 5, 10990 (2015):  chi = 4.0 (1L), 4.07 (multicapa), valor asumido en simulación
#  MoS2 bulk (Phys. Rev. Mater./PMC9761681): IP = 5.86 eV, Phi = 5.3 eV (XPS); Phi literatura 4.54-5.45 eV
#  ReS2     arXiv:1910.12386:           chi = 4.5 eV (valor de literatura usado como entrada)
#  Gaps ReS2: 1.55 +- 0.05 (óptico, bulk, Tongay 2014); 1.50 (PL, pocas capas); GW 1.85 (1L) / 1.57 (bulk)
#  Gaps MoS2: 1.85 (óptico 1L), ~1.3-1.4 (bulk indirecto)
#  ReS2     Nat. Commun. 7, 13413 (2016) (fosforeno/ReS2): Phi = 5.1 eV MEDIDA por KPFM (punta calibrada con HOPG = 4.6 eV);
#           CBM = -4.68 eV y VBM = -6.05 eV (Eg = 1.37 eV) tomados de cálculos de primeros principios citados.
#  No se ha encontrado una medida experimental de chi para ReS2 (solo valores de cálculo o de literatura).

CONJUNTO = "Ozcelik2016_PBE"          # <- cambiar a "Ozcelik2016_HSE06" para el otro conjunto
(chi1, IP1) = BIB[CONJUNTO]["MoS2"]
(chi2, IP2) = BIB[CONJUNTO]["ReS2"]
Eg1, Eg2 = IP1 - chi1, IP2 - chi2     # gaps coherentes con los bordes de banda

# Parámetros electrostáticos SUPUESTOS (no vienen de la bibliografía anterior)
mat1_name, mat2_name = "MoS2", "ReS2"
eps_r1, eps_r2 = 5.2, 6.0
me1, mh1 = 0.45, 0.55       # m0
me2, mh2 = 0.30, 0.90       # m0
T = 300.0                   # K

junction_type = "nN"        # "np", "nN" o "pP"
ND1, NA1 = 1e23, 0.0        # m^-3 (1e17 cm^-3)
ND2, NA2 = 1e23, 0.0
t1, t2 = 5.0e-9, 5.0e-9     # m

eps1, eps2 = eps_r1 * eps0, eps_r2 * eps0
Nc1, Nv1 = dos_c(me1, mh1, T)
Nc2, Nv2 = dos_c(me2, mh2, T)
kT = kB_eV * T


# ---------------------------------------------------------------------------
# 3. Offsets y clasificación
# ---------------------------------------------------------------------------
def tipo_alineamiento(c1, v1, c2, v2):
    """Devuelve 'I', 'II' o 'III' (admite escalares o arrays). 1 = MoS2, 2 = ReS2."""
    iii = (c2 < v1) | (c1 < v2)                       # gap roto
    i = ((c2 - c1) * (v2 - v1) < 0) & np.logical_not(iii)   # gap anidado (straddling)
    return np.where(iii, "III", np.where(i, "I", "II"))


print("Offsets por conjunto bibliográfico (ReS2 - MoS2):")
for nombre, d in BIB.items():
    c1_, v1_ = -d["MoS2"][0], -d["MoS2"][1]
    c2_, v2_ = -d["ReS2"][0], -d["ReS2"][1]
    print(f"  {nombre:18s} dEc = {c2_ - c1_:+.3f} eV, dEv = {v2_ - v1_:+.3f} eV "
          f"-> tipo {tipo_alineamiento(c1_, v1_, c2_, v2_)}")

Ec1_0, Ec2_0 = -chi1, -chi2
Ev1_0, Ev2_0 = -IP1, -IP2
dEc, dEv = Ec2_0 - Ec1_0, Ev2_0 - Ev1_0
print(f"\nConjunto usado: {CONJUNTO}  -> Eg(MoS2) = {Eg1:.2f} eV, Eg(ReS2) = {Eg2:.2f} eV")
print(f"dEc = {dEc:+.3f} eV, dEv = {dEv:+.3f} eV -> tipo {tipo_alineamiento(Ec1_0, Ev1_0, Ec2_0, Ev2_0)}")

# ---------------------------------------------------------------------------
# 2. Diagrama de los materiales aislados respecto al vacío
# ---------------------------------------------------------------------------
fig0, ax0 = plt.subplots(figsize=(5.5, 4.5))
for x0, nombre, c, v, col in [(0.0, mat1_name, Ec1_0, Ev1_0, "tab:blue"),
                              (1.3, mat2_name, Ec2_0, Ev2_0, "tab:red")]:
    ax0.add_patch(plt.Rectangle((x0, v), 1.0, c - v, fc=col, alpha=0.15, ec=col, lw=2))
    ax0.plot([x0, x0 + 1], [c, c], color=col, lw=3)
    ax0.plot([x0, x0 + 1], [v, v], color=col, lw=3)
    ax0.text(x0 + 0.5, (c + v) / 2, nombre, ha="center", va="center", fontsize=13, weight="bold", color=col)
    ax0.text(x0 + 0.5, c + 0.08, f"$E_C$ = {c:.2f}", ha="center", fontsize=9)
    ax0.text(x0 + 0.5, v - 0.2, f"$E_V$ = {v:.2f}", ha="center", fontsize=9)
ax0.axhline(0.0, color="k", lw=1)
ax0.text(2.35, 0.08, "$E_{vac}=0$", ha="right", fontsize=10)
ax0.set_xlim(-0.2, 2.5)
ax0.set_ylim(min(Ev1_0, Ev2_0) - 0.5, 0.5)
ax0.set_xticks([])
ax0.set_ylabel("E (eV) respecto al vacío")
ax0.set_title(f"Materiales aislados ({CONJUNTO})")
fig0.tight_layout()
fig0.savefig("fig_bandas_aislados_MoS2_ReS2.png", dpi=300)

# ---------------------------------------------------------------------------
# 4. Curvatura de bandas: estimación analítica de primer orden
# ---------------------------------------------------------------------------
EF_abs = None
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
    EF_abs = phi_n2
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
    EF_abs = phi_p2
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
if EF_abs is not None:
    plt.axhline(EF_abs - Ec0, color="k", ls=":", lw=1.2, label="$E_F$")
plt.axvline(0.0, color="k", ls="--", lw=0.8, label="Interfaz (x = 0)")
plt.xlabel("x (nm)")
plt.ylabel("E (eV)")
plt.title(f"Bandas {mat1_name} (x<0) / {mat2_name} (x>0) [{junction_type}]\n"
          f"$\\Delta E_C$ = {dEc:+.2f} eV, $\\Delta E_V$ = {dEv:+.2f} eV", fontsize=10)
plt.legend()
plt.tight_layout()
plt.savefig("fig_bandas_MoS2_ReS2.png", dpi=300)

# ---------------------------------------------------------------------------
# 5. SENSIBILIDAD A LA DISPERSIÓN BIBLIOGRÁFICA
# Cada parámetro se toma uniforme entre el mínimo y el máximo de los valores
# bibliográficos de la tabla (intervalo). Se generan N combinaciones al azar y
# para cada una se recalculan dEc, dEv y el tipo de alineamiento.
# ---------------------------------------------------------------------------
rango = {
    "chi_MoS2": (4.00, 4.30),   # Sci.Rep.2015 (4.0), Ozcelik HSE06 (4.18), Ozcelik PBE (4.25), Kang (4.3)
    "IP_MoS2":  (5.84, 6.33),   # Ozcelik PBE ... Ozcelik HSE06 (Kang 5.87-6.27 cae dentro)
    "chi_ReS2": (4.28, 4.68),   # Ozcelik HSE06 (4.28), Ozcelik PBE (4.40), arXiv:1910.12386 (4.5), Nat.Commun.7,13413 (4.68)
    "IP_ReS2":  (5.73, 6.24),   # Ozcelik PBE ... Ozcelik HSE06 (solo una fuente)
}
rng = np.random.default_rng(1)
N = 5000
m = {k: rng.uniform(*v, N) for k, v in rango.items()}
c1, v1 = -m["chi_MoS2"], -m["IP_MoS2"]
c2, v2 = -m["chi_ReS2"], -m["IP_ReS2"]
dEc_s, dEv_s = c2 - c1, v2 - v1
tipos = tipo_alineamiento(c1, v1, c2, v2)
print(f"\nSensibilidad ({N} combinaciones):")
for t in ("I", "II", "III"):
    print(f"  Fracción tipo {t:3s}: {100 * np.mean(tipos == t):.1f} %")
print("  Correlación de cada parámetro con dEc / dEv:")
for k, v in m.items():
    print(f"    {k:9s} {np.corrcoef(v, dEc_s)[0, 1]:+.2f} / {np.corrcoef(v, dEv_s)[0, 1]:+.2f}")

fig, ax = plt.subplots(1, 2, figsize=(9, 3.5))
ax[0].hist(dEc_s, bins=40, color="tab:blue")
ax[0].set_xlabel("ΔE_C (eV)")
ax[1].hist(dEv_s, bins=40, color="tab:orange")
ax[1].set_xlabel("ΔE_V (eV)")
for a in ax:
    a.axvline(0.0, color="k", lw=0.8)
    a.set_ylabel("Realizaciones")
fig.tight_layout()
fig.savefig("fig_sensibilidad_MoS2_ReS2.png", dpi=300)

plt.show()

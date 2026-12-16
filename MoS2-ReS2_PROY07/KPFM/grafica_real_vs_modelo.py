import numpy as np
import matplotlib.pyplot as plt
from scipy.special import erf
from pathlib import Path


# ==========================================================
# 1. PARÁMETROS MODIFICABLES
# ==========================================================

# Archivo experimental (misma carpeta que el código)
archivo = "perfil_experimental_final.txt"

# Número de líneas de cabecera del archivo
skiprows = 3

# Potencial inicial del modelo teórico (mV)
V0 = -2020

# Diferencias de potencial (mV)
delta_V1 = 380       # Caída: 340 sin apantallamiento, 380 con apantallamiento
delta_V2 = 250       # Subida

# Posiciones de las transiciones (micrómetros)
x1 = 25.4            # Posición de la caída
x2 = 32.3            # Posición de la subida

# Resolución espacial efectiva del KPFM (FWHM en micrómetros)
resolucion_espacial = 1.0

# Desplazamiento vertical del perfil experimental (mV)
offset_exp = 0

# Desplazamiento horizontal del perfil experimental (micrómetros)
offset_x = 0

# Límites de los ejes (None para límites automáticos)
xlim = None
ylim = None

# Formato de las curvas
color_exp = "black"
color_teo = "red"

grosor_exp = 1.8
grosor_teo = 2.2

estilo_exp = "-"
estilo_teo = "--"

# Guardar figura
guardar_figura = False
nombre_figura = "comparacion_KPFM.pdf"


# ==========================================================
# 2. CARGA DEL PERFIL EXPERIMENTAL
# ==========================================================

ruta = Path(__file__).resolve().parent / archivo

datos = np.loadtxt(ruta, skiprows=skiprows)

# Conversión de unidades
x_exp = datos[:, 0] * 1e6       # Metros a micrómetros
V_exp = datos[:, 1] * 1e3       # Voltios a milivoltios

# Desplazamientos opcionales
x_exp = x_exp + offset_x
V_exp = V_exp + offset_exp

# Ordenar los datos según la posición
orden = np.argsort(x_exp)

x_exp = x_exp[orden]
V_exp = V_exp[orden]


# ==========================================================
# 3. RESOLUCIÓN ESPACIAL DEL KPFM
# ==========================================================

# Conversión de FWHM a desviación típica de la gaussiana
sigma = resolucion_espacial / (2 * np.sqrt(2 * np.log(2)))

if resolucion_espacial < 0:
    raise ValueError("La resolución espacial no puede ser negativa.")

if x1 >= x2:
    raise ValueError("La caída debe situarse antes de la subida.")

# Malla espacial del modelo teórico
x_teo = np.linspace(x_exp.min(), x_exp.max(), 10000)


# ==========================================================
# 4. CONVOLUCIÓN GAUSSIANA
# ==========================================================

def escalon_suavizado(x, xc, sigma):
    """
    Convolución analítica de un escalón de Heaviside
    con una función gaussiana normalizada.

    x: posición espacial (micrómetros)
    xc: posición central de la transición
    sigma: desviación típica de la gaussiana
    """

    if sigma == 0:
        return np.heaviside(x - xc, 0.5)

    return 0.5 * (
        1 + erf((x - xc) / (np.sqrt(2) * sigma))
    )


# ==========================================================
# 5. MODELO TEÓRICO
# ==========================================================

V_teo = (
    V0
    - delta_V1 * escalon_suavizado(x_teo, x1, sigma)
    + delta_V2 * escalon_suavizado(x_teo, x2, sigma)
)


# ==========================================================
# 6. REPRESENTACIÓN GRÁFICA
# ==========================================================

fig, ax = plt.subplots(figsize=(10, 5))

# Perfil experimental
ax.plot(
    x_exp,
    V_exp,
    color=color_exp,
    linewidth=grosor_exp,
    linestyle=estilo_exp,
    label="Perfil experimental"
)

# Perfil teórico con resolución espacial
ax.plot(
    x_teo,
    V_teo,
    color=color_teo,
    linewidth=grosor_teo,
    linestyle=estilo_teo,
    label="Modelo teórico"
)

# Etiquetas de los ejes
ax.set_xlabel(r"Posición ($\mu$m)", fontsize=14)
ax.set_ylabel(r"$V_{\mathrm{CPD}}$ (mV)", fontsize=14)

# Formato de los ejes
ax.tick_params(
    axis="both",
    direction="in",
    labelsize=12
)

# Cuadrícula
ax.grid(True, linestyle="--", alpha=0.25)

# Leyenda
ax.legend(fontsize=12, loc="best")

# Límites de los ejes
if xlim is not None:
    ax.set_xlim(xlim)

if ylim is not None:
    ax.set_ylim(ylim)

plt.tight_layout()


# ==========================================================
# 7. GUARDAR Y MOSTRAR LA FIGURA
# ==========================================================

if guardar_figura:
    plt.savefig(
        Path(__file__).resolve().parent / nombre_figura,
        dpi=300,
        bbox_inches="tight"
    )

plt.show()
# Curvatura de bandas MoS₂/ReS₂

Instala numpy y matplotlib: `python -m pip install numpy matplotlib`.
Ejecuta `python bandas_curvadas.py`. En Windows puede usarse `py bandas_curvadas.py`.
Mueve los tres deslizadores y pulsa Guardar figura. En un entorno sin escritorio utiliza `--sin-ventana`. Se exportan PDF, PNG, CSV y parámetros JSON.

## Datos verificados de la tabla anterior
Caso por defecto: Wadhwa, Applied Surface Science 569 (2021), 150949, DOI https://doi.org/10.1016/j.apsusc.2021.150949, p. 5 del PDF, figura 4 y texto tras ecuación (2).

| Material | χ (eV) | Eg (eV) | Φ (eV) | Ec (eV) | Ev (eV) |
|---|---:|---:|---:|---:|---:|
| MoS₂ | 4.71 | 1.73 | 5.00 | −4.71 | −6.44 |
| ReS₂ | 4.99 | 1.55 | 5.29 | −4.99 | −6.54 |

Ec=−χ; Ev=−χ−Eg; EF=−Φ. Ev también se obtiene de −Φ−(EF−Ev), con 1.44 y 1.25 eV. Los gaps proceden de caracterización óptica; no son gaps cuasipartícula exactos. El estudio usa nanoestructuras, no dos monocapas ideales.
Los offsets del modelo de afinidades son ΔEc=−0.28 eV y ΔEv=−0.10 eV, Re−Mo. No se sustituyen por los offsets Kraut experimentales −0.30 y −0.12 eV, pues corresponden a otra determinación de la heterointerfaz.

## Ampliación física
El equilibrio requiere un único EF. Tomando ψ a la izquierda igual a cero:

V = ψ(+∞)−ψ(−∞) = ΦMo−ΦRe = −0.29 V.
Ec(x)=Ec inicial−ψ(x); Ev(x)=Ev inicial−ψ(x), para energía en eV y ψ en voltios.
El EF común es −5.00 eV. El vacío local se desplaza como −ψ(x); después del contacto ya no debe suponerse un vacío plano global.

Se resuelve un modelo de apantallamiento lineal: ψ''=(ψ−ψ_infinito)/λ² en cada material. Entre ellos hay una separación dieléctrica de espesor d, sin carga volumétrica: ψ''=0. Se exige continuidad de ψ y de εE, sin cargas laminares libres adicionales.

Para Mo (x≤0): ψ=A exp(x/λMo).
Para Re (x≥d): ψ=V+B exp[−(x−d)/λRe].
En la separación: ψ=A+εMo A x/(εgap λMo).
A=V/[1+εMo λRe/(εRe λMo)+εMo d/(εgap λMo)].
B=−εMo λRe A/(εRe λMo).
E=−ψ'; ρ=−εψ''. Las cargas integradas son iguales y opuestas.

## Qué es supuesto
λMo=λRe=10 nm, εrMo=εrRe=6, εr_gap=1 y d=0.65 nm son valores ILUSTRATIVOS, no extraídos de los cinco artículos. d representa la separación electrostática del modelo, no una distancia cristalográfica verificada. Puedes cambiarlos con los deslizadores o --l-mo, --l-re, --d, --eps-mo, --eps-re y --eps-gap.

El modelo muestra curvatura y redistribución compatibles con sus ecuaciones y condiciones de contorno. No obtiene λ de dopaje medido, ni resuelve Poisson junto con poblaciones de portadores de un semiconductor 2D. La carga es la requerida por la respuesta lineal supuesta, no una medición de electrones transferidos. La linealización no está garantizada para 0.29 V; úsalo como modelo ilustrativo, no como predicción cuantitativa de carga.

Los materiales son semiinfinitos. No describe agotamiento completo de una monocapa, tamaño finito, estados de interfaz, capacitancia cuántica, dipolos químicos, túnel ni anisotropía tensorial. La coordenada es perpendicular a las capas: no equivale directamente a un perfil KPFM lateral sobre un borde de solapamiento. No asigna bandas electrónicas a la separación vdW.

## Otros artículos
Puedes seleccionar --caso bellus, ozcelik_pbe u ozcelik_hse. Estos registros no dan ambas Φ; el programa exige --phi-mo y --phi-re, que quedan registrados como hipótesis. No presume un Fermi en mitad del gap ni traslada automáticamente las Φ de Wadhwa a otras muestras. Kang no aporta ReS₂; Varghese trata WSe₂/ReS₂ y no suministra la pareja de Φ necesaria. Sus datos siguen disponibles en el JSON de trazabilidad, pero no se mezclan para fabricar un contacto completo.

## Lectura de la figura
Arriba izquierda: bandas curvadas; líneas punteadas débiles: bandas de materiales aislados; línea negra: EF común. Arriba derecha: potencial. Abajo izquierda: campo. Abajo derecha: carga volumétrica. La región beige es la separación vdW.
Con los valores iniciales, Mo pierde electrones y queda con carga positiva; Re los recibe. El potencial decrece hacia Re. Aumentar λ extiende la curvatura; no cambia el potencial remoto fijado por las Φ. El reparto de caída entre materiales y separación sí cambia.

# Muestreo de alineamiento MoS2/ReS2

## Qué contiene y cómo ejecutarlo

Código completo: `muestreo_mpe.py`. Datos transcritos y procedencia:
`datos_papers.json` y `datos_extraidos.csv`. La carpeta `resultados` incluye
una ejecución real de 100 000 muestras por escenario, semilla 2026.

En una terminal abierta en esta carpeta:

```bash
python -m pip install -r requirements.txt
python muestreo_mpe.py
```

No necesita Internet para ejecutarse una vez instaladas las dependencias.
Genera sus resultados en la carpeta `resultados` del directorio desde donde
se ejecuta. Para exportar también las muestras individuales:

```bash
python muestreo_mpe.py --n 100000 --seed 2026 --guardar-muestras
```

Para cambiar la semianchura HIPOTÉTICA del desplazamiento de Bellus:

```bash
python muestreo_mpe.py --bellus-window 0.10 --salida resultados_bellus010
```

Se mantienen separados los escenarios; no se calcula un porcentaje que mezcle artículos.
Si se modifican los datos JSON, hay que actualizar su procedencia y revisar las
etiquetas de los escenarios: los títulos actuales describen los valores originales.

## Objetivo y teoría

No se simulan movimientos de electrones ni fluctuaciones temporales de una muestra.
Se propagan posibles valores de entrada a través de un modelo de alineamiento.
Cada sorteo representa una realización de los parámetros bajo una distribución
que debe justificarse. Para una entrada X y un modelo Y=f(X), las repeticiones
aproximan la distribución de Y. La fracción de tipo I es el promedio del indicador
1[tipo(X)=I]. Por la ley de los grandes números converge al resultado de la
distribución supuesta, NO necesariamente a una probabilidad física universal.

Referencia metodológica: JCGM 101:2008, *Propagation of distributions using a
Monte Carlo method*, https://doi.org/10.59161/JCGM101-2008. Para salidas múltiples,
JCGM 102:2011. Este paquete es un análisis exploratorio condicionado; no declara
una evaluación metrológica completa de la muestra.

La incertidumbre numérica de una fracción p estimada con N muestras es del orden
sqrt[p(1-p)/N]. Con N=100000, su máximo es 0.158 puntos porcentuales (una desviación
estándar). Aumentar N reduce este error numérico; no corrige una mala distribución,
un modelo incompleto o la falta de datos. Se exportan intervalos Wilson al 95 %
para el error de Monte Carlo, que no son intervalos de incertidumbre física total.
Los cuantiles 2.5/97.5 de los offsets describen la distribución de salida supuesta.

## Datos verificados y selección de artículos

### Bellus et al. (vault original)

*Type-I van der Waals heterostructure formed by MoS2 and ReS2 monolayers*,
Nanoscale Horizons 2, 31–36 (2017), https://doi.org/10.1039/C6NH00144K.
Figura 2a, p. 4 del PDF suministrado (incluye portada), p. impresa 33.

Posiciones calculadas respecto al vacío, en eV:

| Material | Ec | Ev | Eg=Ec-Ev (derivado) |
|---|---:|---:|---:|
| MoS2 | -4.25 | -5.91 | 1.66 |
| ReS2 | -4.46 | -5.78 | 1.32 |

Es una referencia de monocapas. La figura no proporciona una distribución de
incertidumbre para esas cuatro energías. No se asigna un error estadístico
inventado. Su caso nominal es tipo I.

### Wadhwa et al. (vault original)

*Investigation of charge transport and band alignment of MoS2-ReS2 heterointerface
for high performance and self-driven broadband photodetection*, Applied Surface
Science 569, 150949 (2021), https://doi.org/10.1016/j.apsusc.2021.150949.

Página 5 del PDF: figura 4, ecuaciones 1–2 y texto. Figura 5: p. 6.
Preparación y morfología: p. 3, figuras 1–2. No es el mismo sistema que Bellus:
MoS2 vertical con nanohojas de ReS2 depositadas.

- VBO = Ev_MoS2 - Ev_ReS2 = +0.12 ±0.10 eV.
- Eg_MoS2 = 1.73 eV; Eg_ReS2 = 1.55 eV (estimaciones ópticas de Tauc).
- CBO = Ec_MoS2 - Ec_ReS2 = VBO + Eg_MoS2 - Eg_ReS2 = +0.30 ±0.10 eV.
- Afinidades: chi_MoS2=4.71 eV; chi_ReS2=4.99 eV.
- Funciones de trabajo: Phi_MoS2=5.00 eV; Phi_ReS2=5.29 eV.

Las últimas cuatro cantidades están comunicadas en el texto principal; las
curvas suplementarias S4 no se han inspeccionado en este paquete. Las afinidades
con los gaps permiten un segundo cálculo nominal por la regla de afinidad:
DeltaEc=-0.28 eV y DeltaEv=-0.10 eV (convención Re menos Mo).
No se mezcla ni se promedia con el resultado XPS: no son observaciones independientes.

El pasaje revisado no identifica la distribución ni el factor de cobertura del
±0.10 eV. Un intervalo uniforme, una desviación estándar normal y una incertidumbre
expandida son interpretaciones distintas. Se exploran por separado, sin atribuir
ninguna de ellas al artículo como hecho confirmado.

Los gaps se mantienen fijos porque no tenemos incertidumbres cuantificadas y
compatibles para sortearlos. Esto omite parte de la incertidumbre total. Además,
usar gaps ópticos para reconstruir offsets reproduce el esquema del artículo;
no demuestra que sean iguales a los gaps electrónicos de cuasipartículas.

### Por qué no se mezclan todos los papers en una distribución

- Kang: fig. 2, p. 3 y fig. 4, p. 4, útil para métodos y capas de MoS2;
  no proporciona por sí solo el conjunto equivalente de ReS2.
- Mak: fig. 3, p. 3, describe evolución óptica; un gap no fija posiciones absolutas.
- Tongay: figs. 1/3, pp. 2/4, sirve para ReS2 y acoplamiento; no completa por sí
  solo una tabla de afinidades/offsets con incertidumbres para cada capa.
- Zong (extra, archivo 1-s2.0-S0749603618312540-main.pdf): fig. 2, p. 2, monocapa/bicapa;
  no combinar gráficos con ceros de energía propios como si compartiesen vacío.
- Luo (extra, Tunable.pdf): figs. 3–5, pp. 3–5, justifica estudiar separación/carga;
  NO justifica numéricamente una incertidumbre de ±0.20 eV para Bellus.
- Saeed: revisar fase y consistencia de clasificación antes de extraer entradas.
- Chiu estudia MoS2/WSe2; no se usan sus offsets como si fueran de MoS2/ReS2.

PBE y HSE06 son escenarios metodológicos diferentes. La diferencia entre sus
predicciones no es automáticamente una desviación estándar. Tampoco se pueden
mezclar condiciones de sustrato, dopaje y número de capas sin etiquetarlas.
Este paquete no simula dependencia del número de capas: faltan conjuntos completos
y comparables para hacerlo. Al disponer de ellos se ejecuta cada condición aparte.

## Clasificación y correlaciones

Convención del código: DeltaEc=Ec_Re-Ec_Mo; DeltaEv=Ev_Re-Ev_Mo.
Gap global del diagrama: min(Ec_Mo,Ec_Re)-max(Ev_Mo,Ev_Re).

1. Gap global negativo: III (solapamiento de bandas).
2. Gap global cero o bordes iguales, dentro de tolerancia numérica: Frontera.
3. Gap global positivo y offsets de signo opuesto: I.
4. Gap global positivo y offsets del mismo signo: II.

Es una clasificación del diagrama de bandas dado; no una solución autoconsistente
del contacto ni un cálculo del estado final de una heterounión de gap roto.

En Wadhwa se sortea x=VBO y se calcula CBO=x+0.18 eV. Así:
DeltaEv=-x y DeltaEc=-x-0.18. Ambos offsets están correlacionados perfectamente
en este modelo de gaps fijos. Sortear CBO y VBO independientemente violaría la
relación física entre ellos y produciría gaps incompatibles.

La escala elegida para reconstruir el diagrama es Ev_Mo=0, Ec_Mo=1.73,
Ev_Re=-x, Ec_Re=-x+1.55. Es referencia RELATIVA, no el vacío.

Con estos gaps, tipo I ocurre exactamente para -0.18 < x < 0; tipo III para
x < -1.73 o x > 1.55; el resto regular es tipo II. Los puntos exactos son fronteras.
Esta solución analítica sirve para verificar el Monte Carlo.

## Escenarios incluidos

1. Wadhwa uniforme: x~U(0.02,0.22). Hipótesis de intervalo acotado y densidad uniforme.
2. Wadhwa normal sigma=0.10: x~N(0.12,0.10²). Supone que el ± es una desviación estándar.
3. Wadhwa normal sigma=0.05: supone que ±0.10 era una incertidumbre expandida con k=2.
   Es una comprobación de sensibilidad, no un factor de cobertura documentado.
4. Bellus: desplazar rígidamente ambas bandas de ReS2 mediante s~U(-h,h), h=0.20 eV
   por defecto. Es una perturbación HIPOTÉTICA elegida para explorar las fronteras,
   no un error de Bellus ni una medida del dipolo interfacial.

Para Bellus: DeltaEc=-0.21+s; DeltaEv=+0.13+s. El tipo I se mantiene para
-0.13<s<0.21 eV. Un h=0.10 conserva tipo I; un h=0.20 permite salir del intervalo
por su extremo inferior. El 82.5 % analítico de tipo I para h=0.20 depende totalmente
del rango y distribución elegidos. El barrido de h muestra esta dependencia.

## Resultados de la ejecución incluida

| Escenario | I | II | III |
|---|---:|---:|---:|
| Wadhwa uniforme | 0.000 % | 100.000 % | 0.000 % |
| Wadhwa normal sigma=0.10 | 11.279 % | 88.721 % | 0.000 % |
| Wadhwa normal sigma=0.05 | 0.815 % | 99.185 % | 0.000 % |
| Bellus s uniforme ±0.20 eV | 82.331 % | 17.669 % | 0.000 % |

Son resultados de N=100000 y semilla 2026. Un cero observado no siempre implica
probabilidad matemáticamente nula: las gaussianas tienen colas no acotadas.
Para el uniforme de Wadhwa sí se puede demostrar que todo su soporte es tipo II.

## Qué figuras se generan

Cada escenario incluye PNG y PDF con histogramas de offsets, su correlación y
fracciones por tipo. Además: `barrido_bellus.png`, porcentajes frente a semianchura.
CSV: nominales, fracciones, estadisticas y sensibilidad_bellus. `metadatos.json`
registra semilla, N, datos, versiones y supuestos. Las muestras CSV se exportan
solo con --guardar-muestras.

## Texto defendible para el trabajo

Se propagaron valores de entrada mediante muestreo Monte Carlo, manteniendo
separados los sistemas bibliográficos. En el caso de Wadhwa, el offset de
conducción se derivó del de valencia y de los gaps, conservando su dependencia.
Se compararon interpretaciones alternativas de la incertidumbre publicada,
puesto que la distribución y su cobertura no están identificadas en el pasaje
consultado. Las fracciones obtenidas son condicionales a esas hipótesis y a los
gaps fijados. Para Bellus se realizó un análisis separado de sensibilidad a un
desplazamiento relativo de bandas, sin atribuirle una incertidumbre experimental.

No afirmar: «MoS2/ReS2 tiene una probabilidad universal del 89 % de ser tipo II».
Sí afirmar: «Bajo la hipótesis normal sigma=0.10 eV y gaps fijos del caso Wadhwa,
alrededor del 89 % de las realizaciones del modelo resultan tipo II».

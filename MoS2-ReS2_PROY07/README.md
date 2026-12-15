# Band alignment and electrostatics of MoS₂/ReS₂

Proyecto PROY07 · Materiales para la Energía · Grado en Física · UCLM (2026/27).

Álvaro Jiménez Redondo, Guillermo Bellido Varela, Martos Martínez González y Rubén Quintanilla Merenciano.

Estudiamos el alineamiento de bandas de MoS₂/ReS₂, su dependencia de los datos bibliográficos y el contraste de potencial superficial medido por KPFM.

## Carpetas

- `Heterounion/`: datos bibliográficos, diagramas al vacío, modelo electrostático de contacto y figuras de la presentación. Incluye su README.
- `Montecarlo/`: sensibilidad a la dispersión bibliográfica, histogramas y tablas. Incluye su README.
- `KPFM/`: carpeta original del grupo, conservada íntegramente (PDF y perfiles TXT). No se ha modificado ni se ha añadido ningún archivo a ella.
- `reproducir.py`: ejecuta las figuras de Heterounion y Montecarlo desde cero.
- `comprobar.py`: pruebas sencillas de clasificación y electrostática.

## Cómo reproducirlo

Se ha comprobado con Python 3.13.5, NumPy 2.3.5 y Matplotlib 3.10.8. Se recomienda Python 3.11–3.13 y un entorno virtual. Desde la carpeta principal:

```bash
python -m pip install -r requirements.txt
python reproducir.py
python comprobar.py
```

En Windows puede sustituirse `python` por `py`. No se necesita conexión a Internet una vez instaladas las dependencias. Se guardan PDF, PNG y tablas CSV/JSON en las carpetas `resultados*` junto a los scripts. Los datos no se sobrescriben. Se fija la semilla 2026 y se usan 100 000 sorteos por escenario. La exportación es sin ventana por defecto; pueden darse pequeñas diferencias gráficas entre sistemas (fuentes/renderizado), no en los valores bajo el entorno fijado.

## Resultados principales

Convención: offsets ReS₂ − MoS₂; energías en eV.

| Escenario | ΔEC | ΔEV | Tipo |
|---|---:|---:|---|
| Bellus, monocapas GGA | −0.21 | +0.13 | I |
| Özçelik, monocapas PBE | −0.15 | +0.11 | I |
| Özçelik, monocapas HSE06 | −0.10 | +0.09 | I |
| Wadhwa, regla del vacío | −0.28 | −0.10 | II |
| Wadhwa, offsets XPS (Kraut y gaps) | −0.30 | −0.12 | II |

| Monte Carlo | I | II | III |
|---|---:|---:|---:|
| Monocapas GGA | 100 % | 0 % | 0 % |
| Monocapas HSE06 | 100 % | 0 % | 0 % |
| Wadhwa uniforme (hipótesis) | 0 % | 100 % | 0 % |
| Wadhwa normal (hipótesis) | 11.2 % | 88.8 % | 0 % |

Estos porcentajes describen las entradas elegidas, no una probabilidad universal de la heterounión. Los bordes de banda dependen de capas, método y entorno. El CPD no equivale a un offset. El modelo lineal de contacto es ilustrativo; no es una medida de carga transferida.

## Decisiones de organización y comprobación

- Se retiraron las versiones Alpha y la carpeta antigua `bandas/`, que eran iteraciones anteriores con modelos y supuestos diferentes. No se consideran resultados finales. Se mantiene la tabla bibliográfica original completa, incluidos registros exploratorios y valores ausentes.
- Se centralizó el JSON de parámetros y el CSV de trazabilidad en `Heterounion/`; se corrigió la importación rota del Monte Carlo. No se han cambiado las entradas de N1, los sorteos, las semillas, los parámetros de contacto ni el estilo de las figuras que ya generaban los scripts finales.
- Se añadieron dos reconstrucciones de figuras de la presentación. Los originales gráficos se conservan en `Heterounion/referencia/`. No se disponía del código original de esas dos imágenes: la gráfica de capas usa lecturas aproximadas, separadas de los datos del Monte Carlo. No sirve como nuevo dato de precisión.
- En el mismo entorno se compararon las versiones originales (con los ficheros colocados juntos para reparar las rutas) y las nuevas: las seis figuras PNG de referencia ejecutadas son iguales píxel a píxel (N1 Bellus, las cuatro de Monte Carlo y los cuatro paneles de curvatura en una figura). Los cinco CSV comparados son iguales byte a byte. Los cinco archivos KPFM son idénticos a los del ZIP original.
- La carpeta KPFM contiene datos y explicación, pero no el script que generó el perfil comparativo del póster ni la selección exacta de mesetas, por lo que `reproducir.py` no reproduce ese bloque. No se ha inventado un ajuste, un caso ciego ni una incertidumbre experimental.

Se utilizó ChatGPT como apoyo para reorganizar y refactorizar el repositorio, reconstruir figuras ausentes y revisar documentación. La comprobación realizada fue la comparación con las salidas originales y pruebas numéricas de los modelos; el grupo debe revisar las decisiones y dominar el código antes de entregar.

## Bibliografía de referencia

Bellus et al. (2017), DOI: 10.1039/C6NH00144K; Wadhwa et al. (2021), DOI: 10.1016/j.apsusc.2021.150949; Kang et al. (2013), DOI: 10.1063/1.4774090; Özçelik et al. (2016), arXiv:1603.02619; Tongay et al. (2014), DOI: 10.1038/ncomms4252; Mak et al. (2010), DOI: 10.1103/PhysRevLett.105.136805; Geim y Grigorieva (2013), DOI: 10.1038/nature12385; Melitz et al. (2011), DOI: 10.1016/j.surfrep.2010.10.001. La procedencia de los parámetros está en `Heterounion/trazabilidad_datos.csv`.

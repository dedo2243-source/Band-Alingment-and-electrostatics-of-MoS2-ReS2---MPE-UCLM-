# Heterounión MoS₂/ReS₂

Calculamos las bandas de los materiales aislados y usamos un modelo sencillo para ver cómo se curvan al entrar en contacto.

## Ejecución

Desde esta carpeta (dependencias en `../requirements.txt`):

```bash
python alineamiento_N1.py --caso bellus
python alineamiento_N1.py --caso wadhwa
python bandas_curvadas.py
python figuras_presentacion.py
```

`alineamiento_N1.py` también acepta `ozcelik_pbe`, `ozcelik_hse`, `kang_oz_pbe` y `kang_oz_hse`. Genera la tabla de todos los casos y la figura del caso seleccionado en `resultados_N1/`.

`bandas_curvadas.py` guarda bandas, potencial, campo y carga en `resultados_curvatura/`. Con `--ventana` permite mover los deslizadores y guardar la figura; `--sin-ventana` es equivalente al modo por defecto. Por ejemplo, `python bandas_curvadas.py --l-mo 5 --l-re 15 --salida prueba` permite estudiar el apantallamiento sin sobrescribir los resultados habituales. Otros casos sin funciones de trabajo tabuladas requieren `--phi-mo` y `--phi-re` como hipótesis explícitas.

`figuras_presentacion.py` guarda dos reconstrucciones en `resultados_presentacion/`: comparación aislados/contacto y evolución con el número de capas. La carpeta `referencia/` contiene las imágenes originales de las diapositivas 7 y 11. No se disponía de sus scripts originales. Los datos de `capas_mos2.csv` proceden de una lectura aproximada de la gráfica de la presentación basada en Kang (salvo 1L, reconstruido con los datos del artículo); no se usan en la clasificación ni en Monte Carlo.

## Datos

`datos_bibliograficos.json` contiene los registros utilizados y las fuentes. `trazabilidad_datos.csv` permite consultar rápidamente las energías, los DOI/enlaces, las condiciones y la localización dentro de cada artículo. Son los mismos datos del repositorio original. No se completa ninguna función de trabajo ausente. El registro Varghese se conserva como aproximación exploratoria, no como dato de monocapa. Los artículos completos de Özçelik y Varghese no se encontraron en el ZIP de bibliografía adjunto a esta revisión; se mantiene su trazabilidad original sin presentarla como una nueva comprobación de dichos PDFs.

## Modelo al vacío

Tomando Evac = 0, EC = −χ, EV = EC − Eg y EF = −Φ si se conoce Φ. Restamos los bordes de MoS₂ a los de ReS₂. Primero comprobamos que no haya gap roto (tipo III); si no lo hay, signos opuestos de los offsets significan tipo I y signos iguales, tipo II. Si un offset o el gap común es prácticamente cero, se indica frontera. La clasificación no determina si los materiales están dopados n o p.

## Modelo de contacto

Para Wadhwa: χ(Mo/Re) = 4.71/4.99 eV, Eg = 1.73/1.55 eV, Φ = 5.00/5.29 eV. Los gaps se estimaron ópticamente; no son necesariamente gaps electrónicos exactos. El modelo al vacío da offsets −0.28 y −0.10 eV. No se sustituyen por los offsets experimentales de XPS (−0.30, −0.12 eV).

En equilibrio EF es común. Con ψ remoto de MoS₂ = 0, ψ remoto de ReS₂ = ΦMo − ΦRe = −0.29 V. Las bandas se desplazan como EC,V(x) = EC,V(aislado) − ψ(x) (energías en eV y potencial en V).

En ambos materiales se usa ψ'' = (ψ − ψ_remoto)/λ²; en el hueco vdW, ψ'' = 0. Se exige continuidad de ψ y de εE. El campo es E = −ψ' y la densidad de carga ρ = −εψ''. El perfil se exporta en unidades SI (x en nm).

Los valores λMo = λRe = 10 nm, εrMo = εrRe = 6, d = 0.65 nm y εr,vdW = 1 son supuestos ilustrativos. La carga integrada calculada es aproximadamente +0.645 mC/m² en Mo y −0.645 mC/m² en Re. No es una medición de carga; el modelo supone medios semiinfinitos, respuesta lineal y geometría normal a las capas. No resuelve poblaciones de portadores 2D ni representa directamente el recorrido lateral de la punta KPFM. Tampoco asigna bandas al hueco vdW.

Las pruebas de `../comprobar.py` comprueban casos I/II/III, frontera, ausencia de contacto si Φ es igual, continuidad del potencial y desplazamiento eléctrico, y neutralidad de carga.

# Monte Carlo: dispersión bibliográfica

Aquí repetimos el cálculo de offsets usando distintas entradas bibliográficas. No simulamos trayectorias de electrones ni un proceso temporal.

## Ejecución

Desde esta carpeta, con las dependencias del repositorio instaladas:

```bash
python montecarlo.py
```

Por defecto: 100 000 realizaciones por escenario, semilla 2026. Para repetir con otros valores:

```bash
python montecarlo.py --n 200000 --seed 2026 --salida prueba
```

Las figuras PNG/PDF, `resumen.csv`, `fracciones_exactas.csv`, `sensibilidad_un_parametro.csv` y `metadatos.json` se guardan en `resultados/`. Los datos se leen de `../Heterounion/datos_bibliograficos.json`; no hay copias que sincronizar.

## Qué sorteamos

- **Monocapas GGA:** Bellus, Özçelik PBE y Kang PBE (Kang solo aporta MoS₂). Las parejas (EV, EC) del mismo registro se conservan. Se da el mismo peso a cada artículo por material y se selecciona Mo y Re independientemente dentro de la familia. GGA y PBE no son métodos idénticos; PBE es un funcional de GGA.
- **Monocapas HSE06:** Özçelik y Kang. Se mantienen aparte porque el funcional modifica el gap. En ReS₂ solo hay un registro HSE06, de modo que no se representa toda su dispersión posible.
- **Wadhwa:** VBO = EV(MoS₂) − EV(ReS₂) = 0.12 ± 0.10 eV. El artículo no identifica en ese pasaje si el ± es una desviación estándar o un intervalo. Se comparan una uniforme de 0.02 a 0.22 eV y una normal de media 0.12 eV y σ = 0.10 eV. El CBO se calcula como VBO + EgMo − EgRe, con gaps fijos 1.73 y 1.55 eV. No se sortean CBO y VBO independientemente.

`--exploratorio-cinco` permite mezclar familias y el registro óptico condicional de Varghese. No es la conclusión principal, ya que las condiciones no son equivalentes.

## Resultados esperados

| Escenario | Tipo I | Tipo II | Tipo III | Frontera |
|---|---:|---:|---:|---:|
| GGA | 100 % | 0 % | 0 % | 0 % |
| HSE06 | 100 % | 0 % | 0 % | 0 % |
| Wadhwa uniforme | 0 % | 100 % | 0 % | 0 % |
| Wadhwa normal | 11.242 % | 88.758 % | 0 % | 0 % |

Los histogramas discretos de las monocapas tienen pocos picos porque hay pocos valores bibliográficos distintos. Se verifica la fracción exacta enumerando todas las combinaciones, y se hace un barrido de un borde de banda cada vez para examinar sensibilidad (no es otra distribución de errores físicos).

Más sorteos disminuyen el error de muestreo numérico, pero no la incertidumbre bibliográfica ni la del modelo. Los 100 % solo son robustos frente a las combinaciones incluidas; no demuestran que todas las monocapas reales sean tipo I. Los resultados de Wadhwa corresponden a nanoestructuras, no a las mismas dos monocapas. No se promedian ambos escenarios para dar una probabilidad universal.

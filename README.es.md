# Selección y optimización térmica de un disipador para GPU

**Diseño térmico, Método de Volúmenes Finitos (FVM) y minimización de masa para una NVIDIA GeForce RTX 5090**

[English](README.md) | [Informe técnico completo (PDF)](docs/technical-report-es.pdf) | [Detalle del modelo (en inglés)](docs/model.md)

## Descripción

Proyecto académico grupal de Termofluidos II (ITBA). Se desarrolló una metodología en dos etapas para seleccionar y optimizar un sistema de refrigeración por aire forzado de una GPU destinada al cómputo de inteligencia artificial, considerando una potencia térmica de 575 W, una temperatura de aire de ingreso de 35 °C y una temperatura máxima de diseño de 85 °C.

Primero se evaluaron diez perfiles extruidos comerciales de Boyd/Aavid mediante la correlación de Teertstra et al. Luego se implementó en MATLAB un modelo FVM acoplado sólido–aire para minimizar la masa de aluminio del perfil seleccionado, conservando su rango operativo dentro del dominio analizado.

![Arquitectura térmica propuesta](assets/thermal-architecture.jpeg)

## Resultados

A 6 m/s de velocidad media de canal, el **Boyd_83250** fue el único perfil que cumplió simultáneamente los criterios de aplicabilidad y el presupuesto térmico. El modelo global obtuvo una resistencia por módulo de 0,1416 K/W y una temperatura de GPU de 82,98 °C.

La comparación mediante FVM se realizó a **5,413 m/s**, velocidad mínima de funcionamiento de la geometría de catálogo. Los resultados se tomaron de las Tablas 5 y 6 del informe final.

| Parámetro | Catálogo | Óptimo |
|---|---:|---:|
| Masa por disipador | 452,9 g | **354,6 g** |
| Número de aletas | 40 | 40 |
| Espesor de base | 6,40 mm | **3,05 mm** |
| Altura de aleta | 25,81 mm | 25,60 mm |
| Ancho × longitud | 101,22 × 105 mm | 101,22 × 105 mm |
| Resistencia térmica por módulo | 0,14864 K/W | 0,14829 K/W |
| Temperatura de GPU | 85,00 °C | **84,90 °C** |
| Velocidad mínima de canal | 5,413 m/s | 5,391 m/s |
| Caudal por módulo | 19,07 CFM | 18,91 CFM |
| Pérdida de presión por fricción | 57,29 Pa | 57,35 Pa |

Se obtuvo un ahorro de masa del **21,71%**, equivalente a 196,6 g entre los dos módulos de aluminio. La reducción del espesor de base constituye la principal contribución al ahorro de material.

![Comparación de masa](assets/mass-comparison.png)

![Campo de temperaturas y perfiles axiales](assets/temperature-field.png)

![Distribución de flujo de calor convectivo](assets/convective-heat-flux.png)

## Metodología

1. Dimensionamiento térmico del conjunto: interfaz de metal líquido, cámara de vapor de cobre y dos disipadores de placas planas en paralelo.
2. Selección de perfiles comerciales: correlación global de Teertstra, eficiencia de aleta, reconstrucción axial equivalente del calentamiento del aire mediante ε–NTU y filtros de aplicabilidad.
3. Modelo numérico: conducción 2D del sólido acoplada a un balance energético 1D del aire por canal, resuelto mediante una matriz dispersa de conductancias térmicas.
4. Optimización de geometría: barrido de espesor de base y altura de aleta; cálculo del número mínimo de aletas admisible; selección por masa.
5. Verificación: comparación con el modelo global, solución analítica de aleta con aire fijo, convergencia de malla, cierre energético y análisis de sensibilidad.

La optimización mantiene el espesor y la separación entre aletas propios del perfil extruido, así como la longitud de corte nominal.

![Temperatura de GPU frente a velocidad de canal](assets/operating-range.png)

### Verificación numérica informada

- Diferencia de resistencia térmica del 1,06% entre el modelo global y el FVM de malla fina a 6 m/s para el perfil seleccionado.
- Error relativo respecto a la solución analítica de aleta de 0,01760% en la malla de búsqueda (720 volúmenes sólidos), 0,001956% en la malla fina (5.760) y 0,000869% en la refinada (12.720).
- Diferencia de aproximadamente 0,00123% entre las resistencias calculadas del óptimo con las mallas de búsqueda y fina.
- Error relativo de cierre energético del orden de 10⁻¹² para el candidato seleccionado.

Se trata de verificaciones numéricas y de consistencia entre modelos, no de una validación experimental.

## Ejecución

MATLAB R2025b recomendado. Los scripts emplean funciones integradas para tablas, álgebra lineal dispersa y gráficos; no se identificaron toolboxes adicionales en el código entregado.

Desde la carpeta raíz del repositorio:

```matlab
run('matlab/Eleccion_disipador_Teertstra.m')
run('matlab/Optimizacion_peso_FVM_version2.m')
```

El archivo `catalogo_boyd.csv` debe permanecer en la carpeta `matlab/` junto a ambos scripts. Los resultados de una nueva ejecución se guardan automáticamente en subcarpetas de `matlab/Resultados_Teertstra/` y `matlab/Resultados_FVM/`. El barrido exhaustivo y los análisis de sensibilidad pueden requerir bastante tiempo de cómputo.

Los códigos MATLAB entregados se conservaron sin modificar su contenido: solo se normalizaron los nombres de archivos. Ambos utilizan el objetivo de 85 °C. Algunos comentarios y etiquetas heredados aún hacen referencia a 90 °C; el informe distingue el objetivo de diseño (85 °C) del límite de referencia (90 °C).

Las tablas de referencia y las figuras incluidas en el repositorio provienen exclusivamente del informe final; no son nuevas corridas.

## Alcance y limitaciones

El proyecto supone régimen estacionario, propiedades constantes, canales confinados, reparto uniforme de potencia entre módulos y una cara inferior de base isoterma. El coeficiente convectivo equivalente utilizado en el FVM no representa un campo local resuelto por CFD. La pérdida de presión estimada solo considera fricción laminar desarrollada.

Con una holgura de 0,10 °C respecto del objetivo de diseño, se requiere verificar la distribución térmica real de la cámara de vapor, el contacto térmico, la integridad mecánica, las tolerancias de fabricación, las pérdidas completas y el punto de operación del ventilador antes de implementar la solución.

No se afirma desempeño experimental ni optimalidad fuera del espacio de diseño discreto y del dominio de validez estudiados.

## Referencias

- Teertstra, P., Yovanovich, M. M., Culham, J. R. y Lemczyk, T. *Analytical Forced Convection Modeling of Plate Fin Heat Sinks*. IEEE SEMI-THERM XV, 1999, pp. 34–41.
- Boyd/Aavid. [Aluminum Extrusion Selection Guide](https://www.mouser.com/datasheet/2/2/Boyd_Aluminum_Extrusion_Selection_Guide-2307514.pdf).
- NVIDIA. [Especificaciones de la GeForce RTX 5090](https://www.nvidia.com/en-us/geforce/graphics-cards/50-series/rtx-5090/).
- Holman, J. P. *Heat Transfer*, 10.ª ed., McGraw-Hill, 2010.

La bibliografía completa está en el informe.

## Autores

Trabajo práctico final grupal — Termofluidos II (30.48), Instituto Tecnológico de Buenos Aires (ITBA), diciembre de 2026.

- [Facundo Aguilera Van Cauwlaert](https://github.com/facuavc)
- Martín Alemañy
- María del Pilar Scigliano

Docentes: Ing. Patricio Hernán Pedreira y Dr. Roberto Eduardo Vieytes.

Se mantienen los créditos de todos los autores y de los materiales de terceros. No se asigna una licencia de código abierto hasta contar con el acuerdo de los autores.

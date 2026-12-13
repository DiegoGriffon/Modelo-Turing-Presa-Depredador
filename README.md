# Patrones espaciales de Turing en agroecosistemas (Reacción-Difusión-Presa–Depredador)

Simulación en **R** de la emergencia de patrones espaciales autoorganizados (patrones de Turing) en una interacción ecológica **presa–depredador** (fitófago – enemigo natural) sobre un medio espacialmente homogéneo (por ejemplo, un monocultivo), inspirada en la teoría de morfogénesis de Alan Turing (1952) y su aplicación a la agroecología por Vandermeer y Perfecto (2018).

---
## Marco teórico y video de referencia

La base teórica detrás de este modelo se expone en el video [**Clase 8. Víctima – Explotador en el espacio (3/3)**](https://www.youtube.com/watch?v=Fa4jNGg0PqI&list=PLRp3Wj6XDSmE&index=16).

En el video se aborda cómo la dinámica espacial y el movimiento diferencial entre organismos pueden generar patrones en el espacio, partiendo de experimentos clásicos de metacomunidades/parches y llegando a la reinterpretación agroecológica de los sistemas de reacción–difusión de Turing planteada por Vandermeer y Perfecto (donde una presa/fitófago de difusión más lenta interactúa con un depredador/enemigo natural de difusión más rápida, mediado por umbrales de densidad crítica.

## Fundamento ecológico y matemático

Aun en ausencia de heterogeneidad ambiental previa (suelo uniforme, recurso homogéneo), las interacciones tróficas locales acopladas a tasas de dispersión asimétricas pueden desestabilizar el equilibrio espacialmente uniforme y dar lugar a **parches o mosaicos espaciales**.

El sistema se formula mediante dos ecuaciones diferenciales parciales de reacción-difusión sobre una parcela bidimensional $\Omega \subset \mathbb{R}^2$ con condiciones de frontera de **Neumann homogéneas** (cero flujo hacia o desde el exterior):

$$\frac{\partial u}{\partial t} = D_1 \nabla^2 u + r u \left(1 - \frac{u}{K}\right) - \frac{a \, u^2}{u_0^2 + u^2} v$$

$$\frac{\partial v}{\partial t} = D_2 \nabla^2 v + e \frac{a \, u^2}{u_0^2 + u^2} v - m v$$

### Variables y parámetros principales

| Símbolo | Parámetro en el código | Significado ecológico |
| :--- | :--- | :--- |
| $u(x,y,t)$ | `densidad_presa` | Densidad local de la presa (fitófago / herbívoro). |
| $v(x,y,t)$ | `densidad_depredador` | Densidad local del depredador (enemigo natural). |
| $r$ | `tasa_crecimiento_presa` | Tasa intrínseca de crecimiento del fitófago. |
| $K$ | `capacidad_carga` | Capacidad de carga local del cultivo. |
| $a$ | `consumo_maximo` | Tasa máxima de ataque o consumo per cápita del depredador. |
| $u_0$ | `media_saturacion` | Semisaturación de la respuesta funcional sigmoidal (Holling tipo III). |
| $e$ | `eficiencia_conversion` | Eficiencia de conversión trófica de presas consumidas en depredadores. |
| $m$ | `mortalidad_depredador` | Tasa de mortalidad natural o pérdida local del depredador. |
| $D_1$ | `difusion_presa` | Coeficiente de difusión espacial de la presa (activador local, movimiento lento). |
| $D_2$ | `difusion_depredador` | Coeficiente de difusión espacial del depredador (inhibidor de mayor alcance, $D_2 > D_1$). |

---

## Estructura de la simulación

1. **Parametrización ($D_2 > D_1$):** el depredador se dispersa significativamente más rápido (`0.95`) que la presa (`0.03`), cumpliendo la asimetría difusiva necesaria para la formación de patrones espaciales.
2. **Discretización espacial y temporal:** grilla bidimensional de $80 \times 80$ celdas con operador laplaciano discreto de 4 vecinos, fronteras reflejantes (Neumann) e integración explícita de Euler ($\Delta t = 0.005$ durante $9000$ pasos).
3. **Condición inicial:** perturbación aleatoria alrededor del equilibrio interior positivo $(u^* \approx 1.64, v^* \approx 2.06)$.
4. **Visualización:** cálculo de la **anomalía espacial** para resaltar con contraste independiente los focos de concentración (valores positivos) y zonas de depresión o control (valores negativos) en ambas especies mediante `ggplot2`.

---

## Requisitos y ejecución

### Requisitos
* **R** ($\ge 4.0$)
* Paquete **`tidyverse`** (incluye `dplyr`, `tidyr` y `ggplot2`)

```r
install.packages("tidyverse")
```

### Ejecución
Clona este repositorio y ejecuta el script principal en R o RStudio:

```r
source("simulacion_patrones_turing.R")
```

---

## Interpretación del gráfico resultante

* **Anomalía espacial positiva (tonos cálidos / rojo):** celdas cuya densidad supera el promedio de toda la parcela para esa especie (focos o agregaciones locales).
* **Anomalía cercana a cero (tono neutro):** zonas próximas al promedio espacial del cultivo.
* **Anomalía negativa (tonos fríos / verde):** celdas por debajo del promedio de la parcela (zonas de menor presencia o contención).

---
![Patrones espaciales de Turing en un medio homogéneo](patrones_turing.png)

---
## Referencias

* **Turing, A. M. (1952).** The chemical basis of morphogenesis. *Philosophical Transactions of the Royal Society of London. Series B, Biological Sciences*, 237(641), 37–72. https://doi.org/10.1098/rstb.1952.0012
* **Vandermeer, J., & Perfecto, I. (2018).** *Ecological Complexity and Agroecology*. Routledge.

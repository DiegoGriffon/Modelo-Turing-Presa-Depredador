
# ==============================================================================
# MODELO DE REACCIÓN-DIFUSIÓN-PRESA–DEPREDADOR 
# ==============================================================================

library(tidyverse)


# ==============================================================================
# 1. PARÁMETROS ECOLÓGICOS Y DE MOVIMIENTO ESPACIAL (D2 > D1)
# ==============================================================================
# Se modela un sistema presa-depredador (fitófago - enemigo natural) en un
# campo de cultivo homogéneo (p. ej., un monocultivo) donde no hay variación
# ambiental previa: los patrones espaciales emergen por autoorganización.
#
# Condiciones:
# - La presa (fitófago) tiene difusión lenta (D1): se mueve poco o permanece
#   ligada a la planta hospedera o foco local, actuando como "activador" local.
# - El depredador tiene difusión más rápida (D2 > D1): patrulla o se desplaza
#   a mayor distancia, actuando como "inhibidor" espacial de alcance amplio.

parametros <- list(
  # Tasa intrínseca de crecimiento (r): qué tan rápido aumenta la población del
  # fitófago en condiciones favorables y sin limitación por depredación ni espacio.
  tasa_crecimiento_presa = 2.20,
  
  # Capacidad de carga local (K): límite máximo de densidad que el cultivo o el
  # recurso vegetal puede sostener localmente antes de que operen densodependencias
  # intraespecíficas (competencia por espacio o alimento vegetal).
  capacidad_carga        = 5.00,
  
  # Tasa máxima de ataque o consumo (a) del depredador: techo asintótico de presas
  # consumidas por depredador y por unidad de tiempo cuando la presa es muy abundante
  # (limitación por tiempo de manipulación o saciedad).
  consumo_maximo         = 2.60,
  
  # Semisaturación (u0): densidad de presas a la que la respuesta funcional
  # alcanza la mitad de su valor máximo. En una respuesta Holling tipo III (u^2),
  # valores moderados reflejan refugio o baja eficiencia de captura a bajas
  # densidades de fitófagos, permitiendo que se formen focos locales antes de ser
  # frenados.
  media_saturacion       = 1.80,
  
  # Eficiencia de conversión (e): fracción de la biomasa o energía de las presas
  # consumidas que el depredador convierte en nuevos depredadores (reproducción
  # numérica).
  eficiencia_conversion  = 0.85,
  
  # Mortalidad natural del depredador (m): tasa per cápita de pérdidas del
  # depredador por muerte natural o emigración local en ausencia de alimento.
  # Junto con 'e' y 'a', define la densidad crítica de presas necesaria para
  # sostener o atraer al depredador.
  mortalidad_depredador  = 1.00,
  
  # Difusión de la presa (D1): movilidad espacial baja del fitófago. Al quedar
  # relativamente localizado, permite que crezcan focos o parches de presa.
  difusion_presa         = 0.03,
  
  # Difusión del depredador (D2): movilidad espacial alta del depredador. Al
  # dispersarse más rápido que la presa, puede suprimir presas en las zonas
  # circundantes a un foco, moldeando la separación entre parches.
  difusion_depredador    = 0.95
)

# ==============================================================================
# 2. CONFIGURACIÓN DEL ESCENARIO ESPACIAL (PARCELA) Y TIEMPO DE SIMULACIÓN
# ==============================================================================
# Se representa la parcela agrícola como una grilla bidimensional de celdas
# adyacentes (80 x 80). Cada celda es una subunidad local del cultivo.
filas       <- 80
columnas    <- 80
paso_x      <- 1.0     # Escala espacial en el eje X entre celdas vecinas
paso_y      <- 1.0     # Escala espacial en el eje Y entre celdas vecinas
paso_tiempo <- 0.005   # Paso temporal pequeño para integrar con estabilidad numérica
num_pasos   <- 9000    # Duración total en pasos: t_total = 9000 * 0.005 = 45 unidades

set.seed(123)
# Condiciones iniciales: partimos cerca del equilibrio interior (u* ~ 1.64,
# v* ~ 2.06) con pequeñas variaciones aleatorias espaciales. En ecología esto
# equivale a un cultivo inicialmente uniforme con ligeras irregularidades en
# la distribución inicial de fitófagos y enemigos naturales.
densidad_presa      <- matrix(1.64 + rnorm(filas * columnas, mean = 0, sd = 0.20),
                              nrow = filas, ncol = columnas)
densidad_depredador <- matrix(2.06 + rnorm(filas * columnas, mean = 0, sd = 0.20),
                              nrow = filas, ncol = columnas)

# Las densidades poblacionales no pueden ser negativas en la realidad biológica.
densidad_presa      <- pmax(densidad_presa, 0.01)
densidad_depredador <- pmax(densidad_depredador, 0.01)

# Función del laplaciano 2D con condiciones de frontera de Neumann (cero flujo):
# Supone una parcela cerrada sin intercambio neto de individuos hacia o desde
# el exterior (los bordes reflejan o repiten el valor de la celda límite).
# El laplaciano mide la diferencia entre el entorno inmediato y la celda actual:
# si una celda tiene menos individuos que sus vecinos, la difusión aporta un flujo
# neto positivo hacia ella.
calcular_laplaciano_2d <- function(matriz, dx, dy) {
  num_filas    <- nrow(matriz)
  num_columnas <- ncol(matriz)
  
  arriba    <- rbind(matriz[1, , drop = FALSE], matriz[-num_filas, , drop = FALSE])
  abajo     <- rbind(matriz[-1, , drop = FALSE], matriz[num_filas, , drop = FALSE])
  izquierda <- cbind(matriz[, 1, drop = FALSE], matriz[, -num_columnas, drop = FALSE])
  derecha   <- cbind(matriz[, -1, drop = FALSE], matriz[, num_columnas, drop = FALSE])
  
  (arriba + abajo - 2 * matriz) / (dx^2) + (izquierda + derecha - 2 * matriz) / (dy^2)
}

# ==============================================================================
# 3. DINÁMICA ESPACIO-TEMPORAL (REACCIÓN + DIFUSIÓN)
# ==============================================================================
for (paso in seq_len(num_pasos)) {
  # Calcular el gradiente o curvatura espacial de cada población en el cultivo
  laplaciano_presa      <- calcular_laplaciano_2d(densidad_presa, paso_x, paso_y)
  laplaciano_depredador <- calcular_laplaciano_2d(densidad_depredador, paso_x, paso_y)
  
  # Respuesta funcional sigmoidal (Holling tipo III):
  # (a * u^2) / (u0^2 + u^2). A densidades bajas de presa el ataque es moderado;
  # al superar el umbral intermedio crece rápido y luego satura.
  respuesta_funcional <- (parametros$consumo_maximo * densidad_presa^2) /
    (parametros$media_saturacion^2 + densidad_presa^2)
  
  # Tasa de cambio local de la presa (du/dt):
  # [difusión lenta de la presa] + [crecimiento logístico en el cultivo]
  # - [consumo total por los depredadores presentes en la celda]
  cambio_presa <- parametros$difusion_presa * laplaciano_presa +
    parametros$tasa_crecimiento_presa * densidad_presa *
    (1 - densidad_presa / parametros$capacidad_carga) -
    respuesta_funcional * densidad_depredador
  
  # Tasa de cambio local del depredador (dv/dt):
  # [difusión rápida del depredador] + [crecimiento numérico por consumo de presa]
  # - [mortalidad natural del depredador]
  cambio_depredador <- parametros$difusion_depredador * laplaciano_depredador +
    parametros$eficiencia_conversion * respuesta_funcional * densidad_depredador -
    parametros$mortalidad_depredador * densidad_depredador
  
  # Actualizar densidades en cada celda y truncar en cero para mantener
  # consistencia biológica (densidades >= 0)
  densidad_presa      <- pmax(densidad_presa + paso_tiempo * cambio_presa, 0)
  densidad_depredador <- pmax(densidad_depredador + paso_tiempo * cambio_depredador, 0)
}

# ==============================================================================
# 4. ORGANIZACIÓN DE DATOS Y ANOMALÍA ESPACIAL POR POBLACIÓN
# ==============================================================================
# Se convierten las matrices espaciales en una tabla ordenada para visualizar
# ambas poblaciones lado a lado.
datos_simulacion <- expand_grid(
  coordenada_x = seq_len(columnas),
  coordenada_y = seq_len(filas)
) %>%
  mutate(
    presa      = as.vector(densidad_presa),
    depredador = as.vector(densidad_depredador)
  ) %>%
  pivot_longer(
    cols      = c(presa, depredador),
    names_to  = "poblacion",
    values_to = "densidad"
  ) %>%
  mutate(
    poblacion = recode(
      poblacion,
      "presa"      = "Presa (fitófago)",
      "depredador" = "Depredador"
    )
  )

# La anomalía espacial es la desviación de la densidad local de una población 
# respecto al promedio espacial de esa misma especie en toda la parcela al 
# final de la simulación

# Se calcula la anomalía espacial (densidad local menos el promedio de toda la
# parcela para cada especie). Esto permite ver con claridad dónde se concentran
# focos por encima del promedio (valores positivos) y dónde hay depresiones o
# refugios/zonas controladas por debajo del promedio (valores negativos), sin que
# una escala distinta oculte la estructura espacial de alguna de las dos especies.

#En las gráficas que luego se muestran: 

# Valores positivos (tonos cálidos, p. ej., rojo): indican celdas con mayor 
# densidad que el promedio de la parcela; ecológicamente corresponden a focos 
# o parches de concentración (agregaciones locales de fitófagos o zonas donde 
# el depredador se acumula).

# Valores cercanos a cero (tono neutro, p. ej., blanco): indican densidades próximas al promedio
# espacial de esa población en el cultivo.

# Valores negativos (tonos fríos, p. ej., verde): indican celdas por debajo del 
# promedio espacial, asociadas a zonas de menor presencia, contención o 
# depresión local frente al resto de la parcela.

datos_patrones <- datos_simulacion %>%
  group_by(poblacion) %>%
  mutate(
    media_espacial    = mean(densidad),
    anomalia_espacial = densidad - media_espacial
  ) %>%
  ungroup()

# ==============================================================================
# 5. VISUALIZACIÓN DEL MOSAICO ESPACIAL EMERGENTE
# ==============================================================================
# Se usa geom_tile() en lugar de coord_equal() + scales = "free" para permitir
# escalas de anomalía independientes por especie sin errores de relación de aspecto.
grafico_patrones_libre <- ggplot(
  datos_patrones,
  aes(x = coordenada_x, y = coordenada_y, fill = anomalia_espacial)
) +
  geom_tile(width = 1, height = 1) +
  facet_wrap(~ poblacion, scales = "free") +
  scale_fill_gradient2(
    low      = "#556B2F",
    mid      = "#ffffbf",
    high     = "#CD5B45",
    midpoint = 0
  ) +
  labs(
    title    = "Patrones espaciales de Turing en un medio homogéneo",
    subtitle = "Mosaico espacial de fitófagos y depredadores por difusión asimétrica (D2 > D1)",
    x        = "Posición espacial X en la parcela",
    y        = "Posición espacial Y en la parcela",
    fill     = "Densidad\n(anomalía\nespacial"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid       = element_blank(),
    strip.text       = element_text(face = "bold"),
    plot.background  = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  )

print(grafico_patrones_libre)

# Referencias:

# Turing, A. M. (1952). The chemical basis of morphogenesis. 
# Philosophical Transactions of the Royal Society of London B, 237(641), 37–72.

# Vandermeer, J., & Perfecto, I. (2018). Ecological Complexity and Agroecology. Routledge.

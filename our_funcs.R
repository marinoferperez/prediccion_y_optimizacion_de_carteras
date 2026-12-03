# Nuestras propias funciones. 

#' Predice con la media y la covarianza históricas del entrenamiento.
#' @param X_train Tabla o matriz con las cinco columnas nombradas X1 a X5.
#' @param X_test_past Observaciones anteriores del bloque de prueba; esta plantilla no las usa.
#' @return Lista con mu_hat (cinco medias) y Sigma_hat (matriz 5 × 5).
getPred <- function(X_train, X_test_past = NULL) {
  activos <- paste0("X", 1:5)
  train <- as.matrix(X_train[, activos, drop = FALSE])
  list(mu_hat = colMeans(train), Sigma_hat = stats::cov(train))
}

#' Plantilla del optimizador de MV. Sustituid los pesos iguales por vuestra solución. El objetivo del inciso usa gamma = 30.
#' @param mu Vector de cinco medias previstas.
#' @param Sigma Matriz de covarianzas prevista de 5 × 5.
#' @return Vector de cinco pesos iguales, en el orden de mu.
getAlphaMV <- function(mu, Sigma) {
  
  # Matriz de restricciones
  constraints <- matrix(
    c(
      # Restricción 1: w1 + w2 + w3 + w4 + w5 = 1
      1, 1, 1, 1, 1,
      # Restricción 2-6: wi >= 0
      1, 0, 0, 0, 0,
      0, 1, 0, 0, 0,
      0, 0, 1, 0, 0,
      0, 0, 0, 1, 0,
      0, 0, 0, 0, 1
    ), nrow = 6, byrow = TRUE
  )
  
  # Direcciones de las restricciones
  directions <- c("=", ">=", ">=", ">=", ">=", ">=")
  
  # Valores del lado derecho de las restricciones
  rhs <- c(1, 0, 0, 0, 0, 0)
  
  # Resolver el problema llamando al optimizador
  solution <- NlcOptim::solnl(
    X = rep(0.2, 5), #Solución inicial(todos 0.2)
    objfun = function(w) -Umv(w, mu, Sigma), #Menos funcion para minimizar
    A = -constraints[-1, , drop = FALSE], 
    B = -rhs[-1], # Desigualdades: convertir w >= 0 en -w <= 0
    Aeq = constraints[1, , drop = FALSE],
    Beq = rhs[1]  # Igualdad: suma de los pesos = 1
  )
  
  w <- as.numeric(solution$par)
  return(w)
}


#' Plantilla del optimizador de Log. Sustituid los pesos iguales por vuestra solución. El objetivo del inciso usa gamma = 30.
#' @param mu Vector de cinco medias previstas.
#' @param Sigma Matriz de covarianzas prevista de 5 × 5.
#' @return Vector de cinco pesos iguales, en el orden de mu.
getAlphaLog <- function(mu, Sigma) {
  rep(1 / length(mu), length(mu))
}

# Inciso 3: ejemplo de utilidad elegida por el equipo.

#' Ejemplo de objetivo para el inciso 3: media-varianza con gamma = 10,
#' fijado dentro de la función.
#' @param w Vector de cinco pesos.
#' @param mu Vector de cinco medias previstas.
#' @param Sigma Matriz de covarianzas prevista de 5 × 5.
#' @return Valor escalar de utilidad, mayor para una cartera preferida según el criterio.
utilidadU <- function(w, mu, Sigma) {
  gamma <- 10
  sum(w * mu) - gamma * drop(crossprod(w, Sigma %*% w)) / 2
}


#' Plantilla del optimizador de rentabilidad. Sustituid los pesos iguales por vuestra solución. Debe usar utilidadU.
#' @param mu Vector de cinco medias previstas.
#' @param Sigma Matriz de covarianzas prevista de 5 × 5.
#' @return Vector de cinco pesos iguales, en el orden de mu.
getAlphaU <- function(mu, Sigma) {
  # Plantilla: el equipo debe reemplazar los pesos iguales por su optimizador.
  rep(1 / length(mu), length(mu))
}
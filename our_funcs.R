# Nuestras propias funciones. 

#' Predice con la media y la covarianza históricas del entrenamiento.
#' @param X_train Tabla o matriz con las cinco columnas nombradas X1 a X5.
#' @param X_test_past Observaciones anteriores del bloque de prueba; esta plantilla no las usa.
#' @return Lista con mu_hat (cinco medias) y Sigma_hat (matriz 5 × 5).

# Función getpred, llamamos a el método que queramos probar
getPred <- function(X_train, X_test_past = NULL) {
  
  getPredARIMA(
    X_train,
    X_test_past,
    metodo_cov = "residuos"
  )
}


# Predicción con un ARIMA(2,0,0) por activo
getPredARIMA <- function(X_train,
                         X_test_past = NULL,
                         metodo_cov = "residuos") {
  
  activos <- paste0("X", 1:5)
  
  # 1. Datos de entrenamiento
  X <- as.matrix(X_train[, activos, drop = FALSE])
  
  # 2. Añadimos los días de prueba que ya conocemos
  if (!is.null(X_test_past) && nrow(X_test_past) > 0) {
    
    nuevos <- as.matrix(
      X_test_past[, activos, drop = FALSE]
    )
    
    X <- rbind(X, nuevos)
  }
  
  # 3. Preparamos las predicciones y los residuos
  mu_hat <- numeric(5)
  
  residuos <- matrix(
    NA_real_,
    nrow = nrow(X),
    ncol = 5
  )
  
  colnames(residuos) <- activos
  
  # 4. Ajustamos un ARIMA a cada activo
  for (i in 1:5) {
    
    modelo <- stats::arima(
      X[, i],
      order = c(2, 0, 0), #usamos order 2, que va mejor que 1
      include.mean = TRUE,
      method = "ML"
    )
    
    # Media prevista para el siguiente día
    mu_hat[i] <- as.numeric(
      predict(modelo, n.ahead = 1)$pred[1]
    )
    
    # Residuos históricos del modelo
    residuos[, i] <- as.numeric(
      residuals(modelo)
    )
  }
  
  names(mu_hat) <- activos
  
  # 5. Estimación de la matriz de covarianzas
  if (metodo_cov == "residuos") {
    
    Sigma_hat <- stats::cov(residuos)
    
  } else if (metodo_cov == "rendimientos") {
    
    Sigma_hat <- stats::cov(X)
    
  } else {
    
    stop("metodo_cov debe ser 'residuos' o 'rendimientos'")
  }
  
  # 6. Devolvemos las predicciones
  return(list(
    mu_hat = mu_hat,
    Sigma_hat = Sigma_hat
  ))
}

#' Optimiza la utilidad media-varianza con gamma = 30.
#' @param mu Vector de cinco medias previstas.
#' @param Sigma Matriz de covarianzas prevista de 5 × 5.
#' @return Vector de cinco pesos no negativos que suman uno, en el orden de mu.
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
  #directions <- c("=", ">=", ">=", ">=", ">=", ">=")
  # Valores del lado derecho de las restricciones
  rhs <- c(1, 0, 0, 0, 0, 0)
  
  # Resolver el problema llamando al optimizador
  solution <- NlcOptim::solnl(
    X = getAlphaEqual(mu, Sigma), #Solución inicial(todos 0.2)
    objfun = function(w) -Umv(w, mu, Sigma), #Menos funcion para minimizar
    A = -constraints[-1, , drop = FALSE], 
    B = -rhs[-1], # Desigualdades: convertir w >= 0 en -w <= 0
    Aeq = constraints[1, , drop = FALSE],
    Beq = rhs[1]  # Igualdad: suma de los pesos = 1
  )
  
  w <- as.numeric(solution$par)
  return(w)
}


#' Optimiza la utilidad logarítmica penalizada con gamma = 30.
#' @param mu Vector de cinco medias previstas.
#' @param Sigma Matriz de covarianzas prevista de 5 × 5.
#' @return Vector de cinco pesos no negativos que suman uno, en el orden de mu.
getAlphaLog <- function(mu, Sigma) {
  # Matriz de restricciones
  constraints <- matrix(
    c(
      # Restricción 1: w1 + w2 + w3 + w4 + w5 = 1
      1, 1, 1, 1, 1,
      # Restricciones 2-6: wi >= 0
      1, 0, 0, 0, 0,
      0, 1, 0, 0, 0,
      0, 0, 1, 0, 0,
      0, 0, 0, 1, 0,
      0, 0, 0, 0, 1
    ),
    nrow = 6,byrow = TRUE
  )
  
  rhs <- c(1, 0, 0, 0, 0, 0)
  
  solution <- NlcOptim::solnl(
    X = getAlphaEqual(mu, Sigma),
    objfun = function(w) -Ulog(w, mu, Sigma),
    A = -constraints[-1, , drop = FALSE],
    B = -rhs[-1],
    Aeq = constraints[1, , drop = FALSE],
    Beq = rhs[1]
  )
  
  w <- as.numeric(solution$par)
  return(w)
}

# Inciso 3: ejemplo de utilidad elegida por el equipo.

#' Combina crecimiento logarítmico aproximado, riesgo y diversificación.
#' @param w Vector de cinco pesos.
#' @param mu Vector de cinco medias previstas.
#' @param Sigma Matriz de covarianzas prevista de 5 × 5.
#' @return Valor escalar de utilidad que se busca maximizar.
utilidadU_1<- function(w, mu, Sigma) {
  # Parámetros del criterio
  eta <- 1.5
  lambda <- 0.001
  
  # Rendimiento esperado y varianza de la cartera
  m <- sum(w * mu)
  v <- as.numeric(t(w) %*% Sigma %*% w)
  # Aproximación del crecimiento logarítmico
  crecimiento <- m - (m^2 + v) / 2
  # Penalización adicional del riesgo
  riesgo <- eta * v / 2
  # Penalización por alejarse del reparto uniforme
  concentracion <- lambda * sum((w - 1 / length(w))^2)
  
  return(crecimiento - riesgo - concentracion)
}


#' Combina crecimiento aproximado, riesgo y penalización de pesos extremos.
#' @param w Vector de cinco pesos.
#' @param mu Vector de cinco medias previstas.
#' @param Sigma Matriz de covarianzas prevista de 5 × 5.
#' @return Utilidad que se busca maximizar.
utilidadU_2 <- function(w, mu, Sigma) {
  eta <- 3
  lambda <- 0.001
  
  m <- sum(w * mu)
  v <- as.numeric(t(w) %*% Sigma %*% w)
  
  crecimiento <- m - (m^2 + v) / 2
  riesgo <- eta * v / 2
  concentracion <- lambda * sum(w^4)
  
  return(crecimiento - riesgo - concentracion)
}

#' Plantilla del optimizador de rentabilidad. Sustituid los pesos iguales por vuestra solución. Debe usar utilidadU.
#' @param mu Vector de cinco medias previstas.
#' @param Sigma Matriz de covarianzas prevista de 5 × 5.
#' @return Vector de cinco pesos iguales, en el orden de mu.
getAlphaU <- function(mu, Sigma) {
    # Matriz de restricciones
    constraints <- matrix(
      c(
        # Restricción 1: w1 + w2 + w3 + w4 + w5 = 1
        1, 1, 1, 1, 1,
        # Restricciones 2-6: wi >= 0
        1, 0, 0, 0, 0,
        0, 1, 0, 0, 0,
        0, 0, 1, 0, 0,
        0, 0, 0, 1, 0,
        0, 0, 0, 0, 1
      ),
      nrow = 6,byrow = TRUE
    )
    
    rhs <- c(1, 0, 0, 0, 0, 0)
    
    solution <- NlcOptim::solnl(
      X = getAlphaEqual(mu, Sigma),
      objfun = function(w) -utilidadU_1(w, mu, Sigma),
      A = -constraints[-1, , drop = FALSE],
      B = -rhs[-1],
      Aeq = constraints[1, , drop = FALSE],
      Beq = rhs[1]
    )
    
    w <- as.numeric(solution$par)
    return(w)
}
  
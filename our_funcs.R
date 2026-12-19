# Nuestras propias funciones. 

#' Predice con la media y la covarianza históricas del entrenamiento.
#' @param X_train Tabla o matriz con las cinco columnas nombradas X1 a X5.
#' @param X_test_past Observaciones anteriores del bloque de prueba; esta plantilla no las usa.
#' @return Lista con mu_hat (cinco medias) y Sigma_hat (matriz 5 × 5).

# Función getpred, llamamos a el método que queramos probar
getPred <- function(X_train, X_test_past = NULL) {
  # antes de mis modificaciones MARINO 14-12-26, los parametros eran
  # rendimientos, activos_vol = 4, lambda = 0-97
  
  getPredARIMA(
    X_train,
    X_test_past,
    metodo_cov  = "residuos",
    lambda      = 0.99,
    orden       = c(1, 1, 3, 1, 1),
    activos_vol = 3
  )
}

ajustar_ar_seguro <- function(x, p) {
  p <- as.integer(p)
  info <- list(metodo = sprintf("ML_AR%d", p), fallback = FALSE, conv_code = 0L)
  
  fit <- tryCatch(
    suppressWarnings(
      stats::arima(x, order = c(p, 0L, 0L), include.mean = TRUE, method = "ML")
    ),
    error = function(e) NULL
  )
  if (!is.null(fit)) {
    info$conv_code <- if (!is.null(fit$code)) as.integer(fit$code) else 0L
    return(list(fit = fit, info = info))
  }
  
  # 1er reintento: mismo orden AR(p) por CSS-ML
  info$fallback <- TRUE
  info$metodo   <- sprintf("CSSML_AR%d", p)
  fit <- tryCatch(
    suppressWarnings(
      stats::arima(x, order = c(p, 0L, 0L), include.mean = TRUE, method = "CSS-ML")
    ),
    error = function(e) NULL
  )
  if (!is.null(fit)) {
    info$conv_code <- if (!is.null(fit$code)) as.integer(fit$code) else 0L
    return(list(fit = fit, info = info))
  }
  
  # 2o reintento: bajar solo 1 orden si p > 1 (nunca saltar directo a AR(1))
  if (p > 1L) {
    info$metodo <- sprintf("CSSML_AR%d", p - 1L)
    fit <- tryCatch(
      suppressWarnings(
        stats::arima(x, order = c(p - 1L, 0L, 0L), include.mean = TRUE, method = "CSS-ML")
      ),
      error = function(e) NULL
    )
    if (!is.null(fit)) {
      info$conv_code <- if (!is.null(fit$code)) as.integer(fit$code) else 0L
      return(list(fit = fit, info = info))
    }
  }
  
  info$conv_code <- -1L
  info$metodo    <- "MEDIA_HIST"
  list(fit = NULL, info = info)
}

getPredARIMA <- function(X_train,
                         X_test_past = NULL,
                         orden = c(1, 1, 2, 1, 1),
                         metodo_cov = "residuos",   # "residuos" | "rendimientos"
                         lambda = 0.97,             # NULL = sin EWMA
                         activos_vol = 4) {
  
  activos <- paste0("X", 1:5)
  orden <- as.integer(orden)
  stopifnot(length(orden) == 5L, all(orden >= 0L))
  
  # 1-2. Datos de entrenamiento + días de prueba ya conocidos
  X <- as.matrix(X_train[, activos, drop = FALSE])
  if (!is.null(X_test_past) && nrow(X_test_past) > 0L) {
    X <- rbind(X, as.matrix(X_test_past[, activos, drop = FALSE]))
  }
  
  # 3-4. AR por activo: media prevista, residuos y trazabilidad de fallbacks
  mu_hat     <- numeric(5L)
  residuos   <- matrix(NA_real_, nrow(X), 5L, dimnames = list(NULL, activos))
  fallbacks  <- logical(5L)
  conv_codes <- integer(5L)
  metodos    <- character(5L)
  
  for (i in seq_len(5L)) {
    serie_i <- as.numeric(X[, i])
    res_fit <- ajustar_ar_seguro(serie_i, orden[i])
    
    fallbacks[i]  <- isTRUE(res_fit$info$fallback)
    conv_codes[i] <- res_fit$info$conv_code
    metodos[i]    <- res_fit$info$metodo
    
    if (!is.null(res_fit$fit)) {
      mu_hat[i] <- as.numeric(stats::predict(res_fit$fit, n.ahead = 1)$pred[1])
      r_i <- as.numeric(stats::residuals(res_fit$fit))
      r_i[!is.finite(r_i)] <- NA_real_
      residuos[, i] <- r_i
    } else {
      mu_hat[i] <- mean(serie_i, na.rm = TRUE)
      residuos[, i] <- serie_i - mu_hat[i]
    }
  }
  names(mu_hat) <- activos
  
  # 5. Serie de la que salen varianzas, correlaciones y (si se usa) el EWMA
  serie <- switch(
    metodo_cov,
    residuos     = residuos,
    rendimientos = sweep(X, 2L, colMeans(X, na.rm = TRUE), FUN = "-"),
    stop("metodo_cov debe ser 'residuos' o 'rendimientos'")
  )
  
  # 6. Desviaciones típicas: constantes; EWMA en los activos elegidos
  sd_hat <- apply(serie, 2L, stats::sd, na.rm = TRUE)
  sd_hat[!is.finite(sd_hat) | sd_hat <= 0] <- 1e-8
  
  if (!is.null(lambda) && length(activos_vol) > 0L) {
    idx_vol <- if (is.character(activos_vol)) match(activos_vol, activos) else as.integer(activos_vol)
    idx_vol <- idx_vol[!is.na(idx_vol) & idx_vol >= 1L & idx_vol <= 5L]
    
    for (i in idx_vol) {
      e2 <- as.numeric(serie[, i])^2
      e2 <- e2[is.finite(e2)]
      if (length(e2) > 0L) {
        s2 <- mean(e2)
        for (t in seq_along(e2)) {
          s2 <- lambda * s2 + (1 - lambda) * e2[t]
        }
        sd_hat[i] <- sqrt(max(s2, 1e-16))
      }
    }
  }
  
  # 7. Covarianza: correlación robusta + desviaciones previstas + simetría exacta
  R <- stats::cor(serie, use = "pairwise.complete.obs")
  R[!is.finite(R)] <- 0
  diag(R) <- 1
  
  D <- diag(sd_hat, nrow = 5L, ncol = 5L)
  Sigma_hat <- D %*% R %*% D
  Sigma_hat <- (Sigma_hat + t(Sigma_hat)) / 2
  dimnames(Sigma_hat) <- list(activos, activos)
  
  out <- list(mu_hat = mu_hat, Sigma_hat = Sigma_hat)
  attr(out, "diag") <- list(
    fallbacks  = stats::setNames(fallbacks, activos),
    conv_codes = stats::setNames(conv_codes, activos),
    metodos    = stats::setNames(metodos, activos)
  )
  out
}


# Predicción con un ARIMA(2,0,0) por activo
getPredARIMA_old <- function(X_train,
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

#' Calcula la utilidad de la cartera con una penalización adaptativa del riesgo.
#' @param w Vector de cinco pesos.
#' @param mu Vector de cinco rendimientos medios previstos.
#' @param Sigma Matriz de covarianzas prevista de 5 × 5.
#' @return Utilidad a maximizar. Devuelve -Inf si el rendimiento previsto
#'   de la cartera es del -100 % o inferior.
utilidadU <- function(w, mu, Sigma) {
  gamma_min <- 2
  gamma_max <- 30
  q0 <- 0.50
  
  # La media de las dos mejores señales determina la aversión al riesgo.
  volatilidades <- sqrt(pmax(diag(Sigma), 1e-12))
  senales <- pmax(mu, 0) / volatilidades
  q <- mean(head(sort(senales, decreasing = TRUE), 2))
  gamma <- gamma_min + (gamma_max - gamma_min) / (1 + (q / q0)^2)
  
  # Crecimiento: rendimiento medio previsto de la cartera.
  crecimiento <- sum(w * mu)
  if (crecimiento <= -1) return(-Inf)
  
  varianza <- max(0, as.numeric(crossprod(w, Sigma %*% w)))
  desviacion <- sqrt(varianza)
  
  # Segundo momento de las pérdidas respecto a cero, bajo normalidad.
  if (desviacion > 0) {
    z <- crecimiento / desviacion
    semivarianza <- max(
      0,
      (varianza + crecimiento^2) * pnorm(-z) -
        crecimiento * desviacion * dnorm(z)
    )
  } else {
    semivarianza <- max(-crecimiento, 0)^2
  }
  
  # Riesgo: mitad de la varianza más una penalización por pérdidas previstas.
  riesgo <- varianza / 2 + (gamma - 1) * semivarianza
  
  crecimiento - riesgo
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
      objfun = function(w) -utilidadU(w, mu, Sigma),
      A = -constraints[-1, , drop = FALSE],
      B = -rhs[-1],
      Aeq = constraints[1, , drop = FALSE],
      Beq = rhs[1]
    )
    
    w <- as.numeric(solution$par)
    return(w)
}
  
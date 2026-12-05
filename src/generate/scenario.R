# =============================================================================
# scenario.R
#
# Reproduction des scénarios déterministes du script initial.
#
# Prérequis :
#   - generateGrid2D()
#   - generateSmoothFunction1D()
#   - generateLowRankSignal()
#   - balanceComponents()
#
# Si les fonctions sont dans un package en développement, exécuter au préalable
# devtools::load_all() depuis la racine du package.
# =============================================================================


# -----------------------------------------------------------------------------
# 1. Grille et axes
# -----------------------------------------------------------------------------

# Comme dans le script initial, les deux axes sont définis entre 0 et 1.
# La grille conserve des indices entiers (year_index et day) ; x et y
# représentent ici les coordonnées utilisées pour définir les fonctions.

n <- 100L

x <- seq(0, 1, length.out = n)  # axe saisonnier (jour)
y <- seq(0, 1, length.out = n)  # axe temporel (année)

grid <- generateGrid2D(
  n_years = n,
  n_days = n
)


# -----------------------------------------------------------------------------
# 2. Petits raccourcis utilisant generateSmoothFunction1D()
# -----------------------------------------------------------------------------

# Cosinus de Fourier :
# amplitude * cos(2*pi*frequency*x + phase) + intercept
fourier <- function(z, frequency = 1, phase = 0, intercept = 0) {
  generateSmoothFunction1D(
    x = z,
    family = "fourier",
    parameters = list(
      intercept = intercept,
      amplitude = 1,
      frequency = frequency,
      phase = phase,
      period = 1
    )
  )$values
}

# Polynôme : coefficients rangés par degré croissant.
# Par exemple c(a0, a1, a2) correspond à a0 + a1*x + a2*x^2.
polynomial <- function(z, coefficients) {
  generateSmoothFunction1D(
    x = z,
    family = "polynomial",
    parameters = list(coefficients = coefficients)
  )$values
}


# -----------------------------------------------------------------------------
# 3. Fonction d'assemblage des signaux
# -----------------------------------------------------------------------------

# Cette fonction utilise generateLowRankSignal() dès qu'il existe au moins
# une interaction. Le cas sans interaction (signal de référence seul) est
# construit directement, car certaines versions de generateLowRankSignal()
# n'acceptent pas encore deux listes de facteurs vides.

make_signal <- function(baseline, G = list(), H = list()) {

  if (length(G) != length(H)) {
    stop("G et H doivent contenir le même nombre de facteurs.")
  }

  if (length(baseline) != n) {
    stop("La baseline doit contenir une valeur par jour.")
  }

  if (length(G) == 0L) {
    signal_matrix <- matrix(
      rep(baseline, times = n),
      nrow = n,
      ncol = n,
      byrow = TRUE
    )

    data <- grid
    data$signal <- as.vector(t(signal_matrix))

    return(list(
      signal = signal_matrix,
      components = list(),
      data = data
    ))
  }

  # Les noms permettent de retrouver facilement les interactions.
  if (is.null(names(G))) {
    names(G) <- paste0("C", seq_along(G))
  }

  result <- generateLowRankSignal(
    grid = grid,
    baseline = baseline,
    temporal_factors = G,
    seasonal_factors = H
  )

  names(result$components) <- names(G)
  result
}


# -----------------------------------------------------------------------------
# 4. Fonctions élémentaires : reprise des fonctions initiales
# -----------------------------------------------------------------------------

# Fonction de référence : cos(2*pi*x)
f <- fourier(x)

# Tendance annuelle polynomiale :
# 3*y^4 - 2.25*y^3 + 0.515625*y^2 + 0.26484375*y - 0.3460841
g <- polynomial(
  y,
  coefficients = c(
    -0.3460841,
    0.26484375,
    0.515625,
    -2.25,
    3
  )
)

# Carré de la tendance annuelle
g_sq <- g^2

# Deuxième tendance annuelle :
# sin(10*pi*y) * ((y - 0.5)^2 + 0.2)
g2 <- fourier(y, frequency = 5, phase = -pi / 2) *
  polynomial(y, coefficients = c(0.45, -1, 1))

# Fonctions saisonnières
h0 <- fourier(x, phase = -pi / 2)  # sin(2*pi*x)
h <- h0 + 1
h2 <- (h0 + 0.5)^2 - 0.745


# -----------------------------------------------------------------------------
# 5. Gradation 1 : référence et modèle additif
# -----------------------------------------------------------------------------

# M0 : cycle saisonnier seul, f(d)
Sref <- make_signal(baseline = f)

# Tendance annuelle seule, g(y)
Sann <- make_signal(
  baseline = rep(0, n),
  G = list(g = g),
  H = list(constant = rep(1, n))
)

# Modèle additif : f(d) + g(y)
Sadd <- make_signal(
  baseline = f,
  G = list(g = g),
  H = list(constant = rep(1, n))
)


# -----------------------------------------------------------------------------
# 6. Gradation 2 : interactions multiplicatives de rang 1
# -----------------------------------------------------------------------------

# Cas sans tendance annuelle additive distincte :
# f(d) + 2.5 * g(y) * h0(d)
Smul1_ann0 <- make_signal(
  baseline = f,
  G = list(g = 2.5 * g),
  H = list(h0 = h0)
)

# Cas avec h(d) = h0(d) + 1 :
# f(d) + g(y)*h(d) = f(d) + g(y) + g(y)*h0(d)
Smul1 <- make_signal(
  baseline = f,
  G = list(g = g),
  H = list(h = h)
)


# -----------------------------------------------------------------------------
# 7. Gradation 3 : deux interactions multiplicatives
# -----------------------------------------------------------------------------

# Deux interactions, sans tendance annuelle additive distincte :
# f(d) + 2.5*g(y)*h0(d) + 2*g2(y)*h2(d)
Smul2_ann0 <- make_signal(
  baseline = f,
  G = list(
    g = 2.5 * g,
    g2 = 2 * g2
  ),
  H = list(
    h0 = h0,
    h2 = h2
  )
)

# Deuxième interaction construite à partir du carré de g :
# f(d) + g(y)*h(d) + g(y)^2*h2(d)
Smul1_multgexp2 <- make_signal(
  baseline = f,
  G = list(
    g = g,
    g_squared = g_sq
  ),
  H = list(
    h = h,
    h2 = h2
  )
)

# Deuxième interaction avec une nouvelle tendance annuelle :
# f(d) + g(y)*h(d) + g2(y)*h2(d)
Smul1_multg2h2 <- make_signal(
  baseline = f,
  G = list(
    g = g,
    g2 = g2
  ),
  H = list(
    h = h,
    h2 = h2
  )
)


# -----------------------------------------------------------------------------
# 8. Gradation 4 : terme de Fourier bidimensionnel
# -----------------------------------------------------------------------------

# Le terme initial est :
# cos(2*pi*(2*x + y)) + 0.5*cos(2*pi*(6*x + 3*y)).
#
# Identité utilisée :
# cos(a+b) = cos(a)*cos(b) - sin(a)*sin(b).
#
# Chaque cosinus 2D est donc la somme de deux produits séparables.

cos_y1 <- fourier(y, frequency = 1)
sin_y1 <- fourier(y, frequency = 1, phase = -pi / 2)

cos_y3 <- fourier(y, frequency = 3)
sin_y3 <- fourier(y, frequency = 3, phase = -pi / 2)

cos_x2 <- fourier(x, frequency = 2)
sin_x2 <- fourier(x, frequency = 2, phase = -pi / 2)

cos_x6 <- fourier(x, frequency = 6)
sin_x6 <- fourier(x, frequency = 6, phase = -pi / 2)

# Terme de Fourier 2D non séparable dans son écriture initiale,
# représenté ici exactement par quatre interactions séparables.
SnonSep <- make_signal(
  baseline = rep(0, n),
  G = list(
    cos_y1 = cos_y1,
    minus_sin_y1 = -sin_y1,
    half_cos_y3 = 0.5 * cos_y3,
    minus_half_sin_y3 = -0.5 * sin_y3
  ),
  H = list(
    cos_x2 = cos_x2,
    sin_x2 = sin_x2,
    cos_x6 = cos_x6,
    sin_x6 = sin_x6
  )
)

YnonSep <- SnonSep$signal

# Modèle complet :
# Yfull = Ymul1_multgexp2 + 0.25 * YnonSep
#
# La pondération 0.25 est distribuée dans les facteurs temporels.
Sfull <- make_signal(
  baseline = f,
  G = list(
    g = g,
    g_squared = g_sq,
    fourier_cos_y1 = 0.25 * cos_y1,
    fourier_minus_sin_y1 = -0.25 * sin_y1,
    fourier_cos_y3 = 0.125 * cos_y3,
    fourier_minus_sin_y3 = -0.125 * sin_y3
  ),
  H = list(
    h = h,
    h2 = h2,
    fourier_cos_x2 = cos_x2,
    fourier_sin_x2 = sin_x2,
    fourier_cos_x6 = cos_x6,
    fourier_sin_x6 = sin_x6
  )
)

# Vérification numérique de l'équivalence avec la construction initiale.
stopifnot(
  isTRUE(all.equal(
    Sfull$signal,
    Smul1_multgexp2$signal + 0.25 * YnonSep,
    tolerance = 1e-10
  ))
)


# -----------------------------------------------------------------------------
# 9. Rassembler les scénarios
# -----------------------------------------------------------------------------

scenarios <- list(
  Yref = Sref$signal,
  Yann = Sann$signal,
  Yadd = Sadd$signal,
  Ymul1_ann0 = Smul1_ann0$signal,
  Ymul1 = Smul1$signal,
  Ymul2_ann0 = Smul2_ann0$signal,
  Ymul1_multgexp2 = Smul1_multgexp2$signal,
  Ymul1_multg2h2 = Smul1_multg2h2$signal,
  YnonSep = YnonSep,
  Yfull = Sfull$signal
)


# -----------------------------------------------------------------------------
# 10. Tableau des variances
# -----------------------------------------------------------------------------

variance_table <- data.frame(
  scenario = names(scenarios),
  variance = vapply(
    scenarios,
    function(z) stats::var(as.vector(z)),
    numeric(1L)
  )
)

# Rapport de variance par rapport au scénario de référence.
variance_table$relative_to_ref <-
  variance_table$variance / variance_table$variance[1]

print(variance_table)


# -----------------------------------------------------------------------------
# 11. Graphiques des fonctions élémentaires
# -----------------------------------------------------------------------------

old_par <- par(no.readonly = TRUE)

par(mfrow = c(2, 3), mar = c(4, 4, 2, 1))

plot(x, f, type = "l", main = "f : référence",
     xlab = "Jour (x)", ylab = "Valeur")

plot(y, g, type = "l", main = "g : tendance annuelle",
     xlab = "Année (y)", ylab = "Valeur")

plot(y, g_sq, type = "l", main = "g²",
     xlab = "Année (y)", ylab = "Valeur")

plot(y, g2, type = "l", main = "g2 : deuxième tendance",
     xlab = "Année (y)", ylab = "Valeur")

plot(x, h, type = "l", main = "h : saisonnalité non centrée",
     xlab = "Jour (x)", ylab = "Valeur")

plot(x, h2, type = "l", main = "h2 : deuxième fonction saisonnière",
     xlab = "Jour (x)", ylab = "Valeur")

par(old_par)


# -----------------------------------------------------------------------------
# 12. Graphiques 2D des scénarios
# -----------------------------------------------------------------------------

# Échelle de couleurs commune pour comparer les amplitudes.
zlim <- range(unlist(lapply(scenarios, range)))

old_par <- par(no.readonly = TRUE)

par(mfrow = c(2, 5), mar = c(3, 3, 2, 1))

for (scenario_name in names(scenarios)) {
  image(
    x = x,
    y = y,
    z = t(scenarios[[scenario_name]]),
    zlim = zlim,
    main = scenario_name,
    xlab = "Jour (x)",
    ylab = "Année (y)"
  )
}

par(old_par)


# -----------------------------------------------------------------------------
# 13. Équilibrage des composantes du modèle complet
# -----------------------------------------------------------------------------

# On inclut la baseline et les six interactions de Yfull.
# Les proportions cibles portent sur les variances individuelles :
# 40 % pour la baseline, 10 % pour chacune des six interactions.

baseline_matrix <- matrix(
  rep(f, times = n),
  nrow = n,
  ncol = n,
  byrow = TRUE
)

components_full <- c(
  list(baseline = baseline_matrix),
  Sfull$components
)

balanced_full <- balanceComponents(
  components = components_full,
  proportions = c(0.4, rep(0.1, 6))
)

Yfull_balanced <- balanced_full$signal

# Vérifier les proportions individuelles obtenues et les corrélations.
print(balanced_full$proportions)
print(balanced_full$correlations)

# Comparer le signal initial et le signal équilibré.
old_par <- par(no.readonly = TRUE)

par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))

image(
  x, y, t(Sfull$signal),
  main = "Yfull initial",
  xlab = "Jour (x)",
  ylab = "Année (y)"
)

image(
  x, y, t(Yfull_balanced),
  main = "Yfull équilibré",
  xlab = "Jour (x)",
  ylab = "Année (y)"
)

par(old_par)


# -----------------------------------------------------------------------------
# 14. Objets principaux disponibles après exécution
# -----------------------------------------------------------------------------
#
# grid              : grille année x jour
# f, g, g_sq, g2     : fonctions de référence et tendances
# h0, h, h2         : fonctions saisonnières
# scenarios         : liste des dix surfaces simulées
# variance_table    : variances des scénarios
# Sfull$components  : baseline exclue, six interactions séparées
# balanced_full     : résultats de balanceComponents()
# Yfull_balanced    : signal complet après équilibrage
#
# Important :
# - les scénarios ci-dessus sont déterministes ;
# - aucune erreur ni dépendance temporelle stochastique n'est ajoutée ici ;
# - les proportions de balanceComponents() sont des variances individuelles
#   rapportées à leur somme. Elles ne sont des parts de variance du signal
#   total que si les composantes centrées sont orthogonales.
# =============================================================================

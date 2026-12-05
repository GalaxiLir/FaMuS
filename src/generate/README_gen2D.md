# Générateur de données synthétiques pour modèles fonctionnels 2D

## 1. Objectif et périmètre

Ce générateur produit des données 2D sur une grille régulière avec un model de génération des données connue : signal déterministe, loi conditionnelle et dépendance temporelle.

La première version vise les structures de rang faible et les familles gaussienne et Gamma. La grille initiale, pour coller a l'exemple applicatif des normales journalière **année × jour**, comporte 365 jours par année.

Il sera donc question de l'estimation des fonction lisses sur le cylindre

## 2. Notation et modèle

On note `y` l'année, `d` le jour et `Y(y,d)` l'observation. La structure 2D de référence est

$$
\eta(y,d)=f(d)+\sum_{k=1}^{K}g_k(y)h_k(d).
$$

Dans la notation abstraite, cela correspond à

$$
\eta(t_1,t_2)=f(t_2)+\sum_{k=1}^{K}g_k(t_1)h_k(t_2),
$$

avec $t_1=\text{year}$ et $t_2=\text{day}$. L'argument de $h_k$ est donc le deuxième axe, et non le premier.

-   **Gaussien, lien identité** : $\mathbb E[Y(y,d)]=\eta(y,d)$ et, dans le cas homoscédastique, $Y=\eta+\varepsilon$.
-   **Gamma, lien logarithmique** : $\log\{\mu(y,d)\}=\eta(y,d)$, où $\mu(y,d)=\mathbb E[Y(y,d)]$. On génère alors directement $Y\mid\mu$ selon une loi Gamma.

Plus généralement, pour une famille exponentielle, on écrit

$$
Y_s\mid\mathcal F_s\sim\mathcal D(\mu_s,\phi_s),
\qquad \ell(\mu_s)=\eta_s,
$$

où $\ell$ est la fonction de lien et $\phi_s$ un paramètre de dispersion lorsque la famille en possède un.

## 3. Identifiabilité des facteurs

### 3.1 Une interaction

Le produit $g_k(y)h_k(d)$ est invariant par changement d'échelle :

$$
(g_k,h_k)\mapsto(cg_k,h_k/c),\qquad c\ne0.
$$

Une convention pratique est

$$
\frac{1}{n_d}\sum_{d=1}^{n_d}h_k(d)=1,
\qquad
\frac{1}{n_y}\sum_{y=1}^{n_y}g_k(y)=0.
$$

La première contrainte h donne la modulation de moyenne 1 le long de d de l'effet de g qui renseigne sur la magnitude. La seconde permet d'identifier la composante de référence contre les interactions :

$$
\frac{1}{n_y}\sum_y\eta(y,d)=f(d).
$$

Cette convention diffère de $\int h_k=0$, qui décrit une fonction de contraste centrée et non une magnitude de moyenne 1. Les deux conventions sont possibles, mais elles ne représentent pas la même paramétrisation.

### 3.2 Plusieurs interactions

Pour $K>1$, centrage et "normalisation" de chaque couple ne suffisent généralement pas à identifier une décomposition unique. Des mélanges linéaires des facteurs peuvent laisser la somme $\sum_k g_kh_k$ inchangée. Il faut donc une contrainte supplémentaire qui sera l'objet de la section suivante

#### Orthogonalité

Sur une grille 2D, définissons le produit scalaire empirique $L^2$ par

$$
\langle A,B\rangle_{Y,D}
=\sum_{y,d} A(y,d)B(y,d).
$$

Pour deux composantes séparables $C_k(y,d)=g_k(y)h_k(d)$,

$$
\langle C_k,C_\ell\rangle_{Y,D}
=\langle g_k,g_\ell\rangle_Y
 \langle h_k,h_\ell\rangle_D.
$$

Il est donc nécessaire et suffisant que les facteurs temporels $g_i$ soient orthogonaux entre eux, ou que les facteurs journaliers le soient, pour que les surfaces correspondantes soient orthogonales. En outre, le centrage temporel de $g_k$ rend chaque interaction orthogonale à la composante de base $f(d)\mathbb{1}$.

On peut alors attribuer à chaque composante une proportion bien définie de la variabilité totale: $$
\eta(y,d)=f(d)+\sum_{k=1}^K C_k(y,d).
$$

Si les composantes sont orthogonales, alors : $$
\|\eta-\bar\eta\|^2
=
\|f-\bar f\|^2+
\sum_{k=1}^K\|C_k\|^2,
$$

------------------------------------------------------------------------

------------------------------------------------------------------------

\* \*Remarque je ne sais pas trop si il faut le rajouter\*???

Deux objectifs sont à distinguer :

-   **Variance expliquée** : utiliser l'orthogonalité en $L^2$ empirique. Les énergies des composantes s'additionnent alors sans termes de covariance.
-   **Régularité / estimation** : utiliser le produit scalaire d'un RKHS $\mathcal H_g$. Il dépend du noyau et de la pénalisation ; $g_k\perp_{\mathcal H_g}g_\ell$ n'implique pas en général $g_k\perp_{L^2}g_\ell$.

Par exemple, la projection RKHS de $u$ sur l'orthogonal de $g_1$ est interessant comment produire un gramme shmit a partir de la

$$
u_\perp=u-
\frac{\langle u,g_1\rangle_{\mathcal H_g}}
     {\langle g_1,g_1\rangle_{\mathcal H_g}}g_1.
$$

Elle peut servir à construire un candidat $g_2$ régularisé, mais ne garantit pas une décomposition en composantes de variance orthogonales. Une procédure séquentielle dépendra aussi de l'ordre d'extraction. Le générateur devra donc offrir séparément un mode d'orthogonalité `L2` et, pour les expériences d'estimation, un mode RKHS lorsque le noyau sera spécifié.

------------------------------------------------------------------------

## 5. Équilibrage des composantes

Les proportions de variance sont définies sur le **signal déterministe centré**, avant ajout du bruit. En mode `L2` orthogonal, on inclut la composante de base centrée et toutes les interactions :

$$
C_0(y,d)=f(d)-\overline f,\qquad
\eta_c(y,d)=C_0(y,d)+\sum_{k=1}^K C_k(y,d),
$$ avec $C_k(y,d)=g_k(y)h_k(d)$. Sous les contraintes précédentes, $C_0$ est orthogonale aux interactions. Si les interactions sont aussi mutuellement orthogonales, alors

$$
\operatorname{Var}(\eta_c)=\operatorname{Var}(C_0)+\sum_k\operatorname{Var}(C_k),
\qquad
p_j=\frac{\operatorname{Var}(C_j)}{\operatorname{Var}(C_0)+\sum_k\operatorname{Var}(C_k)},
$$ où $j=0,1,\ldots,K$.

Le module `balanceComponents()` ajustera les amplitudes pour atteindre des proportions cibles.

Pour une réponse Gamma, les proportions sont calculées sur le prédicteur $\eta=\log\mu$, et non sur les observations $Y$. Cela mesure la contribution à la structure du prédicteur ; ce n'est donc pas une décomposition de la variance marginale de $Y$.

## 6. Familles de fonctions déterministes

Une interface commune `generateSmoothFunction(type, x, ...)` sera utilisée pour éviter une API trop longue. Les types initiaux sont :

-   `fourier` : fonctions périodiques, adaptées au cycle annuel ;
-   `exponential` : croissance ou décroissance exponentielle ;
-   `spline` : fonctions lisses flexibles ;
-   `localized` : pics ou anomalies localisés ;
-   `polynomial` : tendances polynomiales de degré contrôlé.

Chaque appel renverra les valeurs sur la grille et les paramètres exacts utilisés. Les paramètres aléatoires seront générés à partir d'une graine pour rendre les résultats reproductible.

## 7. Dépendance temporelle et familles exponentielles

Pour une famille exponentielle, « dépendance dans les résidus » signifie que, même après avoir spécifié le prédicteur déterministe, il reste une structure temporelle dans la partie aléatoire. Dans le cas gaussien à lien identité, on peut écrire directement $Y_s=\eta_{\mathrm{det},s}+\varepsilon_s$. Pour une famille non gaussienne, une écriture générale plus sûre est

$$
\ell(\mu_s)=\eta_{\mathrm{det},s}+u_s,
$$

où $u_s$ est un processus latent dépendant (ARMA, ARFIMA, etc.). Un GARCH décrit une variance conditionnelle évolutive ; il ne signifie pas nécessairement une autocorrélation non nulle de $u_s$.

Un « régime affectant le niveau ou la dispersion » signifie qu'un état latent de Markov $Z_s$ modifie un paramètre de la loi conditionnelle :

-   niveau / moyenne : $\ell(\mu_s)=\eta_{\mathrm{det},s}+\delta_{Z_s}$ ;
-   dispersion : $\phi_s=\phi_{Z_s}$, si la famille possède un paramètre de dispersion ;
-   les deux à la fois.

Exemples : pour une loi Gamma, le régime peut modifier la moyenne via le prédicteur logarithmique, la dispersion Gamma, ou les deux. Pour une loi gaussienne, il peut modifier la moyenne, la variance, ou les deux. Cette notion est donc définie au niveau des paramètres de la distribution conditionnelle, et pas seulement comme un bruit ajouté à l'observation.

Mécanismes temporels prévus : bruit blanc, ARMA, ARFIMA, GARCH et états de Markov. Les combinaisons seront ajoutées progressivement et validées séparément.

## Perspective : dépendance temporelle pour les réponses Gamma

Deux extensions sont envisagées pour générer des observations Gamma dépendantes :

1.  **Marges Gamma + copule gaussienne ARMA**: un processus gaussien latent ARMA est transformé en uniformes, puis en observations Gamma à l'aide des quantiles propres à chaque date. Les distributions marginales Gamma sont conservées ; la dépendance est portée par la copule.

2.  **Gamma conditionnelle de type GLARMA**: un état dynamique est construit récursivement à partir des observations passées et de leurs résidus prédictifs standardisés. La loi Gamma est alors conditionnelle à l'historique ; les marges non conditionnelles ne sont généralement pas Gamma.

Ces deux approches ne sont pas équivalentes. Leur formulation mathématique, leurs procédures d'estimation possibles, leurs limites logicielles et leurs références sont détaillées dans[perspectives-gamma-dependance.md](docs/perspectives-gamma-dependance.md). Elles sont inscrites comme perspectives, et non comme fonctionnalités déjà implémentées.

## 8 . Fonctions

### 1 Convention de grille `generateGrid2D()`

La fonction generateGrid2D() construit une grille régulière à deux dimensions, correspondant par défaut aux années et aux jours de l'année. Elle définit l'indexation commune utilisée par les fonctions de simulation et d'analyse.

Elle renvoie une table contenant quatre colonnes :

year : étiquette de l'année ;

year_index : indice numérique de l'année, utilisé pour construire les fonctions temporelles ;

day : position du jour dans l'année, utilisée pour représenter la saisonnalité ;

absolute_day : indice temporel continu, qui permet de conserver la dépendance stochastique entre deux années successives.

Les lignes sont ordonnées année par année, avec les jours dans l'ordre croissant. Cette convention permet de reconstruire directement une matrice dont les lignes représentent les années et les colonnes les jours :

`Y \<- matrix( values, nrow = n_years, ncol = n_days, byrow = TRUE )`

Cette organisation est intéressante pour les méthodes matricielles (SVD, décomposition de rang faible) et pour assurer la continuité temporelle des processus ARMA, GARCH ou ARFIMA entre les années.

### 2 Génération de fonctions 1D `generateSmoothFunction1D()`

La fonction`generateSmoothFunction()`génère les valeurs d'une fonction lisse 1D, selon une famille mathématique choisie. Elle servira aussi bien à générer les fonctions \\(f(d)\\),\\(g_k(y)\\)ou\\(h_k(d)\\). Elle propose cinq familles : Fourier, exponentielle, spline cubique naturelle, fonctions localisées et polynômes.

Le nombre de composantes peut être adapté librement en fonction des vecteurs de paramètres fournis.

| Famille | Paramètres principaux | Nombre de composantes |
|------------------------|------------------------|------------------------|
| Fourier | `amplitude`,`frequency`,`phase` | (K) harmoniques |
| Exponentielle | `amplitude`,`rate` | (K) termes exponentiels |
| Spline | `knots`,`knot_values` | Nombre variable de points de contrôle |
| Localisée | `amplitude`,`center`,`width` | (K) composantes localisées |
| Polynôme | `coefficients` | Degré (p = \\text{longueur} - 1) |

Les paramètres scalaires peuvent être réutilisés pour toutes les composantes. Les paramètres vectoriels doivent avoir une longueur égale à 1 ou au nombre de composantes (K), sauf pour les splines où`knots`et`knot_values`doivent avoir la même longueur.

### 3. `generateLowRankSignal()`

`generateLowRankSignal()` construit un signal bidimensionnel à partir d'une fonction saisonnière de référence et de $K$ interactions séparables. Les facteurs temporels et saisonniers sont préalablement générés avec generateSmoothFunction1D().

La fonction renvoie la matrice année × jour, les composantes individuelles et la table longue contenant le signal.

### 4 `balanceComponents()`

La fonction `balanceComponents()` ajuste la contribution la variance totale des différentes composantes d'un signal, tout en conservant leur forme et leur moyenne.

Les proportions cibles sont définies par l'utilisateur. La fonction renvoie les composantes ajustées, le signal total, les facteurs d'échelle et les corrélations entre composantes.

**Remarque :**les proportions correspondent aux variances individuelles rapportées à leur somme. Elles représentent exactement les parts de variance du signal total lorsque les composantes centrées sont orthogonales. En présence de corrélations, les contributions ne sont pas strictement additives.

### 5 `orthogonalizeFactors1D()`

orthogonalization de gram schmidt d'une liste de vecteurs

### 6 `scenario.R`

Scénario Structure Complexité Yref $f(d)$ Référence saisonnière Yann $g(y)$ Tendance annuelle Yadd $f(d)+g(y)$ Additif Ymul1_ann0 $f+gh_0$ Interaction rang 1 centrée Ymul1 $f+gh$ Interaction rang 1 avec composante additive Ymul2_ann0 $f+g_1h_1+g_2h_2$ Deux interactions Ymul1_multgexp2 $f+gh+g^2h_2$ Deuxième interaction liée à $g$ Ymul1_multg2h2 $f+gh+g_2h_2$ Deuxième tendance distincte Yfull $f+\sum_{k=1}^{6}g_kh_k$ Surface de rang plus élevé

## Comparaison des scénarios déterministes

Les scénarios présentent une complexité croissante, depuis une simple référence saisonnière jusqu'à une surface bidimensionnelle comportant plusieurs interactions. leurs évaluation sur la grille se trouvent dans la variable *scenarios.*

| Scénario | Structure | Complexité | Var(Y) | Variance relative à Yref |
|---------------|---------------|---------------|--------------:|--------------:|
| `Yref` | $f(d)$ | Référence saisonnière | 0.505 | 100.0 % |
| `Yann` | $g(y)$ | Tendance annuelle | 0.152 | 30.1 % |
| `Yadd` | $f(d)+g(y)$ | Additif | 0.657 | 130.1 % |
| `Ymul1_ann0` | $f+gh_0$ | Interaction rang 1 centrée | 0.975 | 193.0 % |
| `Ymul1` | $f+gh$ | Interaction rang 1 avec composante additive | 0.732 | 144.9 % |
| `Ymul2_ann0` | $f+g_1h_1+g_2h_2$ | Deux interactions | 0.977 | 193.5 % |
| `Ymul1_multgexp2` | $f+gh+g^2h_2$ | Deuxième interaction liée à $g$ | 0.873 | 172.9 % |
| `Ymul1_multg2h2` | $f+gh+g_2h_2$ | Deuxième tendance distincte | 0.738 | 146.1 % |
| `YnonSep` | $\cos(2\pi(2x+y))\\+\frac{1}{2}\cos(2\pi(6x+3y))$ | Deux termes de Fourier 2D, rang au plus 4 | 0.625 | 123.8 % |
| `Yfull` | $f+\sum_{k=1}^{6}g_kh_k$ | Surface de rang plus élevé | 0.900 | 178.2 % |

La variance relative est calculée par rapport au scénario de référence :

$$
V_{\mathrm{relative}} =
100 \times \frac{\operatorname{Var}(Y_{\mathrm{scénario}})}
{\operatorname{Var}(Y_{\mathrm{ref}})}.
$$

Ces valeurs comparent l'amplitude globale des scénarios. Elles ne représentent pas les proportions de variance expliquée par chaque composante.

## 9. État de développement

reste a faire

-   [ ] Générateurs de processus stochastiques.
-   [ ] Génération des réponses gaussiennes et Gamma.

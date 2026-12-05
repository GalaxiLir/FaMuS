---
editor_options: 
  markdown: 
    wrap: 72
---

Perspective — génération Gamma avec dépendance temporelle Cette section
décrit deux extensions possibles du générateur de données. Elles
conservent le même signal déterministe, mais introduisent la dépendance
temporelle de deux façons différentes : par une copule gaussienne à
processus latent ARMA, ou par une dynamique observation-driven de type
GLARMA.

On note y l'année, d le jour, et s l'indice journalier absolu obtenu en
parcourant les années sans réinitialiser la chronologie. Pour alléger
les équations, l'indice s désigne ici une observation de la série year ×
day mise en ordre chronologique. 1. Signal déterministe commun On part
d'un prédicteur GAM, ici donné à titre d'exemple par $$
\eta_{\mathrm{det},s}
=\beta_0+f_0(d_s)+x(y_s)f_1(d_s),
$$ où x(year) est une covariable temporelle (par exemple l'année centrée
et réduite). Cette écriture correspond à un cas particulier de la
décomposition de rang faible utilisée dans le projet : $$
\eta_{\mathrm{det}}(y,d)
=f(d)+\sum_{k=1}^{K}g_k(y)h_k(d).
$$ Avec un lien logarithmique, la moyenne Gamma associée au prédicteur
déterministe est $$
\mu_s=\exp(\eta_{\mathrm{det},s}).
$$ On utilise la paramétrisation Gamma shape–scale : $$
Y_s\sim\operatorname{Gamma}\!\left(
\text{shape}=\frac{1}{\phi},\;
\text{scale}=\phi\mu_s
\right),\qquad \phi>0,
$$ d'où $$
\mathbb E(Y_s)=\mu_s,
\qquad
\operatorname{Var}(Y_s)=\phi\mu_s^2.
$$ Dans les deux approches ci-dessous, le GAM décrit donc les marges ou
la partie déterministe de la moyenne. Ce sont les mécanismes de
dépendance qui diffèrent. 2. Approche A — marges Gamma et copule
gaussienne ARMA 2.1 Construction du modèle On génère d'abord un
processus gaussien stationnaire ARMA : $$
X_s=\sum_{r=1}^{p}a_rX_{s-r}
+\epsilon_s+\sum_{j=1}^{q}b_j\epsilon_{s-j},
\qquad \epsilon_s\overset{iid}{\sim}\mathcal N(0,\sigma_\epsilon^2).
$$ On le centre et le réduit à l'aide de sa variance stationnaire afin
d'obtenir $Z_s\sim\mathcal N(0,1)$, puis on applique la transformation
intégrale : $$
U_s=\Phi(Z_s).
$$ Enfin, on transforme chaque uniforme à l'aide de la fonction quantile
Gamma correspondant à la moyenne $\mu_s$ : $$
\boxed{
Y_s=F^{-1}_{\Gamma(1/\phi,\,\phi\mu_s)}(U_s)
}.
$$ Ainsi, pour chaque date s, la loi marginale de $Y_s$,
conditionnellement aux covariables déterministes, est Gamma de moyenne
$\mu_s$ et de dispersion $\phi$. La dépendance jointe entre les
observations est décrite par une copule gaussienne dont la matrice de
corrélation est celle du processus latent ARMA standardisé.
Interprétation. Le GAM fixe les distributions marginales au fil du temps
; l'ARMA latent fixe leur dépendance par la copule. Ce modèle n'est pas
défini par une loi Gamma conditionnelle à l'historique
$\mathcal F_{s-1}$ : c'est un modèle à marges spécifiées et dépendance
jointe.

2.2 Estimation envisageable Une procédure pratique en deux étapes
(Inference Functions for Margins, IFM) est : 1. Ajuster un GAM Gamma
pour obtenir $\widehat\mu_s$ et $\widehat\phi$. 2. Calculer les
transformations intégrales ajustées :$$
   \widehat u_s=
   F_{\Gamma(1/\widehat\phi,\,\widehat\phi\widehat\mu_s)}(y_s).
   $$ 3. Transformer en scores gaussiens :$$
   \widehat z_s=\Phi^{-1}(\widehat u_s).
   $$ 4. Estimer la structure ARMA sur la série $\widehat z_s$, en
respectant les contraintes de stationnarité et d'inversibilité. 5.
Simuler un nouveau processus latent, le transformer en uniformes, puis
appliquer les quantiles Gamma associés aux nouvelles valeurs de $\mu_s$.
Cette procédure est simple à mettre en œuvre, mais l'estimation des
marges et de la copule n'est pas nécessairement aussi efficace qu'une
estimation conjointe. Pour des marges continues, la vraisemblance jointe
s'écrit sous la forme $$
L(\vartheta,\psi)
= c_{R(\psi)}(u_1,\ldots,u_n)
  \prod_{s=1}^{n} f_{\Gamma}(y_s;\mu_s,\phi),
$$ où $c_{R(\psi)}$ est la densité de la copule gaussienne associée à la
corrélation latente ARMA. On peut donc envisager une maximisation
conjointe des paramètres marginaux et des paramètres de dépendance. 3.
Approche B — modèle Gamma conditionnel de type GLARMA 3.1 Construction
du modèle Ici, la dépendance est observation-driven : elle est calculée
récursivement à partir des observations passées et de leurs résidus
prédictifs standardisés.

On ajoute un état dynamique $W_s$ au prédicteur déterministe : $$
\boxed{\log(\mu_s)=\eta_{\mathrm{det},s}+W_s.}
$$ La loi des observations est spécifiée conditionnellement au passé :
$$
\boxed{
Y_s\mid\mathcal F_{s-1}
\sim\operatorname{Gamma}\!\left(
\frac{1}{\phi},\;\phi\mu_s
\right),
}
$$ où $\mathcal F_{s-1}$ contient les observations antérieures et les
covariables disponibles jusqu'à s.

Le résidu de Pearson est $$
\boxed{
e_s=\frac{Y_s-\mu_s}{\sqrt{\phi}\,\mu_s}.
}
$$ Il vérifie $$
\mathbb E(e_s\mid\mathcal F_{s-1})=0,
\qquad
\operatorname{Var}(e_s\mid\mathcal F_{s-1})=1.
$$ Les $e_s$ sont donc des différences de martingale : ils sont non
corrélés à des dates distinctes sous les conditions usuelles, mais ils
ne sont pas nécessairement indépendants.

Une dynamique ARMA-like de type GLARMA peut être définie par $$
\boxed{
W_s=
\sum_{r=1}^{p}a_r\bigl(W_{s-r}+e_{s-r}\bigr)
+\sum_{j=1}^{q}b_j e_{s-j}.
}
$$ La simulation est récursive : à chaque date, on calcule $W_s$, puis
$\mu_s$, on tire $Y_s$ selon la Gamma conditionnelle, on calcule $e_s$,
et on passe à la date suivante. Des valeurs initiales ou une période de
chauffe (burn-in) sont nécessaires. Interprétation. La loi Gamma est ici
la loi conditionnelle de l'observation sachant le passé. En général, la
loi marginale non conditionnelle de $Y_s$ n'est plus une Gamma simple,
car elle intègre la variabilité de l'état dynamique $W_s$.

3.2 Estimation envisageable Une estimation adaptée consiste à : 1.
utiliser un GAM Gamma sans dynamique pour obtenir des valeurs initiales
des paramètres de régression et de dispersion ; 2. pour chaque valeur
candidate des paramètres dynamiques, recalculer récursivement $W_s$,
$\mu_s$ et les résidus $e_s$ ; 3. maximiser la vraisemblance
conditionnelle$$
   \ell(\vartheta)=
   \sum_{s=1}^{n}
   \log f_{\Gamma}\bigl(y_s;\mu_s(\vartheta),\phi\bigr),
   $$ en tenant compte de l'initialisation de la récursion. Il s'agit
d'une extension Gamma du mécanisme GLARMA. Le package R glarma documenté
par Dunsmuir et Scott est destiné aux séries discrètes de comptage et
prend en charge les familles Poisson, binomiale et binomiale négative ;
il ne fournit pas directement cette version Gamma. Une implémentation
Gamma nécessiterait donc une vraisemblance et des dérivées adaptées. 4.
Comparaison des deux approches Aspect A. Copule gaussienne ARMA B. Gamma
conditionnel de type GLARMA Signal déterministe GAM GAM Rôle de la Gamma
Marges Gamma par date Loi Gamma conditionnelle au passé Dépendance
Copule gaussienne Récursion pilotée par les observations passées
Processus dynamique Gaussien latent ARMA État observation-driven
ARMA-like Génération Transformation par quantile Simulation récursive
Loi marginale de $Y_s$ Gamma spécifiée à chaque date Généralement non
Gamma après marginalisation de $W_s$ Estimation IFM en deux étapes ou
vraisemblance jointe Vraisemblance conditionnelle avec récursion
Implémentation existante gcmr pour des modèles à copule gaussienne
glarma pour certaines lois de comptage, pas Gamma

Les deux modèles ne sont donc pas interchangeables. L'approche A est à
privilégier lorsque l'objectif prioritaire est de préserver les
distributions marginales Gamma tout en contrôlant la dépendance jointe.
L'approche B est adaptée lorsque l'on veut spécifier directement une loi
Gamma conditionnelle à l'information passée et simuler une dynamique
observation-driven. 5. Place dans le générateur du projet Ces deux
mécanismes sont des extensions possibles, après les générateurs de base
(Gamma indépendante, puis dépendance gaussienne et processus latents
simples). Ils pourront être exposés séparément dans l'API, par exemple :
\# Marges Gamma + copule gaussienne ARMA sim_copula \<-
generateSyntheticData( ..., distribution = list(family = "gamma",
dispersion = 0.15), dependence = list(type = "gaussian_copula_arma",
order = c(1, 0)) )

# Gamma conditionnelle + dynamique observation-driven

sim_glarma \<- generateSyntheticData( ..., distribution = list(family =
"gamma", dispersion = 0.15), dependence = list(type = "glarma_gamma", ar
= 1, ma = 0) ) Ces noms sont des propositions d'interface, pas des
fonctions déjà implémentées. Dans les deux cas, la dépendance est
appliquée à la série ordonnée par absolute_day : elle ne doit pas être
réinitialisée au changement d'année. 6. Références - Masarotto, G. &
Varin, C. (2012). Gaussian copula marginal regression. Electronic
Journal of Statistics, 6, 1517–1549. <doi:10.1214/12-EJS721>. Cadre des
modèles de régression à marges non gaussiennes avec dépendance par
copule gaussienne. - Masarotto, G. & Varin, C. (2017). Gaussian Copula
Regression in R. Journal of Statistical Software, 77(8), 1–26.
<doi:10.18637/jss.v077.i08>. Présentation du package gcmr. - Dunsmuir,
W. T. M. & Scott, D. J. (2015). The glarma Package for
Observation-Driven Time Series Regression of Counts. Journal of
Statistical Software, 67(7), 1–36. <doi:10.18637/jss.v067.i07>. Cadre
GLARMA et package destiné aux séries de comptage. Note de périmètre : la
référence GLARMA justifie la structure observation-driven et la
récursion des résidus prédictifs ; elle ne constitue pas une référence
pour une implémentation Gamma déjà disponible dans glarma.

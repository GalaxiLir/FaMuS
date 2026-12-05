# Factorized Multilinear Splines under Dependent Data

Développer un cadre statistique pour la décomposition et la modélisation de séries temporelles univariées structurées, dans lequel les effets temporels, saisonniers et les évolutions de la distribution conditionnelle sont représentés par des fonctions lisses. Le cadre repose sur des modèles additifs, multiplicatifs et multilinéaires, estimés de manière séquentielle ou simultanée, avec sélection de la structure et prise en compte de dépendances temporelles résiduelles.

Dans un premier temps les algorithmes seront limités aux données pouvant se mettre sous forme matricielle (dimension 2) des develloppement à venir sont prévus pour pouvoir gérer des dimensions supérieures (tenseurs d'ordre 3 ou plus)

Un approche gagnante au niveau des application a été de choisir une direction privilégiée par exemple en commençant la décomposition par une fonction de référence d'une des deux variables puis de compléter les composante séparabel c'est en ce sens que l'algorithme d'estimation des fonction diffère principalement d'une SVD fonctionnelle

## Cas de dimension 2 et point de départ

### Le cas de dimension 2 pour des données Gaussiennes

La méthodologie gam avec un une fonction de lien identité représenterait alors $$
E(Y(t_1,t_2))=f(t_1)+\sum_{k=1}^{K}g_k(t_1)h_k(t_1),
$$

où g_i f,h des fonction lisses et périodiques(ou non ) toutes deux estimées a l'aide de splines de lissages $\varepsilon(t,d)$ est une erreur suivant une matrice de corrélation \$\\psi=\\sigma (t_1,t_2)correlation\_{t_1}\\tensorcorrelation\_{t_1} \$ dans le cas ou un modèle type gam tient la relation moyenne variance est fixée

l'analogue du model de régression gaussien serait :

2Y(t_1,t_2))=f(t_2)+\sum\_{k=1}\^{K}g_k(t_1)h_k(t_1) + ε(t,d)

### Identifiabilité

 ces décompositions n'étant pas automatiquement identifiables. Par exemple, \\(g_k h_k\\) reste inchangé si l'on multiplie \\(g_k\\) par une constante et divise \\(h_k\\) par cette même constante. Il faudra donc définir des contraintes de centrage, de normalisation et éventuellement d'orthogonalité.

en règle générale on prend f comme étant le représentant 1D le plus important pas de contrainte

ensuite E(g_1)=0

### imposition d'un coté du produit

Il est possible d'imposer un coté des produit le choix principale pour g étant g(t_1)=E(Y\_{t_1,.})-E(Y)

puis une décomposition de tailor basée sur g i.e.

Y =1.f\*\^\\top +g.f\*\^\\top +... à finir de sort a avoir une orthogonalité

l'objectif ici étant de classifier les signaux en fonction des puissances de g

### Les normales de saison comme exemple applicatif

Le type de modèle ci apres , (très fortement inspiré d'Azais et ribes 2016), est utilisé pour comprendre des signaux tempsXespace (pattern scaling )ou encore temps X temps dans le cadre de l'estimation des normales quotidienne de températures.

Une représentation possible, à titre de point de départ, est le modèle Gaussien a variance supposé constante: - La moyenne serait représenté alors par $$
T(y,d)=f(d)+\sum_{k=1}^{K}g_k(t)h_k(d)+\varepsilon(t,d),
$$

où g_i fonction représente une tendance non périodique f,h des fonction lisses et périodiques toutes deux estimées a l'aide de splines de lissages $\varepsilon(t,d)$ est une erreur suivant une matrice de corrélation \$\\psi=\$

On attend de la procédure une fois la famille de la loi conditionnelle choisit une sélection de la dépendance temporelle la plus vraisemblable ARMA ARCH surtout la significativité/ choix du nombre de termes :

| Niveau | Structure | Question scientifique |
|------------------------|------------------------|------------------------|
| M0 | \\(Y(t,d)=f(d)+\\varepsilon\\) | Le profil saisonnier est-il significatif ? |
| M1 | \\(Y(t,d)=f(d)+g(t)+\\varepsilon\\) | Existe-t-il une évolution additive du signal ? |
| M2 | \\(Y(t,d)=f(d)+g(t)h(d)+\\varepsilon\\) | L'évolution temporelle modifie-t-elle le profil saisonnier ? |
| M3 | \\(Y(t,d)=f(d)+\\sum_k g_k(t)h_k(d)+\\varepsilon\\) | Plusieurs modes d'évolution sont-ils nécessaires ? |
| M4 | Extensions multilinéaires / hiérarchiques | Faut-il plusieurs directions, interactions ou structures de dépendance ? |

### Lien avec la factorisation matricielle et SVD

### En terme de RKHS que peut on dire

#### Le cas des normales splines sur le cylindre

## Les partie importantes

### Cout computationnel faible - C'est opérationnel

### Prise en compte des incertitudes comparaison aux méthode type bootstrap

### Selection automatique de model

### Dharma & graphiques diagnostiques résidus ...

# Inventaires et cartographie des script

## **générateur de données synthétiques**

But : produire des surfaces synthétiques année × jour (X heure), dont nous connaissons exactement la structure déterministe (i.e. rank de la décomosition), la loi conditionnelle et le mécanisme de dépendance.

### Le cas 2D

On distingue trois objets :

1.  Le **signal déterministe** : la structure moyenne ou le(s) prédicteur(s) systématique(s) que l'on souhaite retrouver.

2.  La **loi conditionnelle** : la distribution de $Y$ sachant les covariables et, éventuellement, l'état latent.

3.  Le **mécanisme de dépendance** : la façon dont les observations successives sont liées.

#### Deux exemples initiaux Gaussien et Gamma

On part de la représentation : $$
Y_{i,j} \sim \mathcal D\big(\theta_{i,j},\phi\big),
$$

où $i$ désigne l'année, $j$ le jour de l'année, $\theta_{i,j}$ le paramètre conditionnel et $\phi$ un paramètre de dispersion éventuel.

Pour la famille gaussienne, on utilisera : $$
Y_{i,j}=\mu_{i,j}+\varepsilon_{i,j}.
$$

Pour la famille Gamma, on utilisera directement : $$
Y_{i,j}\mid \mu_{i,j},\phi
\sim \operatorname{Gamma}\left(
\text{shape}=\frac{1}{\phi},
\text{scale}=\phi\mu_{i,j}
\right),
$$

ce qui donne : $$
\mathbb E[Y_{i,j}]=\mu_{i,j},
\qquad
\operatorname{Var}(Y_{i,j})=\phi\mu_{i,j}^{2}.
$$

La moyenne Gamma sera strictement positive, par exemple grâce à un lien logarithmique : $$
\log(\mu_{i,j})=\eta_{i,j}.
$$

### 1) Hiérarchie sur l’évolution de la moyenne

| Modèle | Structure | Interprétation |
|------------------------|------------------------|------------------------|
| M0 | \\(f(d)\\) | Cycle saisonnier stable |
| M1 | \\(f(d)+g(t)\\) | Cycle saisonnier et évolution globale |
| M2 | \\(f(d)+g_1(t)h_1(d)\\) | Une interaction temporelle |
| MK | \\(f(d)+\\sum\_{k=1}\^K g_k(t)h_k(d)\\) | Plusieurs interactions |
| Mfull | \\(F(t,d)\\) | Surface générale de référence |

Pour les lois de la famille exponentielles elle définissent l'évolution de l'espérance pré-composée par la fonction lien.

Par exemple dans le cas Gamma, ces structures définissent $\eta(t,d)$, et non directement la moyenne observée.

possibilité de normalisation :

-   centrer réduire h : $$ \int h_k(d)^2,\mathrm d d=1, \qquad \int h_k(d),\mathrm d d=0, $$

-   imposer une fonction magnitude centré et une fonction de répartition de l'effet de moyenne 1 $$
    \int h_k(s)\,\mathrm d s=1,
    \qquad
    \int g_k(s)\,\mathrm d d=0,
    $$

**Génération des fonctions déterministes dans les exemples**

**Génération des dépendances stochastiques**

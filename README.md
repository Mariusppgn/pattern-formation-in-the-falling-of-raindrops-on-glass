# Rain Glass Patterns

Simulation mésoscopique, stochastique et reproductible de motifs de pluie sur une vitre
automobile. Le projet étudie la transition entre gouttes isolées, amas, percolation,
ruisselets et film connecté sous l'effet conjoint de la pluie, de la gravité tangentielle,
du cisaillement d'air, de la mouillabilité et de ses hétérogénéités.

> **Statut scientifique : première fondation V1.** Le code implémente un modèle thin-film
> sans dimension sur un domaine périodique plan. Ce n'est ni une DNS, ni une simulation
> Navier-Stokes/VOF résolvant l'air et chaque impact. La baseline représente désormais un
> point de fonctionnement dimensionnel explicite (eau à 15 °C, air à 20 °C, vitre à 45°,
> véhicule à 100 km/h). Le mouillage et la statistique de pluie restent à calibrer.

## Modèle gouvernant

L'état est l'épaisseur d'eau sans dimension

$$
h(x,y,t) > 0,
\qquad
\Omega=[0,L_x]\times[0,L_y],
$$

avec conditions périodiques. L'équation de conservation est

$$
\partial_t h = -\nabla\!\cdot\mathbf q + S_{\mathrm{rain}}-E(h),
$$

et le flux réellement implémenté est

$$
\mathbf q = h^3\left[
\nabla\Delta h + \nabla\Pi(h,x,y) - B_n\nabla h
\right]
+G_t h^3\mathbf e_g
+A_\tau h^2\mathbf e_a
-h^3\nabla P_a.
$$

Les termes représentent respectivement la capillarité, le mouillage, le nivellement dû à
la composante normale de la gravité, la gravité tangentielle, le cisaillement d'air et un
éventuel gradient de pression aérodynamique. La V1 prend $P_a=0$ et permet une évaporation
uniforme optionnelle. Les conventions de signe sont conservées dans `physics.py` : le membre
de droite déterministe est toujours calculé comme `-div(q) - E`, sans développer les
dérivées des produits.

## Adimensionnement et coefficients dérivés

Les coefficients de forçage ne sont plus saisis manuellement dans le YAML. Le module
`scaling.py` les recalcule à partir des propriétés SI et conserve les valeurs dérivées dans
chaque résultat. Cela évite de mélanger une vitesse en km/h avec un coefficient déjà
adimensionné.

### Équation dimensionnelle de départ

Pour une vitre plane inclinée d'un angle $\alpha$ par rapport à l'horizontale, le flux
dimensionnel réduit est

$$
\widetilde{\mathbf q}=
\frac{\widetilde h^3}{3\mu_w}
\left[
\gamma\widetilde\nabla\widetilde\Delta\widetilde h
+\widetilde\nabla\widetilde\Pi
-\rho_w g\cos\alpha\,\widetilde\nabla\widetilde h
-\widetilde\nabla\widetilde p_a
\right]
+\frac{\rho_w g\sin\alpha}{3\mu_w}\widetilde h^3\mathbf e_g
+\frac{\tau_a}{2\mu_w}\widetilde h^2\mathbf e_a.
$$

La viscosité $\mu_w$ intervient dans l'échelle de temps, mais disparaît des trois
coefficients de forçage après normalisation capillaire.

On pose

$$
\widetilde x=Lx,
\qquad
\widetilde y=Ly,
\qquad
\widetilde h=Hh,
\qquad
\widetilde t=T_c t,
$$

avec

$$
T_c=\frac{3\mu_wL^4}{\gamma H^3},
\qquad
\widetilde{\mathbf q}=\frac{HL}{T_c}\mathbf q,
\qquad
\Pi=\frac{L^2}{\gamma H}\widetilde\Pi,
\qquad
P_a=\frac{L^2}{\gamma H}\widetilde p_a.
$$

Les trois coefficients réellement consommés par `physics.py` sont alors

$$
B_n=\frac{\rho_wg\cos\alpha\,L^2}{\gamma},
\qquad
G_t=\frac{\rho_wg\sin\alpha\,L^3}{\gamma H},
\qquad
A_\tau=\frac{3\tau_aL^3}{2\gamma H^2}.
$$

Dans le code, leurs noms explicites sont `normal_gravity_coefficient`,
`tangential_gravity_coefficient` et `air_shear_coefficient`. Les anciens champs ambigus
`b_normal`, `g_gravity` et `a_air` sont refusés par le chargeur de configuration.

### Cas automobile de référence

La baseline utilise $H=100\,\mu\mathrm m$, $L=1\,\mathrm{mm}$ et donc un rapport
long-wave $\epsilon=H/L=0.1$. L'eau à 15 °C est décrite par
$\rho_w=999.1\,\mathrm{kg\,m^{-3}}$, $\mu_w=1.138\times10^{-3}\,\mathrm{Pa\,s}$ et
$\gamma=0.07349\,\mathrm{N\,m^{-1}}$. L'air à 20 °C utilise
$\rho_a=1.204\,\mathrm{kg\,m^{-3}}$ et
$\mu_a=1.8225\times10^{-5}\,\mathrm{Pa\,s}$.

La vitesse de 100 km/h est supposée horizontale. Pour une vitre à 45°, sa projection
tangentielle est donc

$$
U_\parallel=\frac{100}{3.6}\cos45^\circ=19.6419\,\mathrm{m\,s^{-1}}.
$$

Sur une longueur de couche limite supposée de $x_{BL}=1\,\mathrm m$,

$$
Re_x=\frac{\rho_aU_\parallel x_{BL}}{\mu_a}=1.2976\times10^6.
$$

La fermeture de plaque plane turbulente de White-Christoph utilisée dans la baseline est

$$
C_f=\frac{0.42}{\ln^2(0.056Re_x)},
\qquad
\tau_a=\frac12\rho_aU_\parallel^2C_f.
$$

Elle donne les valeurs calculées, et non recopiées, suivantes :

| Grandeur dérivée | Valeur baseline |
|---|---:|
| $T_c$ | $0.0464553\,\mathrm s$ |
| $C_f$ | $0.00335203$ |
| $\tau_a$ | $0.778519\,\mathrm{Pa}$ |
| $B_n$ | $0.0943050$ |
| $G_t$ | $0.943050$ |
| $A_\tau$ | $1.58903$ |

Le domaine $20\times20$ correspond ainsi à $20\times20\,\mathrm{mm}$. Le film
précurseur `delta: 0.1` correspond à $10\,\mu\mathrm m$, et `t_final: 20` à
$0.929106\,\mathrm s$. La gravité et le cisaillement d'air pointent vers le bas de la vitre
dans la convention de la baseline. Un coefficient de frottement mesuré peut remplacer la corrélation via
`skin_friction_coefficient_override`.

**Limite aérodynamique :** une vitre automobile n'est pas une plaque plane à gradient de
pression nul. La projection, la longueur de couche limite et la corrélation fournissent un
forçage réduit reproductible, pas une CFD externe validée. La pression aérodynamique
uniforme ne produit aucun gradient sur le domaine périodique ; $P_a=0$ reste donc utilisé
dans cette baseline.

### Mouillage partiel et désordre gelé

La ligne de contact est régularisée par un film précurseur $\delta>0$ et une pression de
Derjaguin

$$
\Pi(h,x,y)=W(x,y)\left[
\left(\frac{\delta}{h}\right)^6-
\left(\frac{\delta}{h}\right)^3
\right],
\qquad \Pi(\delta)=0.
$$

Le champ de mouillabilité vaut

$$
W(x,y)=W_0\,[1+\sigma_W\,\xi(x,y)],
$$

où $\xi$ est un champ gaussien gelé, centré, réduit et filtré spectralement avec une
longueur de corrélation configurable. La seed est séparée en flux aléatoires indépendants
pour le désordre et pour la pluie.

Il n'y a pas d'angle de contact net dans cette représentation à film précurseur. Une étape
future devra calibrer $(W_0,\sigma_W,\ell_s)$ sur des angles de contact avançant et reculant
mesurés, sans injecter directement un modèle d'angle de contact de type ligne nette.

### Pluie et empreinte d'impact étirée

Pendant un pas $\Delta t$, le nombre d'impacts suit :

$$
N_{\mathrm{impacts}}\sim\operatorname{Poisson}(\Lambda\Delta t).
$$

Dans cette V1, `rain.rate` est l'intensité **totale sur le domaine** en impacts par unité de
temps sans dimension. Chaque position est uniforme et chaque volume est constant, lognormal
ou tiré dans une liste personnalisée avec probabilités optionnelles. L'empreinte peut être
circulaire ou elliptique. Pour une largeur transverse $\sigma_\perp$, un rapport d'aspect
$a\geq1$ et un axe unitaire $\mathbf e$, le noyau utilisé est proportionnel à

$$
K(\mathbf r)\propto\exp\left[-\frac12\left(
\frac{(\mathbf r\!\cdot\!\mathbf e)^2}{(a\sigma_\perp)^2}
+\frac{(\mathbf r\!\cdot\!\mathbf e_\perp)^2}{\sigma_\perp^2}
\right)\right].
$$

Il est périodisé puis normalisé sur la grille :

$$
\int_\Omega K_\sigma\,\mathrm dA=1,
\qquad
M_{\mathrm{apres}}-M_{\mathrm{avant}}=\eta v.
$$

L'impact est appliqué comme une impulsion après l'acceptation du pas déterministe. Cette
séparation garantit le volume injecté à l'arrondi numérique près et évite de tirer deux fois
un événement lorsqu'un pas est rejeté.

Les conversions vers les grandeurs dimensionnelles sont

$$
\widetilde\Lambda=\frac{\Lambda}{T_c},
\qquad
\widetilde V=VHL^2,
\qquad
\widetilde\sigma=\sigma L.
$$

La baseline dédiée aux traînées prend $\sigma_\perp=0.4$, $a=5$ et un axe vertical, soit
$0.4\,\mathrm{mm}$ transversalement et $2\,\mathrm{mm}$ longitudinalement. Avec
`rain.rate: 1`, elle représente environ $21.5\,\mathrm{impacts\,s^{-1}}$ et environ 20
impacts pendant le run. Le volume lognormal médian vaut $49.7\,\mathrm{nL}$, soit un
diamètre sphérique équivalent d'environ $0.456\,\mathrm{mm}$.

Cette ellipse est une **fermeture mésoscopique phénoménologique** de l'étalement oblique
initial sous pluie entraînée par le vent. Elle conserve exactement le volume, mais ne
constitue ni un calcul d'impact, ni une loi calibrée en nombre de Weber. Elle est symétrique
par rapport à son centre : le signe de `footprint_direction` fixe le même axe. Le sens réel
du ruissellement après dépôt vient des termes de gravité et de cisaillement de l'EDP. Les
paramètres de pluie restent synthétiques tant qu'ils ne sont pas comparés à des mesures.

## Méthode numérique

- grille cartésienne uniforme et périodique ;
- dérivées pseudo-spectrales de Fourier 2D ;
- flux non linéaires construits en espace réel, puis divergence spectrale ;
- filtre des deux tiers configurable sur les flux non linéaires ;
- Euler semi-implicite de premier ordre avec mobilité linéaire adaptative ;
- opérateur raide de référence

  $$
  L_{\mathbf k}=-h_*^3\left(|\mathbf k|^4+B_n|\mathbf k|^2\right),
  \qquad h_*=\max(h_r,\max_\Omega h) ;
  $$

- surveillance de `min(h)` et rejet/réduction du pas si
  $h<\varepsilon\delta$ ;
- aucun `maximum(h, delta)` silencieux ;
- diagnostic d'instabilité avec temps, pas, extrema, masse et variation de masse.

Le choix adaptatif de $h_*$ ne modifie pas l'EDP : le même opérateur est ajouté à la partie
implicite et retiré de la partie explicite. Il évite cependant de traiter explicitement une
grande mobilité capillaire lorsqu'une goutte est beaucoup plus épaisse que `h_reference`.
De même, $\delta$ est l'épaisseur d'équilibre de la pression de Derjaguin, pas une paroi
numérique dure ; une épaisseur transitoirement inférieure à $\delta$ reste admissible tant
qu'elle demeure strictement positive.

## Structure

```text
configs/                    configurations YAML reproductibles
src/rain_glass/             modèle physique et numérique
scripts/run_simulation.py   simulation et figures d'un run
scripts/run_validation.py   validations automatisées
scripts/parameter_sweep.py  balayages explicites et volontairement bornés
tests/                      tests unitaires et physiques courts
outputs/                    sorties locales non versionnées
```

## Installation

Avec [uv](https://docs.astral.sh/uv/) et Python 3.12 ou plus récent :

```bash
uv sync --extra dev
```

Alternative avec `venv` et `pip` :

```bash
python -m venv .venv
# Windows PowerShell
.venv\Scripts\Activate.ps1
python -m pip install -e ".[dev]"
```

## Quick start

```bash
uv run python scripts/run_simulation.py --config configs/baseline.yaml
```

Les sorties portables sont écrites dans `outputs/baseline/simulation.npz` et les paramètres
dans `parameters.json`. Le même dossier reçoit :

- le champ d'épaisseur final ;
- le masque mouillé final ;
- les historiques de masse et de fraction mouillée ;
- le facteur de structure final.

## Validation

```bash
uv run pytest -q
# ou
uv run python scripts/run_validation.py
```

La suite couvre actuellement :

- dérivées exactes de modes de Fourier périodiques ;
- intégrale nulle d'une divergence périodique ;
- stationnarité d'un film uniforme sans source ;
- conservation de masse d'un pas déterministe ;
- dérivation numérique du cas 45° / 100 km/h et cohérence YAML-coefficients ;
- identité $\Pi(\delta)=0$ ;
- normalisation, orientation et volume exact des impacts circulaires ou elliptiques ;
- admissibilité d'un amincissement transitoire sous le film précurseur sans perte de positivité ;
- mise à l'échelle de la stabilisation implicite avec la hauteur maximale ;
- reproductibilité, moyenne nulle et variance unité du désordre ;
- cas simples de clusters et d'anisotropie.

Le résultat historique obtenu avec les anciens coefficients saisis manuellement n'est plus
présenté comme résultat de la baseline : ses valeurs $B_n=0$, $G=0.35$ et $A=0.12$ ne
correspondaient pas au cas 45° / 100 km/h. Une prévisualisation réduite $64\times64$ de la
nouvelle baseline jusqu'à $t=20$, avec `dt: 0.001`, donne 23 impacts, aucun pas rejeté, un
résidu de masse de $1.6\times10^{-14}$ et un rapport d'aspect médian des amas de $4.12$
(maximum $6.10$). L'alignement vertical médian vaut $0.996$. Ce contrôle démontre que le
réglage produit bien des traînées numériques ; il ne constitue pas une validation
expérimentale. Un second contrôle à la résolution finale $128\times128$, `dt: 0.0005`,
limité à $t=5$, donne 7 impacts, aucun rejet, un rapport d'aspect médian de $4.98$ et un
maximum de $10.82$. Le run complet jusqu'à $t=20$ reste à effectuer.

## Observables

Pour le masque $m=\mathbf 1_{h>\delta+h_{\mathrm{threshold}}}$, le code calcule la
fraction mouillée, le nombre et l'aire des clusters, la fraction occupée par le plus grand
cluster et une détection de traversée horizontale/verticale. Le facteur de structure est

$$
S(k_x,k_y)=\left|\widehat{h-\langle h\rangle}\right|^2,
$$

avec moyenne radiale, longueur d'onde dominante optionnelle et tenseur spectral

$$
Q_{ij}=\frac{\sum_{\mathbf k} k_i k_j S(\mathbf k)}
{\sum_{\mathbf k}|\mathbf k|^2S(\mathbf k)}.
$$

L'indice d'anisotropie provient de l'écart normalisé entre les deux valeurs propres de
$Q$. **Limite connue :** l'étiquetage V1 des clusters utilise une connectivité 4-voisins
non périodique. Les objets traversant un bord peuvent donc être comptés séparément, même si
l'EDP est périodique.

## Balayages paramétriques

Le script impose des listes explicites et ne lance jamais implicitement des centaines de
runs. Exemple minimal :

```bash
uv run python scripts/parameter_sweep.py \
  --config configs/baseline.yaml \
  --windshield-angle-deg 30 45 60 --vehicle-speed-kmh 50 100 \
  --rain-rate 0.5 1 2 \
  --w0 0.002 --sigma-w 0.0 0.2 --realizations 2
```

Chaque réalisation reçoit une seed distincte et un sous-dossier propre ; `summary.csv`
rassemble les observables finales.

## Hypothèses et limites

Le modèle suppose une approximation long-wave, de faibles pentes, un fluide newtonien
incompressible et une surface plane périodique. L'air n'est représenté que par une contrainte
tangentielle et, à terme, un champ de pression prescrit. Les impacts ne résolvent ni la
dynamique d'interface ni les éclaboussures.

Le choix $H/L=0.1$ est une approximation mésoscopique encore modérée : il doit être vérifié
par convergence d'échelle et comparaison expérimentale. Les propriétés de l'eau de pluie
sont assimilées à celles de l'eau pure à 15 °C ; contaminants, température réelle et
traitement hydrophobe de la vitre ne sont pas encore identifiés.

Une validation quantitative n'est pas revendiquée pour :

- grosses gouttes quasi sphériques ou grands angles de contact ;
- forts nombres de Weber, splashing ou rebond ;
- détachement complet d'une goutte ;
- écoulement d'air 3D fortement couplé ;
- courbure, joints et frontières réelles d'un pare-brise ;
- prédiction véhicule sans calibration expérimentale.

## Reproductibilité

Toutes les hypothèses d'un run sont dans un YAML archivable. `numpy.random.SeedSequence`
dérive des générateurs indépendants pour le désordre et les impacts. Le fichier NPZ contient
les champs, temps, masses, extrema, observables, compteurs de pas rejetés et d'impacts, volume
injecté, champ de mouillabilité, entrées dimensionnelles et groupes adimensionnés dérivés.

## Feuille de route

- validations qualitatives dédiées : relaxation, coalescence, gravité, air et défaut local ;
- connectivité périodique des clusters ;
- SBDF2 puis ETDRK4 après consolidation des tests physiques ;
- calibration sur angles de contact dynamiques ;
- distribution expérimentale des tailles de pluie et efficacité
  $\eta(We,Re,Oh,\theta)$ ;
- largeur d'impact dépendant du nombre de Weber ;
- frontières non périodiques et vraie géométrie de pare-brise ;
- backend éléments finis et comparaison vidéo expérimentale ;
- construction automatique de diagrammes de régimes.

## Références

1. S. Engelnkemper, M. Wilczek, S. V. Gurevich et U. Thiele, "Morphological
   transitions of sliding drops: Dynamics and bifurcations", *Physical Review Fluids* 1,
   073901 (2016). [doi:10.1103/PhysRevFluids.1.073901](https://doi.org/10.1103/PhysRevFluids.1.073901)
2. L. Espín et S. Kumar, "Droplet wetting transitions on inclined substrates in the
   presence of external shear and substrate permeability", *Physical Review Fluids* 2,
   014004 (2017). [doi:10.1103/PhysRevFluids.2.014004](https://doi.org/10.1103/PhysRevFluids.2.014004)
3. D. Nezlobin, H. Rubin, H. Lavee, P. Sarah et E. Sachs, "Runoff initiation from
   raindrops falling onto planar inclined surface", *Experimental Thermal and Fluid
   Science* 46, 8-19 (2013). [doi:10.1016/j.expthermflusci.2012.11.004](https://doi.org/10.1016/j.expthermflusci.2012.11.004)
4. B. Blocken et J. Carmeliet, "Impact, runoff and drying of wind-driven rain on a
   window glass surface: Numerical modelling based on experimental validation", *Building
   and Environment* 84, 170-180 (2015). [doi:10.1016/j.buildenv.2014.11.006](https://doi.org/10.1016/j.buildenv.2014.11.006)
5. G. Hodgson et al., "Contact angle measurements for automotive exterior water
   management", *Experiments in Fluids* 62, 119 (2021).
   [doi:10.1007/s00348-021-03219-2](https://doi.org/10.1007/s00348-021-03219-2)
6. F. Dong, X. Xu et L. Xin, "Numerical Investigations of the Kinetic Behavior of
   Adhering Droplets on the Inclined Windshield in Airflows", *Applied Sciences* 14, 3763
   (2024). [doi:10.3390/app14093763](https://doi.org/10.3390/app14093763)
7. IAPWS, *Revised Release on the Surface Tension of Ordinary Water Substance*,
   R1-76(2014). [IAPWS](https://iapws.org/documents/release/Surf-H2O)
8. IAPWS, *Release on the IAPWS Formulation 2008 for the Viscosity of Ordinary Water
   Substance*, R12-08.
   [IAPWS](https://www.iapws.org/relguide/viscosity.html)
9. NASA, *Turbulence Modeling Resource Guide*, relation de frottement turbulent sur plaque
   plane et corrélation White-Christoph.
   [NASA PDF](https://www.nasa.gov/wp-content/uploads/2025/09/turbulence-guide-v4-01.pdf)
10. E. W. Lemmon, *NIST Thermophysical Properties of Air and Air Component Mixtures*,
    Standard Reference Database 72.
    [NIST](https://www.nist.gov/publications/nist-standard-reference-database-72-nist-thermophysical-properties-air-and-air)
11. IAPWS, *Revised Release on the IAPWS Formulation 1995 for the Thermodynamic Properties
    of Ordinary Water Substance*, R6-95(2018).
    [IAPWS](https://www.iapws.org/relguide/IAPWS-95.html)

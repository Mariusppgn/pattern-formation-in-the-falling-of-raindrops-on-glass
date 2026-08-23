# Rain Glass Patterns

Simulation mésoscopique, stochastique et reproductible de motifs de pluie sur une vitre
automobile. Le projet étudie la transition entre gouttes isolées, amas, percolation,
ruisselets et film connecté sous l'effet conjoint de la pluie, de la gravité tangentielle,
du cisaillement d'air, de la mouillabilité et de ses hétérogénéités.

> **Statut scientifique : première fondation V1.** Le code implémente un modèle thin-film
> sans dimension sur un domaine périodique plan. Ce n'est ni une DNS, ni une simulation
> Navier-Stokes/VOF résolvant l'air et chaque impact. Les paramètres de `baseline.yaml` sont
> des hypothèses numériques de démonstration, pas des valeurs calibrées sur un véhicule.

## Modèle gouvernant

L'état est l'épaisseur d'eau sans dimension

\[
h(x,y,t) \geq \delta,
\qquad
\Omega=[0,L_x]\times[0,L_y],
\]

avec conditions périodiques. L'équation de conservation est

\[
\partial_t h = -\nabla\!\cdot\mathbf q + S_{\mathrm{rain}}-E(h),
\]

et le flux réellement implémenté est

\[
\mathbf q = h^3\left[
\nabla\Delta h + \nabla\Pi(h,x,y) - B_n\nabla h
\right]
+G h^3\mathbf e_g
+A h^2\mathbf e_a
-h^3\nabla P_a.
\]

Les termes représentent respectivement la capillarité, le mouillage, le nivellement dû à
la composante normale de la gravité, la gravité tangentielle, le cisaillement d'air et un
éventuel gradient de pression aérodynamique. La V1 prend \(P_a=0\) et permet une évaporation
uniforme optionnelle. Les conventions de signe sont conservées dans `physics.py` : le membre
de droite déterministe est toujours calculé comme `-div(q) - E`, sans développer les
dérivées des produits.

### Mouillage partiel et désordre gelé

La ligne de contact est régularisée par un film précurseur \(\delta>0\) et une pression de
Derjaguin

\[
\Pi(h,x,y)=W(x,y)\left[
\left(\frac{\delta}{h}\right)^6-
\left(\frac{\delta}{h}\right)^3
\right],
\qquad \Pi(\delta)=0.
\]

Le champ de mouillabilité vaut

\[
W(x,y)=W_0\,[1+\sigma_W\,\xi(x,y)],
\]

où \(\xi\) est un champ gaussien gelé, centré, réduit et filtré spectralement avec une
longueur de corrélation configurable. La seed est séparée en flux aléatoires indépendants
pour le désordre et pour la pluie.

Il n'y a pas d'angle de contact net dans cette représentation à film précurseur. Une étape
future devra calibrer \((W_0,\sigma_W,\ell_s)\) sur des angles de contact avançant et reculant
mesurés, sans injecter directement un modèle d'angle de contact de type ligne nette.

### Pluie ponctuelle

Pendant un pas \(\Delta t\), le nombre d'impacts suit

\[
N_{\mathrm{impacts}}\sim\operatorname{Poisson}(\Lambda\Delta t).
\]

Dans cette V1, `rain.rate` est l'intensité **totale sur le domaine** en impacts par unité de
temps sans dimension. Chaque position est uniforme et chaque volume est constant, lognormal
ou tiré dans une liste personnalisée avec probabilités optionnelles. Un noyau gaussien
périodique \(K_\sigma\) est normalisé sur la grille :

\[
\int_\Omega K_\sigma\,\mathrm dA=1,
\qquad
M_{\mathrm{apres}}-M_{\mathrm{avant}}=\eta v.
\]

L'impact est appliqué comme une impulsion après l'acceptation du pas déterministe. Cette
séparation garantit le volume injecté à l'arrondi numérique près et évite de tirer deux fois
un événement lorsqu'un pas est rejeté.

## Méthode numérique

- grille cartésienne uniforme et périodique ;
- dérivées pseudo-spectrales de Fourier 2D ;
- flux non linéaires construits en espace réel, puis divergence spectrale ;
- filtre des deux tiers configurable sur les flux non linéaires ;
- Euler semi-implicite de premier ordre ;
- opérateur raide de référence

  \[
  L_{\mathbf k}=-h_r^3\left(|\mathbf k|^4+B_n|\mathbf k|^2\right) ;
  \]

- surveillance de `min(h)` et rejet/réduction du pas si
  \(h<\delta(1-\varepsilon)\) ;
- aucun `maximum(h, delta)` silencieux ;
- diagnostic d'instabilité avec temps, pas, extrema, masse et variation de masse.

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
- identité \(\Pi(\delta)=0\) ;
- normalisation et volume exact d'un impact, y compris près des bords ;
- reproductibilité, moyenne nulle et variance unité du désordre ;
- cas simples de clusters et d'anisotropie.

La baseline 128 x 128 exécutée avec la seed `20260823` atteint \(t=0.02\) en 100 pas :
11 snapshots, 1 impact, 0 pas rejeté, \(h_{\min}=0.1199604\),
\(h_{\max}=0.2201299\). La masse passe de 48 à 48.0508696835 pour un volume injecté de
0.0508696835 ; le résidu absolu est \(2.4\times10^{-14}\). Ce résultat valide la mécanique
d'injection et la stabilité de cette courte exécution, mais ne constitue pas encore un
diagramme de régimes ni une calibration expérimentale.

## Observables

Pour le masque \(m=\mathbf 1_{h>\delta+h_{\mathrm{threshold}}}\), le code calcule la
fraction mouillée, le nombre et l'aire des clusters, la fraction occupée par le plus grand
cluster et une détection de traversée horizontale/verticale. Le facteur de structure est

\[
S(k_x,k_y)=\left|\widehat{h-\langle h\rangle}\right|^2,
\]

avec moyenne radiale, longueur d'onde dominante optionnelle et tenseur spectral

\[
Q_{ij}=\frac{\sum_{\mathbf k} k_i k_j S(\mathbf k)}
{\sum_{\mathbf k}|\mathbf k|^2S(\mathbf k)}.
\]

L'indice d'anisotropie provient de l'écart normalisé entre les deux valeurs propres de
\(Q\). **Limite connue :** l'étiquetage V1 des clusters utilise une connectivité 4-voisins
non périodique. Les objets traversant un bord peuvent donc être comptés séparément, même si
l'EDP est périodique.

## Balayages paramétriques

Le script impose des listes explicites et ne lance jamais implicitement des centaines de
runs. Exemple minimal :

```bash
uv run python scripts/parameter_sweep.py \
  --config configs/baseline.yaml \
  --gravity 0.0 0.35 --air 0.0 0.12 --rain-rate 10 20 \
  --w0 0.002 --sigma-w 0.0 0.2 --realizations 2
```

Chaque réalisation reçoit une seed distincte et un sous-dossier propre ; `summary.csv`
rassemble les observables finales.

## Hypothèses et limites

Le modèle suppose une approximation long-wave, de faibles pentes, un fluide newtonien
incompressible et une surface plane périodique. L'air n'est représenté que par une contrainte
tangentielle et, à terme, un champ de pression prescrit. Les impacts ne résolvent ni la
dynamique d'interface ni les éclaboussures.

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
injecté, champ de mouillabilité et configuration sérialisée.

## Feuille de route

- validations qualitatives dédiées : relaxation, coalescence, gravité, air et défaut local ;
- connectivité périodique des clusters ;
- SBDF2 puis ETDRK4 après consolidation des tests physiques ;
- calibration sur angles de contact dynamiques ;
- distribution expérimentale des tailles de pluie et efficacité
  \(\eta(We,Re,Oh,\theta)\) ;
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

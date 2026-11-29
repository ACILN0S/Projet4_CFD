# Plan de travail : 4 h pour préparer la présentation des Parties A et B

> Quatre blocs d'1 h, dans l'ordre. Objectif : pouvoir présenter A et B et répondre aux questions, en
> comprenant le code dans ses grandes lignes (pas ligne à ligne).

---

## Bloc 1 (1 h) — Le fil de la présentation

1. **`Doc/oral_parties_A_B.pdf`, partie 1** (discours), avec `Doc/presentation_parties_A_B.pptx` ouvert à côté.
   Lire diapo par diapo : ce qu'on montre, ce qu'on dit. (40 min)
2. **Les 4 idées à savoir redire sans notes** (20 min) :
   - **M1, projection** : prédire la vitesse sans pression → résoudre Poisson sur p → corriger pour que div u = 0.
   - **M2, ψ–ω** : transporter ω → résoudre Poisson sur ψ → en déduire u, v → ω de paroi par Thom.
   - **Δt** : limites de stabilité du cours ; à haut Re, c'est Δt ≤ 2ν (centré + Euler) qui impose ~10⁶ pas.
   - **Résultat principal** : M1 reste juste sur la grille de Ghia jusqu'à Re = 5000 ; M2 se dégrade plus vite
     (erreur de Thom en h√Re, vitesse sous le couvercle sous-estimée).

## Bloc 2 (1 h) — Le code, en survol

Ne lire que les fonctions qui portent la méthode. Pour chacune : repérer les étapes du bloc 1 dans le code.

| Fichier | Fonction | Ce qu'il faut savoir en dire |
|---|---|---|
| `cavity/projection.py` | `projection_step` (l. 37-73) | les 3 étapes de M1, chacune commentée avec sa section du cours |
| `cavity/psi_omega.py` | `psi_omega_step` (l. 63-86), `apply_thom_wall_vorticity` (l. 40-61) | les 4 étapes de M2 ; la formule de Thom |
| `cavity/common.py` | `solve_poisson` (l. 312) | gradient conjugué sans matrice ; Dirichlet pour ψ, Neumann (nœuds fantômes) pour p |
| `cavity/common.py` | `time_step` (l. 381), `march_to_steady` (l. 431) | choix de Δt ; arrêt quand le résidu ‖(fⁿ⁺¹ − fⁿ)/Δt‖ a baissé de 10³ |

Le reste (`laplacian`, `advection`, `kinetic_energy`, `lid_power`) : savoir seulement ce que chaque fonction calcule.

## Bloc 3 (1 h) — Les résultats, dans les notebooks

Les notebooks sont déjà exécutés. Ne pas relancer : parcourir les figures et les tableaux.

1. **`notebooks/A_Re100.ipynb`** (25 min) : ordre 2 du solveur de Poisson ; écoulement et K(t), P(t) ;
   accord avec Ghia ; convergence en maillage (M2 ordre 2, M1 ordre ≈ 1 à cause de Δt).
2. **`notebooks/B_sweep_Re.ipynb`** (35 min) : évolution des tourbillons avec Re ; tableau d'erreurs face à Ghia et
   Erturk ; loi P ∝ Re^(−1/2).

## Bloc 4 (1 h) — Les questions

1. **`Doc/oral_parties_A_B.pdf`, partie 2** (40 min) : lire chaque question, répondre à voix haute, puis comparer.
   Les plus probables :
   - Pourquoi M2 se dégrade plus vite que M1 ? Et le test de Woods ?
   - Qu'est-ce que la fausse solution de M2 à N = 64 ?
   - Pourquoi M1 converge seulement à l'ordre 1 en Partie A ? (sa solution dépend de Δt)
   - Ghia est-il fiable ? (2.7 % trop faible sur ψ_min à Re = 5000, d'après Erturk)
   - Pourquoi P dépend de N, et pourquoi la pente de P(Re) vaut −0.7 et pas −0.5 ?
2. **Faire une répétition chronométrée** avec un coéquipier qui pose les questions (20 min).

Pour aller plus loin sur une question précise seulement : `Doc/partie_A_limites.pdf` et `Doc/partie_B_limites.pdf`.

---

**Partie C** : pas encore faite. Si on t'en parle mercredi, dire ce qui est prévu : simuler au plus grand Re
qu'on peut se payer (~10⁴, coût justifié par Δt ≤ 2ν), vérifier si l'écoulement devient périodique
(Re_c ≈ 8000 dans la littérature), et tester la sensibilité à N, au schéma (centré / upwind) et à la méthode.

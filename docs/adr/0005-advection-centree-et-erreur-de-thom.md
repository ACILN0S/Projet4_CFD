# ADR 0005 — Advection centrée, et erreur de la formule de Thom en $h\sqrt{Re}$ (M2, Partie B)

- **Statut** : accepté (2026-11-28). Rédigé après coup pour expliquer deux choix déjà faits et leurs conséquences :
  l'advection est **centrée** (l'upwind ne sert que de contre-exemple), et la vorticité de paroi de M2 est donnée par **Thom**,
  dont l'erreur relative croît comme $h\sqrt{Re}$.
- **Code concerné** : `cavity/common.py` (`advection`, `laplacian`, `time_step`), `cavity/psi_omega.py`
  (`apply_thom_wall_vorticity`).
- **Liens** : ADR 0003 §1 (stabilité, analyse de von Neumann) ; `Doc/partie_B_limites.md` §2-§3 (fausse solution de M2,
  mesures, test de Woods).

## 1. Laplacien et advection : deux dérivées différentes, toutes deux centrées

- **Diffusion** $\nu\,\Delta u$ : dérivée **seconde**, approchée par le laplacien centré à 5 points, d'ordre 2 (cours §4.2.1) :
  $$\Delta u \approx \frac{u_{i+1,j} + u_{i-1,j} + u_{i,j+1} + u_{i,j-1} - 4u_{i,j}}{h^2}.$$
- **Advection** $u\,\partial_x u + v\,\partial_y u$ : dérivée **première**. Le laplacien ne peut pas servir ici : il faut une
  formule de dérivée première. La version centrée, d'ordre 2 (cours §2.2, éq. 2.9), est celle utilisée par défaut
  (`scheme="centered"`) :
  $$\partial_x u \approx \frac{u_{i+1} - u_{i-1}}{2h}.$$
- **Variante upwind** (décentrée amont, ordre 1, cours §5.6.2) : $\partial_x u \approx (u_i - u_{i-1})/h$ si $u > 0$. Elle
  n'est gardée que comme contre-exemple (choix « malheureux » de l'énoncé, §3 ci-dessous).

## 2. Pourquoi le centré + Euler impose $\Delta t \le 2\nu$

On applique l'analyse de von Neumann (cours §5.3.1.3) à l'advection pure $u_t + U u_x = 0$, avec Euler explicite et
le schéma centré, sur une onde $e^{ikx}$. Un pas multiplie l'amplitude par
$$G = 1 - i\,C\sin(kh), \qquad C = \frac{U\Delta t}{h}, \qquad |G|^2 = 1 + C^2\sin^2(kh) > 1.$$
Toute onde grossit, quel que soit $\Delta t$ : **le couple centré + Euler est instable sans viscosité**. La diffusion
($G$ diminué de $4Fo\sin^2(kh/2)$) peut compenser cette croissance si $C^2 \le 2Fo$ (cours §5.3.1.4), soit
$$\frac{U^2\Delta t^2}{h^2} \le \frac{2\nu\Delta t}{h^2} \iff \Delta t \le \frac{2\nu}{U^2}.$$
Avec $U = 1$, c'est $\Delta t \le 2\nu = 2/Re$. À haut $Re$, cette limite domine Fourier et la CFL (ADR 0003 §1) et
fixe le coût : environ $10^6$ pas à $Re = 5000$.

## 3. Pourquoi on ne passe pas à l'upwind

L'upwind est stable dès que $C \le 1$, mais son équation modifiée (cours §5.4.2) contient une diffusion artificielle
$$D = \tfrac12\,U h\,(1 - C).$$
À $N = 128$ et $Re = 5000$ : $D \approx 4\cdot10^{-3}$, soit environ **20 fois** $\nu = 2\cdot10^{-4}$. On simulerait un
écoulement à un $Re$ effectif de quelques centaines. Le centré est d'ordre 2 et n'ajoute pas de diffusion : on accepte
son coût ($\Delta t \le 2\nu$) pour avoir le bon $Re$.

## 4. L'erreur de Thom croît comme $h\sqrt{Re}$

On se place au couvercle ; $n$ est la distance à la paroi, vers l'intérieur ; le premier nœud intérieur est à $n = h$.

### 4.1 Erreur locale de la formule (développement de Taylor, exact)

Taylor de $\psi$ de la paroi au premier nœud (cours §2.1) :
$$\psi_1 = \psi_w + h\,\partial_n\psi + \frac{h^2}{2}\partial_n^2\psi + \frac{h^3}{6}\partial_n^3\psi + O(h^4).$$
À la paroi : $\psi_w = 0$ ; $\partial_n\psi = U$ (vitesse du couvercle, au signe près selon l'orientation) ; $\psi$ est
constant le long de la paroi, donc $\omega = -\Delta\psi = -\partial_n^2\psi$ ; en dérivant, $\partial_n^3\psi = -\partial_n\omega$.
D'où
$$\psi_1 = hU - \frac{h^2}{2}\,\omega_w - \frac{h^3}{6}\,\partial_n\omega + O(h^4).$$
Thom calcule $\omega_\text{Thom} = -2(\psi_1 - hU)/h^2$, donc
$$\boxed{\;\omega_\text{Thom} = \omega_w + \frac{h}{3}\,\partial_n\omega + O(h^2)\;}$$
L'erreur sur la vorticité de paroi vaut $e = \tfrac{h}{3}\,\partial_n\omega$. Elle est d'ordre 1 en $h$, et proportionnelle
au **gradient de vorticité à la paroi**.

### 4.2 Taille de ce gradient (couche limite, argument d'échelle)

Sous le couvercle, l'advection équilibre la diffusion sur une épaisseur $\delta$ (avec $L = U = 1$) :
$$\frac{U^2}{L} \sim \frac{\nu U}{\delta^2} \implies \delta \sim \sqrt{\frac{\nu L}{U}} = Re^{-1/2}.$$
La vitesse passe de $U$ à environ $0$ sur $\delta$, donc $\omega_w \sim U/\delta \sim \sqrt{Re}$ ; et $\omega$ varie d'un
ordre $\omega_w$ sur la même distance, donc $\partial_n\omega \sim \omega_w/\delta \sim Re$.

### 4.3 Conclusion

$$\frac{e}{\omega_w} \sim \frac{h}{3\,\delta} \sim \frac{h}{3}\sqrt{Re}.$$

- L'erreur relative de Thom est le rapport entre la maille et l'épaisseur de la couche limite.
- À $N$ fixé, elle croît comme $\sqrt{Re}$ ; à $Re$ fixé, elle décroît comme $h$.
- Thom n'est fiable que si $h \ll \delta$, c'est-à-dire $N \gg \sqrt{Re}$ : d'où le critère pratique $N \gtrsim 2\sqrt{Re}$.
- Le signe du déficit de vitesse (vitesse sous le couvercle trop faible) découle de la convexité du vrai profil :
  démonstration dans `Doc/partie_B_limites.md` §3.2.

**Démontré** : l'erreur locale (§4.1). **Argument d'échelle** : $\delta \sim Re^{-1/2}$ (§4.2). **Non démontré,
seulement mesuré** : la propagation de ce défaut local à tout l'écoulement (tourbillon principal trop faible).

## 5. Vérification sur nos calculs

- **Loi en $\sqrt{Re}$.** Déficit de vitesse de M2 au premier nœud sous le couvercle ($u(0.5, 0.953)$), $N = 128$, par
  rapport à Ghia : **−11 %** à $Re = 3200$, **−14 %** à $Re = 5000$. Rapport mesuré $14/11 \approx 1.27$ ; prévu
  $\sqrt{5000/3200} = 1.25$.
- **Fausse solution.** À $N = 64$, $Re = 3200$ : $h\sqrt{Re} = \sqrt{3200}/64 \approx 0.9$. L'erreur relative prévue est
  d'ordre 1 et M2 bascule vers une solution fausse ($\psi_\text{min} = -0.031$ au lieu de $-0.12$). À $N = 128$, le
  même produit vaut $0.44$ : M2 reste sur la bonne solution, dégradée.
- **Test de Woods** ($\omega_w = \tfrac32\,\omega_\text{Thom} - \tfrac12\,\omega_1$, erreur locale d'ordre 2) : supprime la
  fausse solution et divise l'erreur par environ 2 à $N = 128$, sans ramener M2 au niveau de M1
  (`Doc/partie_B_limites.md` §3.2). Thom explique donc environ la moitié du défaut de M2 à haut $Re$.

## 6. Décision

- **Advection centrée** dans les deux méthodes ; upwind seulement comme contre-exemple (Parties A et C).
- **Thom** reste la condition de paroi de M2 : c'est l'outil du cours (Taylor), et Woods diverge à $Re = 5000$, $N = 64$.
  On en tient compte dans l'analyse : **à haut $Re$, M2 n'est utilisable que si $N \gtrsim 2\sqrt{Re}$**, et M1 est la
  méthode de référence pour la Partie C.

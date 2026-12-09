# Qualification technique de landisR.succession.pnet 0.0.0.9022 (correctif packaging v21)

Source: candidat v19/v20, version 0.0.0.9022.
Aucune formule physiologique, parametre scientifique, RNG ou accumulation double du lot 02AB.2 n'est modifie.

Correctifs techniques:
- Conversion de 16 noms de headers `.hpp` en `.h`, avec mise a jour des directives `#include` (en-tetes presents dans `src/`, tests natifs internes).
- Suppression de `SystemRequirements: C++11`, obsolete dans R 4.6.
- Conservation de `Imports: Rcpp` et `LinkingTo: Rcpp`, ajout de `importFrom(Rcpp, evalCpp)` pour la declaration explicite de la dependance native.
- Resolution dynamique des deux fonctions sourceCpp dans `pnet_rng_candidate_trace()` depuis l'environnement appelant. Aucune integration native Rcpp installee n'est revendiquee.
- `utils::head` qualifie explicitement.
- Documentation Rd: `C#` et `\\dontrun` dans `\\examples` au lieu de `\\usage` pour la page generale des kernels.

Limites: 23/23 pour une cohorte isolee jusqu'en decembre 1720; aucune validation du RNG Core LANDIS-II apres 1651, des interactions entre cohortes ni du couplage CSR/landis_sim. Le R CMD check doit etre execute sur Windows; ses futurs resultats ne sont pas prejuges.

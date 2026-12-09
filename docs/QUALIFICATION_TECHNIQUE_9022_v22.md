# 0.0.0.9022, lot 02AB.2, correctif documentaire v22

Reference : paquet 0.0.0.9022 de qualification v21. Les 16 pages Rd relatives aux kernels Rcpp compilables uniquement par `Rcpp::sourceCpp()` comportaient des blocs `\usage` qui pouvaient etre interpretes comme des fonctions du namespace installe. Leurs signatures sont maintenant conservees dans une section de developpement, sans `\usage`.

Tous les fichiers C++ de `src/`, les bancs de tests, les fichiers R, DESCRIPTION, NAMESPACE, la physique, les parametres, la sommation double, le RNG et la representation des etats sont inchanges bit a bit par rapport a v21. Une verification `R CMD check` sur Windows est requise avant toute declaration `Status: OK`.

Portee des resultats scientifiques existants : lot 02AB.2, 23/23 pour une cohorte isolee (C# 1652-1720). Les simulations avec cohortes en concurrence a partir de 1721, l'ordre interne et RNG Core apres 1651 restent hors portee.

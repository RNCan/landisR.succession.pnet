# Candidat 0.0.0.9022 / PnET-Succession 4.0.1

Ce candidat integre uniquement la correction de sommation de gross_psn et net_psn : accumulateurs double, arrondis finaux float32. La variante experimentale v18.1 a produit 0 depassement des tolerances originales et une concordance de 828/828 bits avec C# pour chacune des deux variables, sur 1652-1720 (une cohorte isolee).

Les 26 autres colonnes de la trajectoire 1652-1999 sont restees inchangees.

Ce package n'a pas ete R CMD check ni installe; il est candidat, non publie.
La requalification 23/23 du lot 02AB.2 doit encore etre executee via le script v19.
Aucune equivalence RNG Core, multi-cohortes, CSR ou landis_sim n'est revendiquee.

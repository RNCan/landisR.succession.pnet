# Contrat architectural obligatoire : PnET est une extension de succession

- Nom du paquet : `landisR.succession.pnet`.
- Rôle dans `landis_sim()` : `succession`, **pas** `disturbance`.
- Exactement **une** extension de succession active : Biomass Succession **ou** PnET Succession.
- L'état forestier est unique et appartient à `landisR` (index/cohortes/cellules CSR). Le sidecar PnET contient uniquement des variables physiologiques alignées avec les identifiants de cohortes du CSR.
- Les changements de cohortes induits par Fire / Harvest / BDA passent par l'API du noyau, puis synchronisent sans copie du paysage les variables de la succession PnET.
- `pnet_read()` et `pnet_build()` construisent des paramètres, `pnet_extension()` raccordera les callbacks de succession, `pnet_step()` permettra des tests autonomes. Ces deux dernières fonctions ne sont PAS implémentées dans la version 0.0.0.9006.
- Ne pas activer PnET en parallèle de `landisR.succession.biomass`, ne pas réutiliser la logique de croissance de cette dernière et ne pas faire de mise à jour complète des matrices par cohorte.
- Le vrai contrat de `landis_extension()` et les méthodes de mise à jour CSR doivent être vérifiés dans la version actuellement qualifiée de `landisR` avant d'implémenter le hook. Ne pas inventer de signature.
- Checkpoints : conserver calendrier, états physiologiques, identifiants cohortes, ordre RNG et forçages.

## Jalons suivants

1. Mai du premier SpinUp : feuillage, carbone, PSN et transpiration active.
2. Une année complète, un site, comparaison mensuelle C# vs Rcpp.
3. SpinUp historique multicoho﻿rtes sur 400 cellules, état CSR unique.
4. Interface succession `pnet_extension()` / `pnet_step()`, puis perturbations.

## Lot 02J : frontiere numerique

- `pnet401_first_foliage_cpp()` traduit uniquement l'apparition des feuilles au premier mois de croissance (`Cohort.CalculatePhotosynthesis`, partie pre-photosynthese). Aucune physiologie annuelle autonome.
- `pnet401_first_active_carbon_closure_cpp()` applique le bilan C d'un mois. Il prend **NetPsn et MaintResp de LANDIS-II** en entree, et ne constitue PAS une prediction de la photosynthese.
- Le CSR appartient toujours uniquement a `landisR`; les tests actuels travaillent sur des vecteurs de cohortes du site diagnostique, pas sur une copie du paysage.
- `pnet_extension()` et `pnet_step()` restent a implementer apres verification du contrat reel de `landisR`.

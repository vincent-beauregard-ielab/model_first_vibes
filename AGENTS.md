# Model First Vibes

## Contexte

Atelier BiodiversiteQuebec / Laboratoire d'écologie intégrative sur la
modélisation des food webs (juin 2026 à l'Université de Sherbrooke). Dominique
Gravel a proposé deux objectifs pour cet atelier :

- **Scientifique** — développer un nouveau modèle global d'écosystème (Amérique
  du Nord d'abord), bâti sur l'Allometric Trophic Network model
  (Schneider et al. 2016, Delmas et al. 2025), spatialisé.
- **Technique** — explorer les outils IA pour piloter un gros projet de code
  collectif en une semaine.

Ce dépôt est **l'étape 2 du plan de Dominique** : un proof-of-concept où
Vincent et Dominique reprogramment ensemble un modèle de food web avec des
assistants de codage, en ~1 jour, pour :

1. Démontrer la faisabilité aux collaborateurs avant l'atelier ;
2. Établir un workflow IA-assisté qui pourra être étendu à l'ATN ;
3. Servir de base de discussion à la deuxième réunion en ligne (mai 2026).

## Objectif courant

Reproduire le **niche model** de Williams & Martinez 2000 (Nature 404:180–183,
*"Simple rules yield complex food webs"*).

**Inputs** :
- `S` : nombre d'espèces
- `C` : connectance dirigée (proportion de liens dans la matrice `S × S`)

**Output** : matrice d'interaction binaire `S × S` (prédateurs en lignes, proies
en colonnes : `A[i, j] = 1` si l'espèce `i` consomme l'espèce `j`).

**Critère de validation** : reproduire les **12 métriques sur 7 food webs
empiriques** (Tables 1 et 2 du papier) via simulation Monte Carlo
(1000 webs par cas, tolérance 3% sur le C réalisé).

Hors-scope pour l'instant : dynamique des populations, ATN, spatialisation,
traits. Ces extensions viendront après que ce POC soit consolidé.

## Stack technique

- Python 3.12, environnement géré via `uv`
- Dépendances volontairement minimales : `numpy`, `pyyaml`, `pandas`, `pytest`
- Pas de framework lourd — l'équipe est éco-informatique, pas dev pro ; tout
  doit pouvoir être lu et maintenu sans connaissance spécialisée.

```
src/niche_model/      # générateur + métriques
tests/                # pytest
data/                 # données empiriques externalisées (YAML)
scripts/              # CLI (reproduce.py)
experiments/NNN_*/    # synthèses + résultats par itération (voir ci-dessous)
context/              # PDF du papier, courriels de cadrage
```

## Workflow d'expérimentation

À **chaque itération significative** sur le modèle ou une simulation, créer un
dossier numéroté dans `experiments/` :

```
experiments/
└── NNN_short_name/
    ├── synthesis.md     ← obligatoire
    └── results*.csv     ← artefacts de la run, à côté de la synthèse
```

`synthesis.md` doit couvrir, dans cet ordre :

1. **Objectif de l'itération** — la question qu'on cherche à répondre, ce qui
   change par rapport à l'itération précédente.
2. **Décisions d'implémentation** — choix d'algorithmes, conventions,
   hypothèses prises lorsque le papier est ambigu.
3. **Protocole** — paramètres, seed, taille d'échantillon, commande exacte.
4. **Résultats** — chiffres clés, tables comparatives, écarts.
5. **Analyse et interprétation** — ce qui colle, ce qui ne colle pas,
   hypothèses sur les causes.
6. **Pistes / questions ouvertes** — à trancher dans la prochaine itération.

Numéroter les dossiers (`001_`, `002_`, …) pour préserver l'ordre chronologique
indépendamment de la date système. Le but : qu'un collaborateur (ou un futur
agent) puisse reconstituer notre raisonnement sans relire l'historique git.

## Conventions de travail (rappel)

- Réponses dans la langue du message (français ou anglais), code/commits en
  anglais.
- Ne pas committer ni pousser sans demande explicite.
- Workflow draft-first pour les issues GitHub.
- Privilégier les solutions simples et lisibles plutôt que puissantes mais
  opaques.

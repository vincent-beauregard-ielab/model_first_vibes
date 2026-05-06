On essaie de faire une simulation du modèle de niche. 

C'est quoi les outputs auxquels on s'attend? 
Le modèle de niche, juste pour ne pas qu'il y ait de complexité ou de confusion, c'est le modèle de niche pour les food web.
Alors, les données d'entrée sont très simples. C'est :
- le nombre d'espèces
- la connectance, c'est-à-dire la proportion de non-zéro dans ta matrice interaction
Puis la sortie est une matrice d'interaction entre tous tes prédateurs et les proies codés sous forme de zéro et de un.

Comment est-ce qu'on va être capable d'évaluer la qualité du modèle? Il y a douze métriques sur 7 food web qui sont incluses dans l'article qu'on devrait être capable de reproduire. 
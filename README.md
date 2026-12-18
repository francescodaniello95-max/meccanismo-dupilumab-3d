# Dupilumab: meccanismo d'azione in 3D

Modello 3D interattivo che spiega come dupilumab (Dupixent) blocca la segnalazione di IL-4 e IL-13 legandosi al recettore IL-4Rα.

A cura del **Dott. Francesco D'Aniello** · [studiotecnicodaniello.com](https://studiotecnicodaniello.com/) · [LinkedIn](https://www.linkedin.com/in/francesco-d-aniello-010b12154/)

## Come funziona

- Pagina unica (`index.html`), nessun passaggio di build.
- Alla prima apertura scarica le strutture cristallografiche dal Protein Data Bank (6WGL, 3BPL, 3BPO) e le conserva nel browser; a ogni visita le sovrappone nel browser e calcola contatti e ingombri sterici.
- Secondo braccio e Fc dell'anticorpo, chinasi JAK, STAT6 e DNA sono modelli basati su strutture reali (5DK3, 7T6F con AlphaFold, 4Y5W), già inclusi nella pagina.
  Si rigenerano con `strumenti/prepara_contesto.py`.
- `strumenti/controlli.py` ricalcola in modo indipendente i numeri mostrati (contatti, urti, area di interfaccia).
- Librerie da CDN: Three.js r128 (animazione) e 3Dmol.js 2.5.3 (visualizzatore atomico).
- Lingue: italiano e inglese (pulsante IT/EN, oppure `?lang=en` nell'indirizzo).

## Pubblicazione

Il repository è collegato a Netlify: ogni modifica caricata sul ramo `main` viene pubblicata automaticamente.

## Avvertenza

Contenuto a scopo divulgativo. Non sostituisce il Riassunto delle Caratteristiche del Prodotto né il parere del medico.

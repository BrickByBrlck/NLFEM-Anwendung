# Training: FEM von Grund auf

Hier übst du FEM Schritt für Schritt selbst, ohne Vorlage.
Jede Aufgabe ist eine eigene Datei. Die Aufgabe steht oben als Kommentar,
darunter schreibst du deinen Code. Am Ende jeder Datei steht ein kleiner
Check, der dir sagt, ob dein Ergebnis stimmt.

Starten aus dem Hauptordner `NLFEM-Anwendung`:

```
python3 training/aufgabe_04_federn_loesen.py
```

## Bisher gelernt (Aufgaben 1–3, im Chat)

- Feder zwischen zwei Knoten: Kraft = k * (u_rechts - u_links)
- Gleichgewicht an jedem Knoten -> Gleichungssystem
- Gleichungen sortieren -> K * u = F
  - Zeile i = Gleichung von Knoten i
  - Spalte j = Faktor vor u_j
  - Bekanntes (Kräfte) nach rechts, positive Diagonale
- Elementsteifigkeit einer Feder: k * [[1, -1], [-1, 1]]
- Assemblierung: kleine Elementmatrizen an die richtigen Stellen in K addieren

## Stand (09.12.2026)

- Aufgabe 4 fertig (K von Hand, mit numpy gelöst)
- Aufgabe 5 fertig (Assemblierung als Schleife mit np.ix_, Randbedingung)
- Aufgabe 6: Teil a fertig (kraft(u), tangente(u))

**Nächstes Mal:**
1. Ohne Unterlagen in 2–3 Sätzen erklären: Was ist Assemblierung?
   Warum streicht man Zeile/Spalte 0?
2. Newton-Raphson in kleinen Schritten (Aufgabe 6 b–d)

## Arbeitsweise (für Claude, wenn eine neue Sitzung startet)

- Kein Lückentext und keine fertigen Lösungen vorgeben. Eine Aufgabe pro
  Datei, oben die Aufgabe als Kommentar, unten ein automatischer Check.
- Kleine Schritte: erst eine Frage im Chat, dann ein Stück Code.
  Nicht mehrere neue Konzepte in einer Nachricht (bei Aufgabe 6 war es zu viel).
- Bei Fehlern sagen, WO der Fehler ist, aber selbst korrigieren lassen.
- Neue Begriffe immer an etwas Konkretes hängen (Federbild) und in der
  Vokabeltabelle unten ergänzen.
- Ergebnisse immer gegen eine bekannte/physikalische Lösung prüfen.
- Bisher gut verstanden: Slicing vs. np.ix_ (paarweise vs. alle Kombinationen).

## Vokabeln

| Begriff | Bedeutung |
|---|---|
| Knoten | Punkte, an denen Verschiebungen gesucht werden |
| Freiheitsgrad (DOF) | eine Unbekannte, z. B. u1 |
| Element | Verbindung zwischen Knoten, hier eine Feder |
| Elementsteifigkeitsmatrix k_e | kleine Matrix eines Elements |
| Steifigkeitsmatrix K | große Matrix des ganzen Systems |
| Lastvektor F | äußere Kräfte an den Knoten |
| Assemblierung | k_e in K hineinaddieren |
| Randbedingung | vorgegebene Verschiebung, z. B. Wand: u = 0 |
| dünnbesetzt (sparse) | K hat fast nur Nullen |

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

## Stand (16.12.2026)

- Aufgabe 4 fertig (K von Hand, mit numpy gelöst)
- Aufgabe 5 fertig (Assemblierung als Schleife mit np.ix_, Randbedingung)
- Aufgabe 6 fertig (Newton-Raphson für eine nichtlineare Feder, Schleife
  mit Abbruch bei abs(R) < 1e-10, 5 Schritte, u = 0.0771 mm, Warnung mit
  Merk-Variable gefunden = False, wenn nicht konvergiert)
- Aufgabe 7 fertig (f_int und K_T für die Federkette, mit np.ix_).
  K-Spalten als Gedankenexperiment verstanden (Knoten j um 1 verschieben,
  andere festhalten). Vorhersage: u1 = 0.0771, u2 = 0.1542.
- Aufgabe 8 fertig (Newton mit Vektoren, frei = [1, 2], Norm als Abbruch,
  5 Schritte; R[0] = -10 als Wandkraft/Lagerkraft selbst erklärt).
  Typische Fehler dabei: Funktion definiert aber nicht aufgerufen,
  Funktionsname K_T mit Matrix überschrieben, np.ix_([frei],[frei]).
- Aufgabe 9 fertig ★ (Lastschritte: 10 Stufen bis 100000 N, Stufe 1 braucht
  17 Schritte, danach 4–5; erste Kraft-Weg-Kurve geplottet). Verstanden:
  der Trick ist der gute Startwert, nicht die kleine Last; Steigung der
  Kurve = Tangente. Noch üben: steigend (1. Ableitung > 0) vs. steifer
  werdend (Steigung wächst). Liste vs. np.array (.append nur bei Listen).
- Aufgabe 10 begonnen. Aufgaben 11–20 und
  `newton_loeser.py` sind angelegt und mit einer Musterlösung getestet
  (Musterlösung liegt nicht im Repo).
- Wiederholung am 16.12.: Assemblierung erst mit „Randbedingungen anpassen“
  verwechselt, nach Erklärung verstanden (K[1,1] = k1 + k2 richtig).
  Fehler bei der Ausgabe: str + int, mit Kommas in print gelöst.

**Nächstes Mal:**
1. Ohne Unterlagen kurz erklären: Was macht ein Newton-Schritt, warum
   löst man nur für die freien Knoten, und wozu Lastschritte?
2. Aufgabe 10: eigener Newton-Löser in newton_loeser.py (Funktion als
   Argument, .copy(), Rückgabe mehrerer Werte).

## Lernpfad: 3D-FEM eines Windrads (festgelegt am 16.12.2026)

Ziel: Am Ende rechnet dein eigener Code ein vereinfachtes Windrad (Turm,
Gondel, 3 Blätter aus Blöcken) als 3D-Körper, nichtlinear, mit Newton und
Lastschritten, Ergebnis in ParaView. Tempo wie bei Aufgabe 4–6: lieber mehr
kleine Aufgaben als wenige große. ★ = Meilenstein mit sichtbarem Ergebnis.

**A. Nichtlinear in 1D**

| Nr | Thema | Prüfen gegen |
|---|---|---|
| 7 | Federkette: f_int und Tangentenmatrix | Handrechnung |
| 8 | Federkette: Newton mit Vektoren | Aufgabe 6 (jede Feder trägt F) |
| 9 ★ | Lastschritte, Kraft-Weg-Kurve plotten | Kurve aus Aufgabe 6 |
| 10 | Eigener Newton-Löser als Funktion in eigener Datei | Aufgaben 8 und 9 |

**B. Stäbe und Fachwerke**

| Nr | Thema | Prüfen gegen |
|---|---|---|
| 11 | Stab statt Feder: k = E·A/L, Spannung σ = N/A | Handrechnung |
| 12 | Schräger Stab in 2D: 2 Freiheitsgrade pro Knoten | Kräftezerlegung |
| 13 | Dreiecksfachwerk in 2D, verformt plotten | Knotengleichgewicht per Hand |
| 14 | Stab in 3D: 3 Freiheitsgrade pro Knoten | Aufgabe 12 in der Ebene |
| 15 ★ | Gittermast-Turm in 3D, Netz per Schleife | Lagerkräfte = Last |
| 16 | Nichtlineares Fachwerk: großes Durchbiegen | linear vs. nichtlinear |

**C. Vom Stab zum Körper**

| Nr | Thema | Prüfen gegen |
|---|---|---|
| 17 | Dehnung als Ableitung der Verschiebung (2D/3D) | bekanntes Feld |
| 18 | Hookesches Gesetz in 3D: Voigt, C (6x6), E, ν, Lamé | Zugversuch mit Querkontraktion |
| 19 | Von-Mises-Spannung und Hauptspannungen | einachsiger Zug |
| 20 | Ansatzfunktionen in 1D und für Dreiecke | Summe N = 1 |
| 21 | Ansatzfunktionen Tetraeder, Jacobi-Matrix | Volumen des Tetraeders |
| 22 | B-Matrix des Tetraeders | lineares Feld wird exakt abgebildet |

**D. Lineare 3D-FEM**

| Nr | Thema | Prüfen gegen |
|---|---|---|
| 23 | Tet4-Steifigkeit k_e (12x12) | Starrkörperbewegung gibt keine Kraft |
| 24 | Würfel aus Tetraedern, Assemblierung in 3D | Patch-Test |
| 25 | Dünnbesetzte Matrix mit scipy.sparse, Zeit messen | Ergebnis von 24 |
| 26 | Randbedingungen und Flächenlasten, 3D-Zugstab | σ = F/A |
| 27 ★ | Kragbalken, Export nach ParaView | Balkentheorie w = F·L³/(3·E·I) |
| 28 | Spannungen pro Element, von Mises farbig | Biegespannung per Hand |

**E. Windrad linear**

| Nr | Thema | Prüfen gegen |
|---|---|---|
| 29 | Baukasten: Quader-Netze zusammenfügen (Turm + Gondel) | Volumen, keine doppelten Knoten |
| 30 ★ | Windrad mit 3 Blättern, Eigengewicht + Windlast | Lagerkraft = Gesamtlast |

**F. Nichtlinear in 3D**

| Nr | Thema | Prüfen gegen |
|---|---|---|
| 31 | Deformationsgradient F | gedrehter Körper |
| 32 | Green-Lagrange-Dehnung E | Drehung: E = 0, lineare Dehnung nicht |
| 33 | Neo-Hooke: Energie und Spannung S | numerische Ableitung |
| 34 | Materialtangente | numerische Ableitung |
| 35 | Nichtlineares Tet4: innerer Kraftvektor | kleine Verformung = Aufgabe 23 |
| 36 | Nichtlineares Tet4: Tangente | Finite-Differenzen-Test |
| 37 | Nichtlinearer Kragbalken mit Lastschritten | linear vs. nichtlinear |
| 38 ★ | **Windrad nichtlinear** | alles zusammen, ParaView |

Hinweise:
- 21, 23, 33–36 entsprechen in FElix `shape_tet_lin_3D`, der
  Tet-Elementroutine und `mat_neo_Hooke_comp_3D_NLK`. Wer sie selbst
  gebaut hat, versteht den FElix-Code und später die Julia-Übersetzung.
- Tet4 ist bei Biegung zu steif („Locking“). Das sieht man in 27 am
  Vergleich mit der Balkentheorie. Bei den Blättern also fein vernetzen.
- Hilfsteile ohne FEM-Lerneffekt gibt es fertig (Würfel in Tetraeder
  zerlegen, VTK-Datei schreiben). Alles FEM-Wichtige selbst schreiben.
- Angelegt sind die Aufgaben bis 20 (alle mit Musterlösung getestet, auch
  mit Python 3.13/numpy 2 aus VS Code; Musterlösungen nicht im Repo). Die
  weiteren Dateien werden erstellt, wenn es so weit ist. Der Plan darf sich
  unterwegs ändern, wenn etwas zu schwer oder zu leicht ist.
- Aufgabe 16 braucht den fertigen newton_loeser.py aus Aufgabe 10. Sie
  rechnet mit Kunststoff (E = 3000), damit tol = 1e-10 erreichbar bleibt.
- Abweichungen: Aufgabe 15 Turm ohne Verjüngung; 17 hat einen Zusatzteil
  zur großen Drehung (Vorschau auf 32); 20 enthält die 1D-B-Matrix.
- Ab Aufgabe 10 benutzen alle Aufgaben `training/newton_loeser.py`
  (eigener Löser: newton(assemble, F_ext, u_start, frei) und lastschritte).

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
| Residuum R | Federkraft minus äußere Kraft; R = 0 heißt Gleichgewicht |
| Tangente dN/du | momentane Steifigkeit der Feder bei u |
| Newton-Schritt | du = -R / Tangente, dann u = u + du |
| quadratische Konvergenz | Anzahl richtiger Stellen verdoppelt sich ungefähr pro Schritt |

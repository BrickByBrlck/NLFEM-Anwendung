# Roadmap: FElix schneller machen

Stand: 11.10.2026. Rahmen: ca. 6 h pro Woche, Weg über Julia (mit dem Chef so
besprochen), Start bei den einfachen, in sich geschlossenen Teilen.

Alle Zeiträume und Faktoren sind Schätzungen. Gemessen ist bisher nur, was in
den `profileinfo*.txt` im FElix-Repo steht: 63–84 % der Laufzeit stecken in der
Assembly (Python-Schleife über Elemente und Gauss-Punkte), 8–36 % im linearen
Löser.

## Überblick

| Phase | Zeitraum | Ziel | Fertig, wenn |
|---|---|---|---|
| 0 Fundament | Okt–Nov 2026 | Q4 fertig, Julia läuft, Referenzdaten liegen vor | eigener Stab-Code läuft in Julia mit denselben Zahlen |
| 1 Kern | Dez 2026 – Feb 2027 | Material, Ansatzfunktionen, Element in Julia | alle drei stimmen auf 1e-10 mit Python überein |
| 2 Assembly | März–Mai 2027 | ganze Assembly-Schleife in Julia, erste Zeitmessung | `K_glob`, `r_glob` stimmen für ein echtes Netz, Faktor ist gemessen |
| 3 Löser | Sommer 2027 | ein komplettes Beispiel von Anfang bis Ende in Julia | Tabelle Python gegen Julia für einen ganzen Lauf |
| 4 Parallel und Kopplung | WS 2027/28 | mehrere Kerne nutzen, Anschluss an die Python-Skripte | ein MOR-Skript des Chefs nutzt den Julia-Kern |
| 5 Ausbau | ab 2028 | weitere Materialien und Elemente, MOR-Teile | nach Bedarf des Chefs |

## Vorab mit dem Chef klären

1. Welcher Lauf tut am meisten weh (Plastizität, Neo-Hooke, FE²)? Der bestimmt,
   welche Material- und Elementroutine zuerst drankommt.
2. Soll FElix langfristig ganz nach Julia, oder sollen die Python-Skripte einen
   Julia-Kern aufrufen?
3. Dürfen sich Schnittstellen ändern (History als Array statt Liste von Listen,
   `elem_disc` als fester Typ statt Dict)?

## Phase 0: Fundament (Okt–Nov 2026)

Tun:
- Projekt 3 in `NLFEM-Anwendung` fertig machen (`q4/material.py`,
  `tangent_stiffness`, Assembly, Netz, Löser).
- Julia installieren, VS Code mit Julia-Erweiterung einrichten.
- Den eigenen Stab-Code (`stab/`, `loeser/`) nach Julia übersetzen. Das ist die
  Generalprobe: Code, den du Zeile für Zeile kennst, mit bekannten Ergebnissen.
- Referenzdaten aus FElix abspeichern: für feste Eingaben die Ausgaben einer
  Materialroutine, einer Ansatzfunktion und einer Elementroutine als `.npz`.

Lernen:
- Julia-Grundlagen: Funktionen, Arrays (Index ab 1, spaltenweise gespeichert),
  Typen, Pakete (`Pkg`), Tests (`Test`), REPL.
- Im Julia-Handbuch die Kapitel „Noteworthy Differences from Python" und
  „Performance Tips".

Wie: nicht erst ein Tutorial durcharbeiten, sondern direkt den Stab-Code
übersetzen und beim Hängenbleiben nachschlagen.

## Phase 1: Kern in Julia (Dez 2026 – Feb 2027)

Tun (in dieser Reihenfolge, jeweils erst testen, dann weiter):
1. Eine Materialroutine (z. B. `mat_small_strain_plast_3D` oder
   `mat_neo_Hooke_comp_3D_NLK`, je nach Antwort auf Frage 1).
2. Eine Ansatzfunktion (`shape_tet_quad_3D` oder `shape_tet_lin_3D`).
3. Die passende Elementroutine.

Dabei gleich richtig machen statt eins zu eins kopieren:
- Einheitstensoren und elastisches `C` einmal bauen, nicht pro Gauss-Punkt.
- `inv` und `det` der Jacobi-Matrix nicht getrennt doppelt rechnen.

Lernen:
- Typstabilität (`@code_warntype`) und Allokationen (`@btime`, `@allocated`
  aus BenchmarkTools.jl). Das ist der Kern von schnellem Julia.
- StaticArrays.jl für 3×3-Tensoren und kleine Vektoren.
- Tensor- und Voigt-Schreibweise sicher ineinander umrechnen.

## Phase 2: Assembly (März–Mai 2027)

Tun:
- Schleife über alle Elemente in Julia, inklusive Einsortieren in die globale
  Matrix.
- `dNi_x` und `det_J` einmal pro Netz vorab ausrechnen und speichern.
- History-Variablen als Arrays `(n_elem, n_gp, ...)`.
- Dünn besetzte Matrix mit festem Besetzungsmuster: Muster einmal aufbauen,
  danach nur noch Werte überschreiben.
- Erste echte Zeitmessung gegen `assemble_mech_peri_option_sparse`.

Lernen:
- Sparse-Formate COO, CSR, CSC und das Paket `SparseArrays`.
- Profiling in Julia (`Profile`, Flamegraph in VS Code).

## Phase 3: Löser und ein ganzes Beispiel (Sommer 2027)

Tun:
- Newton-Schleife, Lastschritte und Randbedingungen für ein Beispiel aus
  `NLFElix/` in Julia.
- Löser vergleichen: Standard-LU, Cholesky bei symmetrischer Matrix, PARDISO.
- Symbolische Faktorisierung wiederverwenden, weil das Besetzungsmuster
  gleich bleibt.

Lernen:
- Direkte Löser: LU, Cholesky, Fill-in, Umordnung.
- Iterative Löser im Überblick: CG, Vorkonditionierer, wann sie sich lohnen.
- Amdahl: was der Löser übrig lässt, begrenzt den Gesamtgewinn.

## Phase 4: Parallelität und Kopplung (WS 2027/28)

Tun:
- Elementschleife mit Threads (`Threads.@threads`), ohne dass zwei Threads in
  denselben Speicher schreiben.
- Lastpfade und RVEs als getrennte Prozesse oder Cluster-Jobs.
- Je nach Antwort auf Frage 2: Julia-Kern aus Python aufrufen (`juliacall`)
  oder weitere Module übersetzen.

Lernen:
- Threads gegen Prozesse, Race Conditions, BLAS-Threads.
- Cluster-Grundlagen (SLURM, Job-Arrays).

## Phase 5: Ausbau (ab 2028)

- Weitere Materialien und Elemente über allgemeinen Code statt Kopien
  (Multiple Dispatch statt 20 fast gleicher Elementroutinen).
- Hyperreduktions-Assembly und andere MOR-Teile.
- Optional: automatische Ableitungen für Materialtangenten, GPU.

## Arbeitsweise bei 6 h pro Woche

- Zwei Blöcke à 3 h statt vieler kurzer.
- Jede Sitzung endet mit einem Commit, der gegen die Referenz geprüft ist, und
  drei Zeilen: was geht, was offen ist, was als Nächstes kommt.
- Erst messen, dann optimieren. Nie optimieren ohne Referenztest.
- Etwa einmal im Monat dem Chef kurz zeigen, was läuft und was gemessen ist.
- Theorie läuft nebenher weiter (NLFEM-Kurs: Neo-Hooke, Plastizität), immer
  kurz bevor du die jeweilige Routine übersetzt.

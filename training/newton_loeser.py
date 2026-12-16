"""
Dein eigener Newton-Löser (ab Aufgabe 10).

Regeln für diese Datei:
- Hier stehen NUR Funktionen. Keine Rechnung und kein print außerhalb
  einer Funktion, sonst läuft das bei jedem import mit (siehe Aufgabe 7).
  Ein print INNERHALB einer Funktion (z. B. die Warnung) ist okay.
- Die Funktionen wissen nichts über Federn, Stäbe oder Körper. Alles, was
  sie über das Bauteil wissen müssen, bekommen sie über assemble(u):
      f, K = assemble(u)     innerer Kraftvektor und Tangentenmatrix bei u

Benutzen in anderen Dateien im Ordner training:
    from newton_loeser import newton, lastschritte
"""
import numpy as np

# --- deine Funktionen ab hier (Aufgabe 10, Teil b und c) ---


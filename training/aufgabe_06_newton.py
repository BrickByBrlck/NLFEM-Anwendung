"""
Aufgabe 6: Eine nichtlineare Feder mit Newton-Raphson lösen

    Wand |──/\/\/\──●  → F
                    u

Bisher: Federkraft  N = k * u            (linear, gerade Linie)
Jetzt:  Federkraft  N = k * u + alpha * u**3
        -> Die Feder wird steifer, je weiter man sie zieht.

Gesucht: das u, bei dem die Federkraft gleich der äußeren Kraft ist:
        k * u + alpha * u**3 = F

Das kann man nicht mehr einfach mit np.linalg.solve lösen (u**3!).
Stattdessen: Newton-Raphson (Erklärung im Chat).

------------------------------------------------------------------------
Teil a) Schreib zwei Funktionen:
    def kraft(u):      gibt die Federkraft N(u) zurück
    def tangente(u):   gibt die Ableitung dN/du zurück
                       (= die "momentane Steifigkeit" der Feder)
    Test: kraft(0.1) sollte 15.0 sein, tangente(0.1) sollte 250.0 sein.

Teil b) Residuum: R(u) = kraft(u) - F
    Wenn R = 0 ist, ist die Feder im Gleichgewicht -> Lösung gefunden.
    Berechne und print R für u = 0.

Teil c) Newton-Schritt, 5-mal per Hand (Copy-Paste ist okay):
    Starte mit u = 0.0. Ein Schritt ist:
        R  = kraft(u) - F
        du = -R / tangente(u)
        u  = u + du
        print(u, R)
    Was passiert mit R von Schritt zu Schritt?

Teil d) Ersetz die 5 Kopien durch eine Schleife, die aufhört, wenn
    abs(R) < 1e-10 ist. Gib aus, wie viele Schritte gebraucht wurden.
    Tipp: for i in range(20): ... if abs(R) < 1e-10: break
------------------------------------------------------------------------
"""
import numpy as np

k = 100.0       # N/mm
alpha = 5000.0  # N/mm^3
F = 10.0        # N

# --- dein Code ab hier ---

def kraft(u):
    return k*u+alpha*u**3

def tangente(u):
    return k+3*alpha*u**2
print(kraft(0.1))
print(tangente(0.1))

def residuum(u):
    return kraft(u)-F
print(residuum(0))

gefunden=False
u=0.0
for i in range(20):
    R=residuum(u)
    if abs(R)<1e-10:
        print("Es wurden",i,"Schritte gebraucht")
        gefunden=True
        break
    
    du=-R/tangente(u)
    u=u+du
    
    print(u,R)
if not gefunden:
    print("Warnung: R ist nicht konvergiert")

# --- Check (nicht ändern) ---
try:
    R_check = k * u + alpha * u**3 - F
    if abs(R_check) < 1e-8:
        print(f"Richtig! u = {u:.6f} mm  (Federkraft = {k*u + alpha*u**3:.6f} N)")
        print(f"Zum Vergleich linear (alpha = 0): u = {F/k:.6f} mm")
    else:
        print(f"Noch nicht im Gleichgewicht. u = {u}, Residuum = {R_check}")
except NameError:
    print("Es gibt noch keine Variable u.")

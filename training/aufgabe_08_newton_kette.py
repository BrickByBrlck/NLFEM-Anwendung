"""
Aufgabe 8: Die Federkette mit Newton-Raphson lösen

Gleiche Kette wie in Aufgabe 7:

    Knoten:  0 (Wand)      1          2
             ●───Feder 1───●───Feder 2───●  → F = 10 N

Erwartet (deine Überlegung aus Aufgabe 7): u1 = 0.0771 mm, u2 = 0.1542 mm

Newton wie in Aufgabe 6, nur mit Vektoren und Matrizen:
    Aufgabe 6 (eine Zahl)          Aufgabe 8 (Vektor)
    R  = kraft(u) - F              R  = f_int(u) - F_ext
    du = -R / tangente(u)          K_T * du = -R    -> np.linalg.solve
    u  = u + du                    u  = u + du

------------------------------------------------------------------------
Teil a) Kopier kraft, tangente, f_int und K_T aus Aufgabe 7.
    Leg den äußeren Kraftvektor an: F_ext = np.array([0.0, 0.0, F])
    Berechne und print R = f_int(u) - F_ext für u = np.zeros(3).
    Erwartet: [0, 0, -10]. An Knoten 2 fehlen noch 10 N, wie in Aufgabe 6.

Teil b) Ein Newton-Schritt per Hand.
    Knoten 0 hängt an der Wand und darf sich nicht bewegen. Gelöst wird nur
    für die FREIEN Knoten (sonst ist K_T singulär, siehe Aufgabe 5):
        frei = [1, 2]
    Ein Newton-Schritt sind vier Zeilen:
        1. R ausrechnen (hast du schon aus Teil a)
        2. aus K_T(u) nur Zeilen und Spalten von frei nehmen  -> np.ix_
        3. du mit np.linalg.solve ausrechnen:
               links:  die kleine 2x2-Matrix aus Zeile 2
               rechts: -R, aber nur die Einträge von frei     -> R[frei]
        4. nur die freien Einträge von u erhöhen:  u[frei] += du
    Danach print(u).
    VORHER überlegen: Welches u erwartest du nach diesem ersten Schritt?
    Tipp: Im ersten Schritt tut Newton so, als wären beide Federn linear
    mit k = 100 (wie in Aufgabe 6, wo der erste Schritt u = 0.1 gab).

Teil c) Newton-Schleife mit Abbruch und Warnung.
    Ersetz den Hand-Schritt durch eine Schleife wie in Aufgabe 6:
        - höchstens 20 Durchläufe
        - in jedem Durchlauf zuerst R ausrechnen und prüfen, ob es klein
          genug ist. Neu: R ist ein Vektor, abs() geht nicht mehr.
          Die "Größe" eines Vektors misst man mit der Norm:
              np.linalg.norm(R[frei])      (= Wurzel aus R1² + R2²)
          Fertig, wenn die Norm < 1e-10 ist.
        - in jedem Durchlauf ausgeben: Schritt, u und die Norm
        - Anzahl der Schritte ausgeben, Warnung wie in Aufgabe 6, wenn
          Newton nicht konvergiert (gefunden = False vor der Schleife)
    Vergleich die Ausgabe mit Aufgabe 6. Was fällt dir auf?

Teil d) Nach der Schleife: print(R[0]).
    Im Gleichgewicht ist R[0] NICHT 0. Ist das ein Fehler?
    Was bedeutet die Zahl am Federbild? Tipp: Wer hält Knoten 0 fest?
------------------------------------------------------------------------
"""
import numpy as np

k = 100.0       # N/mm, beide Federn gleich
alpha = 5000.0  # N/mm^3, beide Federn gleich
F = 10.0        # N, zieht an Knoten 2
F_ext = np.array([0.0,0.0,F])
elemente = [(0, 1), (1, 2)]   # Feder 1: Knoten 0-1, Feder 2: Knoten 1-2
frei=np.array([1,2])
# --- dein Code ab hier ---
def kraft(d):
    return k*d+alpha*d**3

def tangente(d):
    return k+3*alpha*d**2

def f_int(u):
    ergebnis=np.zeros(3)
    for n1,n2 in elemente:
        d = u[n2] - u[n1]
        N = kraft(d)
        ergebnis[n1]-=N
        ergebnis[n2]+=N

    return ergebnis
def K_T(u): 
    K=np.zeros((3,3))
    for n1,n2 in elemente:
        d=u[n2]-u[n1]
        
        kt=tangente(d)*np.array([[1,-1],[-1,1]])
        K[np.ix_([n1,n2],[n1,n2])]+=kt
    return K
u=np.zeros(3)

def newton(u):
    R=f_int(u)-F_ext
    K_frei=K_T(u)[np.ix_(frei,frei)]
    du=np.linalg.solve(K_frei,-R[frei])
    u[frei]=u[frei]+du
    return u
gefunden=False
for i in range(20):
    
    R=f_int(u)-F_ext
    if np.linalg.norm(R[frei])<1e-10:
        print("R ist nach:",i,"Schritten konvergiert")
        gefunden=True
       
        break
    u=newton(u)
    print(u)
if not gefunden:
    print("R ist nicht konvergiert")
# --- Check (nicht ändern) ---
try:
    u_end = np.ravel(u)
    N1 = k * (u_end[1] - u_end[0]) + alpha * (u_end[1] - u_end[0])**3
    N2 = k * (u_end[2] - u_end[1]) + alpha * (u_end[2] - u_end[1])**3
    if abs(u_end[0]) < 1e-12 and abs(N1 - F) < 1e-8 and abs(N2 - F) < 1e-8:
        print(f"Teil c richtig! u = {u_end}")
        print(f"Kraft in Feder 1: {N1:.6f} N, in Feder 2: {N2:.6f} N")
        try:
            if abs(R[0] + F) < 1e-6:
                print(f"Teil d: R[0] = {R[0]:.6f} passt. "
                      "Kannst du erklären, was die Zahl bedeutet?")
        except NameError:
            pass
    elif np.allclose(u_end, [0.0, 0.1, 0.2]):
        print("Teil b richtig! u nach dem ersten Newton-Schritt =", u_end)
    else:
        print("u ist noch nicht die Lösung. Dein u =", u_end)
except NameError:
    print("Es gibt noch keine Variable u.")

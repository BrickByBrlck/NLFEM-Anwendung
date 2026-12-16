"""
Aufgabe 7: Kette aus nichtlinearen Federn: f_int und Tangentenmatrix

Hier kommen Aufgabe 5 (Assemblierung) und Aufgabe 6 (Newton) zusammen.
In dieser Aufgabe baust du die zwei Bausteine, in Aufgabe 8 dann Newton.

    Knoten:  0 (Wand)      1          2
             ●───Feder 1───●───Feder 2───●  → F

Beide Federn sind nichtlinear wie in Aufgabe 6:
        N = k * d + alpha * d**3
d ist die DEHNUNG der Feder, also wie viel länger sie geworden ist:
        d = u[rechter Knoten] - u[linker Knoten]
(In Aufgabe 6 war der linke Knoten die Wand, deshalb war dort d = u.)

u ist jetzt ein Vektor mit 3 Einträgen: u = [u0, u1, u2], u0 = 0 (Wand).

------------------------------------------------------------------------
Teil a) Übernimm kraft(d) und tangente(d) aus Aufgabe 6.
    (Nur der Name der Variablen ändert sich: d statt u.)

Teil b) Innerer Kraftvektor (Erklärung im Chat):
    def f_int(u):   gibt einen Vektor mit 3 Einträgen zurück
    Für jede Feder (n1, n2) in elemente:
        d = u[n2] - u[n1]
        N = kraft(d)
        an Knoten n1 kommt -N dazu, an Knoten n2 kommt +N dazu
    Test: f_int(np.array([0.0, 0.1, 0.2])) sollte [-15, 0, 15] sein.

Teil c) Tangentenmatrix:
    def K_T(u):     gibt eine 3x3-Matrix zurück
    Wie die Assemblierung in Aufgabe 5, aber für jede Feder (n1, n2):
        d  = u[n2] - u[n1]
        kt = tangente(d)            (statt eines festen k)
        kt * [[1,-1],[-1,1]] an die Stellen n1, n2 in K_T addieren
    Test: Bei u = [0, 0.1, 0.2] hat jede Feder kt = 250, also
        K_T = [[ 250, -250,    0],
               [-250,  500, -250],
               [   0, -250,  250]]

Die Newton-Schleife für die Kette kommt in Aufgabe 8.
------------------------------------------------------------------------
"""
import numpy as np

k = 100.0       # N/mm, beide Federn gleich
alpha = 5000.0  # N/mm^3, beide Federn gleich
F = 10.0        # N, zieht an Knoten 2

elemente = [(0, 1), (1, 2)]   # Feder 1: Knoten 0-1, Feder 2: Knoten 1-2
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

# --- Check (nicht ändern) ---
u_test = np.array([0.0, 0.1, 0.2])
try:
    ergebnis = np.ravel(f_int(u_test))
    if np.allclose(ergebnis, [-15.0, 0.0, 15.0]):
        print("Teil b richtig! f_int =", ergebnis)
    else:
        print("f_int stimmt noch nicht. Dein f_int =", ergebnis)
except NameError:
    print("Es gibt noch keine Funktion f_int.")

try:
    K_T_richtig = np.array([[250.0, -250.0, 0.0],
                            [-250.0, 500.0, -250.0],
                            [0.0, -250.0, 250.0]])
    if np.allclose(K_T(u_test), K_T_richtig):
        print("Teil c richtig! K_T stimmt.")
    else:
        print("K_T stimmt noch nicht. Dein K_T =\n", K_T(u_test))
except NameError:
    print("Es gibt noch keine Funktion K_T.")

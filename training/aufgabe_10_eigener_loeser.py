"""
Aufgabe 10: Dein eigener Newton-Löser zum Wiederverwenden

Bisher hast du die Newton-Schleife in jede Aufgabe kopiert. Ab jetzt steht
sie EINMAL in einer eigenen Datei, und alle späteren Aufgaben (Stäbe,
Fachwerke, 3D-Körper, Windrad) benutzen sie mit import:

    training/newton_loeser.py          nur Funktionen, wird importiert
    training/aufgabe_10_...py          diese Datei, benutzt den Löser

Der Trick: Der Löser muss nichts über Federn wissen. Er braucht nur eine
Funktion, die ihm zu einem u den inneren Kraftvektor und die
Tangentenmatrix liefert. Diese Funktion heißt assemble und wird dem
Löser als ARGUMENT übergeben (Erklärung im Chat).

------------------------------------------------------------------------
Teil a) Die Funktion assemble.
    Kopier kraft, tangente, f_int und K_T aus Aufgabe 8 hier hinein.
    Schreib dazu:
        def assemble(u):
            return f_int(u), K_T(u)
    Eine Funktion kann mehrere Werte zurückgeben. Man fängt sie so auf:
        f, K = assemble(np.array([0.0, 0.1, 0.2]))
    (Genau wie beim Auspacken in  for n1, n2 in elemente.)
    Test: f sollte [-15, 0, 15] sein.

Teil b) Die Funktion newton, in training/newton_loeser.py:
        def newton(assemble, F_ext, u_start, frei, tol=1e-10, max_iter=20):
    - tol=1e-10 heißt: Wenn man tol beim Aufruf weglässt, gilt 1e-10.
    - Erste Zeile:  u = u_start.copy()
      Warum .copy()? Überleg es dir, der Check unten testet es.
    - Dann deine Newton-Schleife aus Aufgabe 8, mit zwei Änderungen:
        * statt f_int(u) und K_T(u):   f, K = assemble(u)
        * statt 20 und 1e-10:          max_iter und tol
    - Warnung ausgeben, wenn Newton nicht konvergiert.
    - Letzte Zeile:  return u, schritte, gefunden
    Hier in dieser Datei benutzen:
        from newton_loeser import newton
        u, schritte, gefunden = newton(assemble, F_ext, np.zeros(3), frei)
    Achtung: assemble OHNE Klammern übergeben! Mit Klammern würdest du die
    Funktion sofort aufrufen und nur ihr Ergebnis übergeben.
    Ergebnis muss dasselbe sein wie in Aufgabe 8.

Teil c) Die Funktion lastschritte, auch in newton_loeser.py:
        def lastschritte(assemble, F_ext_max, u_start, frei, n_stufen):
    - die Stufen-Schleife aus Aufgabe 9; in jeder Stufe:
          F_ext = lam * F_ext_max
          u, schritte, gefunden = newton(assemble, F_ext, u, frei)
    - am Ende:  return lam_liste, u_liste
      (je ein Eintrag pro Stufe, ohne den Startpunkt 0;
       u_liste enthält in jedem Eintrag den ganzen Vektor u)
    Hier benutzen für F_max = 100000 N mit 10 Stufen.
    u2 bei voller Last muss dasselbe sein wie in Aufgabe 9.

Teil d) Die Belohnung: eine längere Kette, mit fast keinem neuen Code.
    5 Federn, jede anders. Jetzt stehen k und alpha mit in elemente:
        elemente5 = [(0, 1, 100.0, 5000.0),     # (n1, n2, k, alpha)
                     (1, 2, 200.0, 1000.0),
                     (2, 3,  50.0, 8000.0),
                     (3, 4, 150.0,    0.0),     # diese Feder ist linear
                     (4, 5, 100.0, 2000.0)]
    Kraft F = 50 N an Knoten 5, Knoten 0 an der Wand.
    - kraft und tangente bekommen k und alpha als zusätzliche Argumente:
          def kraft5(d, k, alpha):  ...
    - f_int5(u) und K_T5(u) für beliebig viele Knoten:
          np.zeros(len(u)) statt np.zeros(3)
          for n1, n2, k, alpha in elemente5:  ...
    - assemble5(u) wie in Teil a, dann mit DEINEM newton lösen.
    - Ergebnis in die Variable u_kette.
    VORHER überlegen: Mit welcher Kraft zieht jede der 5 Federn?
    Welche Feder dehnt sich am meisten, welche am wenigsten?

Hinweis für später: Im Projekt steht in loeser/newton_raphson.py die
Funktion solve(assemble_fn, u0, F_ext, free_dofs) noch als TODO. Das ist
fast genau deine Funktion newton aus Teil b.
------------------------------------------------------------------------
"""
import numpy as np

k = 100.0       # N/mm, beide Federn gleich (Teil a bis c)
alpha = 5000.0  # N/mm^3
F = 10.0        # N, an Knoten 2 (Teil b)
F_max = 100000.0  # N, an Knoten 2 (Teil c)

elemente = [(0, 1), (1, 2)]   # Kette aus Aufgabe 8
frei = [1, 2]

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
def assemble(u):
    return f_int(u),K_T(u)


# --- Check (nicht ändern) ---
# Teil a
try:
    f_a, K_a = assemble(np.array([0.0, 0.1, 0.2]))
    if np.allclose(np.ravel(f_a), [-15.0, 0.0, 15.0]) and np.allclose(
            K_a, [[250.0, -250.0, 0.0], [-250.0, 500.0, -250.0], [0.0, -250.0, 250.0]]):
        print("Teil a richtig! assemble liefert f_int und K_T.")
    else:
        print("assemble stimmt noch nicht. f =", f_a, "\nK =\n", K_a)
except NameError:
    print("Es gibt noch keine Funktion assemble (Teil a).")


# Test-Bauteil für Teil b und c: eine Feder wie in Aufgabe 6,
# Knoten 0 an der Wand, Knoten 1 frei. Lösung bei 10 N: u1 = 0.0770917
def _assemble_test(u):
    d = u[1] - u[0]
    N = 100.0 * d + 5000.0 * d**3
    kt = 100.0 + 15000.0 * d**2
    return np.array([-N, N]), kt * np.array([[1.0, -1.0], [-1.0, 1.0]])


_u_loesung = 0.07709169970592637

# Teil b
try:
    import newton_loeser
    _start = np.zeros(2)
    _u, _s, _g = newton_loeser.newton(_assemble_test, np.array([0.0, 10.0]), _start, [1])
    if not np.all(_start == 0.0):
        print("Achtung: newton verändert u_start von außen! "
              "Fehlt am Anfang u = u_start.copy()?")
    elif abs(_u[1] - _u_loesung) < 1e-8 and _g:
        print(f"Teil b richtig! Dein newton löst auch ein fremdes Bauteil "
              f"({_s} Schritte).")
    else:
        print("newton stimmt noch nicht. Test-Ergebnis:", _u, "gefunden =", _g)
except (ImportError, AttributeError):
    print("In newton_loeser.py gibt es noch keine Funktion newton (Teil b).")

# Teil c
try:
    import newton_loeser
    _lam, _ul = newton_loeser.lastschritte(_assemble_test, np.array([0.0, 10.0]),
                                           np.zeros(2), [1], 4)
    if len(_lam) != 4 or len(_ul) != 4:
        print("lastschritte: Bei 4 Stufen sollten beide Listen 4 Einträge haben. "
              f"Es sind {len(_lam)} und {len(_ul)}.")
    elif abs(_lam[-1] - 1.0) > 1e-12:
        print("lastschritte: Der letzte Lastfaktor sollte 1.0 sein, ist", _lam[-1])
    elif abs(_ul[0][1] - _ul[-1][1]) < 1e-12:
        print("lastschritte: Alle Einträge in u_liste sind gleich. "
              "Wird immer dasselbe Array gespeichert? (.copy())")
    elif abs(_ul[-1][1] - _u_loesung) < 1e-8:
        print("Teil c richtig! lastschritte funktioniert.")
    else:
        print("lastschritte stimmt noch nicht. Letztes u:", _ul[-1])
except (ImportError, AttributeError):
    print("In newton_loeser.py gibt es noch keine Funktion lastschritte (Teil c).")

# Teil d
try:
    _uk = np.ravel(u_kette)
    _el = [(0, 1, 100.0, 5000.0), (1, 2, 200.0, 1000.0), (2, 3, 50.0, 8000.0),
           (3, 4, 150.0, 0.0), (4, 5, 100.0, 2000.0)]
    _N = [kk * (_uk[b] - _uk[a]) + aa * (_uk[b] - _uk[a])**3 for a, b, kk, aa in _el]
    if len(_uk) == 6 and abs(_uk[0]) < 1e-12 and np.allclose(_N, 50.0, atol=1e-8):
        print(f"Teil d richtig! u_kette = {np.round(_uk, 5)}")
        print("Dehnungen der 5 Federn:", np.round(np.diff(_uk), 5))
    else:
        print("u_kette stimmt noch nicht. Kräfte in den Federn:", np.round(_N, 4))
except NameError:
    pass

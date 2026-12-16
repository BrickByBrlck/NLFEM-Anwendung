"""
Aufgabe 14: Stäbe in 3D

Das Windrad steht im Raum, also brauchen wir eine dritte Richtung z.
Gute Nachricht: Fast alles aus Aufgabe 12 und 13 bleibt gleich, es kommt
nur eine Zahl pro Knoten dazu.

                       2D (Aufgabe 12/13)      3D (jetzt)
    Knoten-Koordinaten  (x, y)                  (x, y, z)
    Freiheitsgrade      2 pro Knoten            3 pro Knoten
    Knoten n            2n, 2n+1                3n, 3n+1, 3n+2
    Richtung            (c, s)                  Einheitsvektor e (3 Einträge)
    k_e                 4x4                     6x6

------------------------------------------------------------------------
Teil a) Länge und Einheitsvektor in 3D.
    Stab von X1 = (0, 0, 0) nach X2 = (200, 300, 600).
        L_stab = np.linalg.norm(X2 - X1)
        e_stab = (X2 - X1) / L_stab    (Einheitsvektor: Länge 1, zeigt von
                                        Knoten 1 nach Knoten 2)
    VORHER per Hand: L_stab = Wurzel aus (200² + 300² + 600²) = ?
    (Eigene Namen, damit sie später in Teil d nicht überschrieben werden.)
    Variablen: L_stab, e_stab

Teil b) Elementsteifigkeit in 3D (6x6).
    Genau wie in Aufgabe 12, nur mit e statt (c, s):
        v   = [-e, e]    (6 Einträge: -ex, -ey, -ez, ex, ey, ez)
        k_e = E*A/L * np.outer(v, v)
    Tipp: np.concatenate([-e, e]) hängt zwei Vektoren aneinander.
    Schreib die Funktion  def k_stab_3d(X1, X2):
    Prüf selbst: k_e @ [1, 2, 3, 1, 2, 3] = ? (Der ganze Stab verschiebt
    sich, ohne länger zu werden.)

Teil c) Vergleich mit 2D.
    Leg den Stab aus Aufgabe 12 in die x-y-Ebene: (0,0,0) → (300,400,0).
    - k3 = k_stab_3d(...) für diesen Stab (6x6)
    - nimm daraus nur die Zeilen und Spalten von x und y (ohne z) heraus.
      Welche Nummern sind das? (Knoten 1: 0, 1, 2; Knoten 2: 3, 4, 5)
    - Ergebnis k3_ebene (4x4) muss k_e aus Aufgabe 12 sein.
    Frage: In k3 sind alle Zeilen und Spalten von z null. Was heißt das für
    einen Stab, der flach in der Ebene liegt, wenn man in z an ihm drückt?
    Variablen: k3, k3_ebene

Teil d) Ein Dreibein (wie ein Kamerastativ).
    Drei Stäbe stehen auf dem Boden und treffen sich oben in Knoten 3.

                    3 ● (0, 0, 2000)     ↓ F = 30000 N
                     /|\\
                    / | \\
                   /  |  \\
                0 ●   1●  ● 2           (am Boden, z = 0, fest)

    Die Fußpunkte liegen auf einem Kreis mit Radius 1000 mm (siehe knoten
    unten). Nur Knoten 3 ist frei.
    - Funktion  def dofs(n):  für 3 Freiheitsgrade pro Knoten
    - K (12x12) assemblieren, wie in Aufgabe 13
    - frei = die drei Freiheitsgrade von Knoten 3
    - F_ext: F nach unten (negatives z) an Knoten 3
    - lösen -> u (12 Einträge)
    - Stabkräfte in N_liste (Verlängerung = e · (u2 - u1), dann E*A/L * ...)
    VORHER per Hand: Jeder Stab trägt wegen der Symmetrie ein Drittel der
    Last in z-Richtung. Wie groß ist dann die Kraft IM Stab? (Tipp: Der
    Stab steht schräg, nur der z-Anteil von e trägt nach oben.)
    Variablen: K, frei, u, N_liste
------------------------------------------------------------------------
"""
import numpy as np

E = 210000.0   # N/mm²
A = 200.0      # mm²
F = 30000.0    # N

# Dreibein für Teil d
_w = np.radians([90.0, 210.0, 330.0])
knoten = np.array([[1000.0 * np.cos(_w[0]), 1000.0 * np.sin(_w[0]), 0.0],
                   [1000.0 * np.cos(_w[1]), 1000.0 * np.sin(_w[1]), 0.0],
                   [1000.0 * np.cos(_w[2]), 1000.0 * np.sin(_w[2]), 0.0],
                   [0.0, 0.0, 2000.0]])
staebe = [(0, 3), (1, 3), (2, 3)]

# --- dein Code ab hier ---



# --- Check (nicht ändern) ---
def _k3_ref(X1, X2):
    _L = np.linalg.norm(X2 - X1)
    _e = (X2 - X1) / _L
    _vv = np.concatenate([-_e, _e])
    return E * A / _L * np.outer(_vv, _vv)


# Teil a
try:
    if abs(L_stab - 700.0) > 1e-9:
        print(f"L_stab stimmt noch nicht: {float(L_stab)}")
    elif np.allclose(np.ravel(e_stab), [2 / 7, 3 / 7, 6 / 7]):
        print("Teil a richtig! L = 700 mm, e = (2/7, 3/7, 6/7)")
    else:
        print("L_stab stimmt, e_stab noch nicht:", np.ravel(e_stab))
except NameError:
    print("Es gibt noch keine Variablen L_stab und e_stab (Teil a).")

# Teil b
try:
    _P1, _P2 = np.array([0.0, 0.0, 0.0]), np.array([200.0, 300.0, 600.0])
    _Q1, _Q2 = np.array([100.0, -50.0, 20.0]), np.array([100.0, 950.0, 20.0])
    _k = np.array(k_stab_3d(_P1, _P2))
    if _k.shape != (6, 6):
        print(f"k_stab_3d sollte 6x6 liefern, liefert {_k.shape}.")
    elif not np.allclose(_k, _k3_ref(_P1, _P2)):
        print("k_stab_3d stimmt noch nicht für den Stab aus Teil a.")
    elif not np.allclose(np.array(k_stab_3d(_Q1, _Q2)), _k3_ref(_Q1, _Q2)):
        print("k_stab_3d stimmt für den Stab aus Teil a, aber nicht für einen "
              "anderen. Rechnest du L und e in der Funktion aus X1 und X2 aus?")
    else:
        print("Teil b richtig! k_e (6x6) stimmt, auch für andere Stäbe.")
except NameError:
    print("Es gibt noch keine Funktion k_stab_3d (Teil b).")

# Teil c
try:
    _v2 = np.array([-0.6, -0.8, 0.6, 0.8])
    _k2 = E * A / 500.0 * np.outer(_v2, _v2)
    if np.array(k3_ebene).shape != (4, 4):
        print("k3_ebene sollte 4x4 sein.")
    elif np.allclose(k3_ebene, _k2):
        print("Teil c richtig! In der Ebene ist der 3D-Stab genau der 2D-Stab.")
    else:
        print("k3_ebene stimmt noch nicht. Hast du die Nummern [0, 1, 3, 4] "
              "genommen (ohne die z-Nummern 2 und 5)?")
except NameError:
    print("Es gibt noch keine Variablen k3 und k3_ebene (Teil c).")

# Teil d
try:
    _K_r = np.zeros((12, 12))
    for _a, _b in staebe:
        _d = [3 * _a, 3 * _a + 1, 3 * _a + 2, 3 * _b, 3 * _b + 1, 3 * _b + 2]
        _K_r[np.ix_(_d, _d)] += _k3_ref(knoten[_a], knoten[_b])
    _Lst = np.sqrt(1000.0**2 + 2000.0**2)
    _N_r = -(F / 3) * _Lst / 2000.0
    _K = np.array(K)
    if _K.shape != (12, 12):
        print(f"K sollte 12x12 sein (3 Freiheitsgrade x 4 Knoten), ist {_K.shape}.")
    elif not np.allclose(_K, _K_r):
        print("K stimmt noch nicht. Prüf dofs(n) = [3n, 3n+1, 3n+2].")
    elif sorted(int(i) for i in frei) != [9, 10, 11]:
        print(f"frei = {list(frei)} stimmt noch nicht. Welche Nummern hat Knoten 3?")
    else:
        _u = np.ravel(u)
        _ok_u = (len(_u) == 12 and abs(_u[11] - (-F / (3 * E * A / _Lst * (2000 / _Lst)**2)))
                 < 1e-9 and np.allclose(_u[:9], 0.0) and np.allclose(_u[9:11], 0.0))
        if not _ok_u:
            print("K und frei stimmen, u noch nicht. Dein u[9:12] =", np.round(_u[9:12], 5))
        else:
            _N = np.ravel(N_liste)
            if np.allclose(_N, _N_r):
                print(f"Teil d richtig! Knoten 3 senkt sich um {-_u[11]:.4f} mm.")
                print(f"    Jeder Stab: N = {_N_r:.1f} N (Druck), mehr als F/3 = "
                      f"{F / 3:.0f} N, weil er schräg steht.")
            elif np.allclose(_N, -_N_r):
                print("u stimmt, bei N_liste ist das Vorzeichen falsch. Druck = negativ.")
            else:
                print("u stimmt, N_liste noch nicht:", np.round(_N, 1))
except NameError:
    print("Es gibt noch keine Variablen K, frei, u, N_liste (Teil d).")

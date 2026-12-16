"""
Aufgabe 12: Ein schräger Stab in 2D

Bisher lagen alle Federn und Stäbe auf einer Linie. Jetzt steht ein Stab
schräg in der Ebene. Damit ändert sich zweierlei:

1. Jeder Knoten kann sich in x UND in y bewegen: 2 Freiheitsgrade pro Knoten.
   Die Verschiebungen eines Stabs stehen deshalb in einem Vektor mit 4 Einträgen:
        u = [u1x, u1y, u2x, u2y]
2. Der Stab merkt nur den Teil der Verschiebung, der in SEINER Richtung liegt.

         y
         ↑            ● Knoten 2 (300, 400)
         |          /
         |        /
         |      /     Stab, L = ?
         |    /
         |  /
         ●───────────────→ x
    Knoten 1 (0, 0)

------------------------------------------------------------------------
Teil a) Länge und Richtung.
    Rechne aus:
        L  = Länge des Stabs (Pythagoras, oder np.linalg.norm(X2 - X1))
        c  = cos des Winkels zur x-Achse = (x2 - x1) / L
        s  = sin des Winkels             = (y2 - y1) / L
    (c, s) ist der EINHEITSVEKTOR in Stabrichtung: ein Pfeil der Länge 1,
    der vom Knoten 1 zum Knoten 2 zeigt.
    VORHER per Hand: L, c und s für (0,0) → (300,400). Kennst du das Dreieck?
    Variablen: L, c, s

Teil b) Wie viel länger wird der Stab? (Erklärung im Chat)
    Bei kleinen Verschiebungen zählt nur der Anteil in Stabrichtung:
        Verlängerung = c * (u2x - u1x) + s * (u2y - u1y)
    Schreib eine Funktion
        def verlaengerung(u):      u = [u1x, u1y, u2x, u2y]
    Teste sie selbst mit drei Fällen und überleg VORHER, was rauskommen muss:
        1. Knoten 2 wandert 1 mm nach rechts:       u = [0, 0, 1, 0]
        2. beide Knoten wandern 1 mm nach oben:     u = [0, 1, 0, 1]
        3. Knoten 2 wandert quer zum Stab:          u = [0, 0, -0.8, 0.6]
    Fall 3: Warum ist das Ergebnis 0? Zeichne den Stab und den Pfeil.

Teil c) Die Elementsteifigkeitsmatrix (4x4).
    Kraft im Stab:  N = E*A/L * Verlängerung
    Die Kraft zeigt in Stabrichtung, an Knoten 1 nach innen, an Knoten 2
    nach außen. Als Knotenkräfte (4 Einträge):
        f = N * [-c, -s, c, s]
    Setzt man beides zusammen, steht da f = k_e @ u mit
        v   = np.array([-c, -s, c, s])
        k_e = E*A/L * np.outer(v, v)      (np.outer: jeder mit jedem
                                           multipliziert, ergibt 4x4)
    Schreib eine Funktion  def k_stab_2d(X1, X2):  die k_e für einen Stab
    von Punkt X1 nach Punkt X2 zurückgibt. (Du brauchst darin L, c, s aus
    Teil a, aber für beliebige Punkte.)
    Prüf: Was ist k_e @ [1, 0, 1, 0]? (Der ganze Stab wandert nach rechts.)

Teil d) Kräftezerlegung.
    Knoten 2 wird um u = [0, 0, 0.3, 0.4] verschoben.
    - f = k_e @ u ausrechnen (4 Knotenkräfte)
    - die Stabkraft N aus den zwei Kräften an Knoten 2 zurückrechnen:
          N = Länge des Kraftpfeils = Wurzel aus (f2x² + f2y²)
    - zum Vergleich: N_formel = E*A/L * verlaengerung(u)
    Beide müssen gleich sein. Und f2x / f2y = c / s: warum?
    Variablen: f, N, N_formel
------------------------------------------------------------------------
"""
import numpy as np

E = 210000.0   # N/mm²
A = 100.0      # mm²

X1 = np.array([0.0, 0.0])       # Knoten 1, Koordinaten in mm
X2 = np.array([300.0, 400.0])   # Knoten 2

# --- dein Code ab hier ---



# --- Check (nicht ändern) ---
_L, _c, _s = 500.0, 0.6, 0.8
_v = np.array([-_c, -_s, _c, _s])
_k_r = E * A / _L * np.outer(_v, _v)

# Teil a
try:
    if abs(L - _L) > 1e-9:
        print(f"L stimmt noch nicht: {float(L)}. Tipp: 3-4-5-Dreieck.")
    elif abs(c - _c) < 1e-12 and abs(s - _s) < 1e-12:
        print("Teil a richtig! L = 500 mm, c = 0.6, s = 0.8")
    elif abs(c - _s) < 1e-12 and abs(s - _c) < 1e-12:
        print("c und s sind vertauscht. c gehört zur x-Richtung.")
    else:
        print(f"L stimmt, c und s noch nicht: c = {float(c)}, s = {float(s)}")
except NameError:
    print("Es gibt noch keine Variablen L, c, s (Teil a).")

# Teil b
try:
    _faelle = [([0, 0, 1, 0], 0.6), ([0, 1, 0, 1], 0.0), ([0, 0, -0.8, 0.6], 0.0),
               ([0, 0, 0.3, 0.4], 0.5)]
    _ok = True
    for _uu, _soll in _faelle:
        _ist = float(verlaengerung(np.array(_uu, dtype=float)))
        if abs(_ist - _soll) > 1e-12:
            print(f"verlaengerung({_uu}) gibt {_ist:.4g}, richtig wäre {_soll}. "
                  "Achte auf die Reihenfolge [u1x, u1y, u2x, u2y] und auf c und s.")
            _ok = False
            break
    if _ok:
        print("Teil b richtig! Quer zum Stab gibt es keine Verlängerung.")
except NameError:
    print("Es gibt noch keine Funktion verlaengerung (Teil b).")

# Teil c
try:
    _k = np.array(k_stab_2d(X1, X2))
    _k_flach = np.array(k_stab_2d(np.array([0.0, 0.0]), np.array([500.0, 0.0])))
    _k_flach_r = E * A / 500.0 * np.outer([-1, 0, 1, 0], [-1, 0, 1, 0])
    if _k.shape != (4, 4):
        print(f"k_stab_2d sollte eine 4x4-Matrix liefern, liefert aber {_k.shape}.")
    elif np.allclose(_k, _k_r) and np.allclose(_k_flach, _k_flach_r):
        print("Teil c richtig! k_e stimmt, auch für einen anderen Stab.")
    elif np.allclose(_k, _k_r):
        print("k_e stimmt für diesen Stab, aber nicht für einen waagerechten von "
              "(0,0) nach (500,0). Rechnest du L, c, s in der Funktion aus X1, X2 "
              "aus, oder nimmst du die Werte aus Teil a?")
    elif np.allclose(_k, _k_r / (E * A / _L)):
        print("k_e hat die richtige Form, aber der Faktor E*A/L fehlt.")
    else:
        print("k_e stimmt noch nicht. Dein k_e =\n", np.round(_k, 1))
except NameError:
    print("Es gibt noch keine Funktion k_stab_2d (Teil c).")

# Teil d
try:
    _f_r = _k_r @ np.array([0.0, 0.0, 0.3, 0.4])
    _N_r = E * A / _L * 0.5
    if not np.allclose(np.ravel(f), _f_r):
        print("f stimmt noch nicht. Dein f =", np.round(np.ravel(f), 1))
    elif abs(N - _N_r) > 1e-6 or abs(N_formel - _N_r) > 1e-6:
        print(f"f stimmt. N = {float(N):.1f}, N_formel = {float(N_formel):.1f}, "
              f"erwartet beide {_N_r:.1f}.")
    else:
        print(f"Teil d richtig! N = {_N_r:.0f} N. Die Kraft an Knoten 2 ist "
              f"({_f_r[2]:.0f}, {_f_r[3]:.0f}) N und zeigt genau in Stabrichtung.")
except NameError:
    print("Es gibt noch keine Variablen f, N, N_formel (Teil d).")

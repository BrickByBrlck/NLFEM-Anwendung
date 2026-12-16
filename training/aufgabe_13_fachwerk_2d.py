"""
Aufgabe 13: Ein Dreiecksfachwerk in 2D

Dein erstes echtes Tragwerk: drei Stäbe, die eine Last tragen.

                    ● 2  (2000, 1500)
                   /|\\
                  / ↓ \\     F = 30000 N nach unten
        Stab 1   /     \\   Stab 2
                /       \\
     (0, 0)  0 ●─────────● 1  (4000, 0)
              △  Stab 0  ○
        Festlager        Loslager
        (x und y fest)   (nur y fest, darf nach links/rechts rollen)

Alle Stäbe: E = 210000 N/mm², A = 500 mm²

------------------------------------------------------------------------
Teil a) Freiheitsgrade nummerieren (Erklärung im Chat).
    Jeder Knoten hat 2 Freiheitsgrade (x und y). Im großen Vektor u stehen
    sie hintereinander:
        u = [u0x, u0y, u1x, u1y, u2x, u2y]
    Knoten n hat also die Plätze 2*n (für x) und 2*n + 1 (für y).
    Schreib eine Funktion  def dofs(n):  die diese zwei Nummern als Liste
    zurückgibt.  (DOF = degree of freedom = Freiheitsgrad)
    Test selbst: dofs(2) sollte [4, 5] sein.

Teil b) K assemblieren (6x6).
    Kopier k_stab_2d(X1, X2) aus Aufgabe 12.
    Für jeden Stab (n1, n2):
        - k_e = k_stab_2d(knoten[n1], knoten[n2])        (4x4)
        - die 4 Nummern des Stabs: dofs(n1) + dofs(n2)   (+ hängt Listen
                                                          aneinander)
        - k_e an diese Stellen in K addieren, mit np.ix_ wie immer
    Variable: K

Teil c) Lager (Erklärung im Chat).
    Das Festlager hält Knoten 0 in x und y fest, das Loslager hält Knoten 1
    nur in y fest. Welche Freiheitsgrade sind dann noch FREI?
    Schreib sie in die Liste frei.
    Frage: Warum braucht man in 2D genau 3 festgehaltene Freiheitsgrade?
    Tipp: Wie viele Arten gibt es, ein Blatt Papier auf dem Tisch zu
    bewegen, ohne es zu verbiegen?
    Variable: frei

Teil d) Lösen.
    - F_ext: 6 Einträge, die Kraft F nach unten am richtigen Platz
      (nach unten = negatives y)
    - u = np.zeros(6), dann lösen wie in Aufgabe 8, nur linear:
      u[frei] = np.linalg.solve(...)
    Variablen: F_ext, u

Teil e) Stabkräfte.
    Für jeden Stab: Verlängerung wie in Aufgabe 12 (mit c und s DIESES
    Stabs), dann N = E*A/L * Verlängerung.
    Speichere die drei Kräfte in N_liste, in derselben Reihenfolge wie
    staebe. Positiv = Zug (Stab wird länger), negativ = Druck.
    VORHER per Hand mit dem Knotengleichgewicht an Knoten 2 und an Knoten 1:
        - Welche Stäbe werden gedrückt, welcher gezogen?
        - Wie groß sind die Kräfte? (Tipp: 3-4-5-Dreiecke, sin = 0.6, cos = 0.8)
    Variable: N_liste

Teil f) Lagerkräfte.
    Wie R[0] in Aufgabe 8: R = K @ u - F_ext
    An den freien Freiheitsgraden ist R jetzt 0, an den festen steht die
    Kraft, mit der das Lager hält.
    VORHER per Hand: Wie verteilt sich F auf die zwei Lager?
    Variable: R

Teil g) Verformt zeichnen (Erklärung im Chat).
    Die Funktion zeichne_fachwerk_2d steht fertig oben in dieser Datei.
    Ruf sie auf:
        zeichne_fachwerk_2d(knoten, staebe, u, faktor=200, N_liste=N_liste)
    faktor = 200 heißt: Die Verschiebungen werden 200-mal größer
    gezeichnet, sonst sieht man nichts. Rot = Zug, blau = Druck.
    Frage: Passt das Bild zu deinen Zug- und Druckstäben?
    (Der Check unten läuft erst, wenn du das Fenster schließt.)
------------------------------------------------------------------------
"""
import numpy as np

E = 210000.0   # N/mm²
A = 500.0      # mm²
F = 30000.0    # N, nach unten an Knoten 2

knoten = np.array([[0.0, 0.0],        # Knoten 0
                   [4000.0, 0.0],     # Knoten 1
                   [2000.0, 1500.0]]) # Knoten 2
staebe = [(0, 1), (0, 2), (1, 2)]     # Stab 0, Stab 1, Stab 2


def zeichne_fachwerk_2d(knoten, staebe, u, faktor=1.0, N_liste=None):
    """Zeichnet das Fachwerk unverformt (grau) und verformt (farbig).
    Werkzeug, nicht verändern nötig."""
    import matplotlib.pyplot as plt
    u = np.ravel(u)
    x_neu = knoten + faktor * u.reshape(-1, 2)
    fig, ax = plt.subplots()
    for i, (a, b) in enumerate(staebe):
        ax.plot(knoten[[a, b], 0], knoten[[a, b], 1], "--", color="lightgray")
        farbe = "black"
        if N_liste is not None:
            farbe = "tab:red" if N_liste[i] > 0 else "tab:blue"
        ax.plot(x_neu[[a, b], 0], x_neu[[a, b], 1], "-", color=farbe, linewidth=3)
    for n, (x, y) in enumerate(x_neu):
        ax.plot(x, y, "ko")
        ax.annotate(str(n), (x, y), textcoords="offset points", xytext=(6, 6))
    ax.set_aspect("equal")
    ax.set_title(f"Fachwerk, Verschiebungen {faktor:g}-fach überhöht"
                 + ("\nrot = Zug, blau = Druck" if N_liste is not None else ""))
    ax.set_xlabel("x [mm]")
    ax.set_ylabel("y [mm]")
    plt.show()


# --- dein Code ab hier ---



# --- Check (nicht ändern) ---
def _k_ref(X1, X2):
    _L = np.linalg.norm(X2 - X1)
    _cc, _ss = (X2 - X1) / _L
    _vv = np.array([-_cc, -_ss, _cc, _ss])
    return E * A / _L * np.outer(_vv, _vv)


_K_r = np.zeros((6, 6))
for _a, _b in staebe:
    _d = [2 * _a, 2 * _a + 1, 2 * _b, 2 * _b + 1]
    _K_r[np.ix_(_d, _d)] += _k_ref(knoten[_a], knoten[_b])
_frei_r = [2, 4, 5]
_F_r = np.zeros(6)
_F_r[5] = -F
_u_r = np.zeros(6)
_u_r[_frei_r] = np.linalg.solve(_K_r[np.ix_(_frei_r, _frei_r)], _F_r[_frei_r])
_N_r = np.array([20000.0, -25000.0, -25000.0])

# Teil a
try:
    if list(dofs(0)) == [0, 1] and list(dofs(2)) == [4, 5]:
        print("Teil a richtig! Knoten n hat die Freiheitsgrade 2n und 2n+1.")
    else:
        print(f"dofs stimmt noch nicht: dofs(0) = {list(dofs(0))}, dofs(2) = {list(dofs(2))}")
except NameError:
    print("Es gibt noch keine Funktion dofs (Teil a).")

# Teil b
try:
    _K = np.array(K)
    if _K.shape != (6, 6):
        print(f"K sollte 6x6 sein (2 Freiheitsgrade x 3 Knoten), ist aber {_K.shape}.")
    elif np.allclose(_K, _K_r):
        print("Teil b richtig! K ist richtig assembliert.")
    elif not np.allclose(_K, _K.T):
        print("K ist nicht symmetrisch. Sind die vier Nummern für np.ix_ in "
              "beiden Klammern gleich?")
    else:
        print("K stimmt noch nicht. Prüf die Nummern dofs(n1) + dofs(n2).")
except NameError:
    print("Es gibt noch keine Matrix K (Teil b).")

# Teil c
try:
    _fr = sorted(int(i) for i in frei)
    if _fr == _frei_r:
        print("Teil c richtig! frei = [2, 4, 5]")
    elif _fr == [4, 5]:
        print("frei = [4, 5]: Damit hältst du Knoten 1 auch in x fest. Das "
              "Loslager darf aber rollen. (Mit [4, 5] wäre Stab 0 kraftlos.)")
    elif _fr == [0, 1, 2, 3, 4, 5]:
        print("frei enthält alle Freiheitsgrade. Welche halten die Lager fest?")
    else:
        print(f"frei = {_fr} stimmt noch nicht. Welche Nummern gehören zu "
              "Knoten 1 in x und zu Knoten 2?")
except NameError:
    print("Es gibt noch keine Liste frei (Teil c).")

# Teil d
try:
    _u = np.ravel(u)
    if not np.allclose(np.ravel(F_ext), _F_r):
        print("F_ext stimmt noch nicht:", np.ravel(F_ext),
              "  Tipp: Platz von Knoten 2 in y, Vorzeichen nach unten.")
    elif np.allclose(_u, _u_r):
        print(f"Teil d richtig! Knoten 2 senkt sich um {-_u_r[5]:.3f} mm, "
              f"Knoten 1 rollt um {_u_r[2]:.3f} mm nach rechts.")
    else:
        print("u stimmt noch nicht. Dein u =", np.round(_u, 4))
except NameError:
    print("Es gibt noch keine Variablen F_ext und u (Teil d).")

# Teil e
try:
    _N = np.ravel(N_liste)
    if len(_N) != 3:
        print("N_liste sollte 3 Werte haben, einen pro Stab.")
    elif np.allclose(_N, _N_r, atol=1e-6):
        print("Teil e richtig! Stab 0: 20000 N Zug, Stab 1 und 2: je 25000 N Druck.")
    elif np.allclose(_N, -_N_r, atol=1e-6):
        print("Die Beträge stimmen, die Vorzeichen sind vertauscht. Zug = positiv.")
    else:
        print("N_liste stimmt noch nicht:", np.round(_N, 1))
except NameError:
    print("Es gibt noch keine N_liste (Teil e).")

# Teil f
try:
    _R = np.ravel(R)
    if np.allclose(_R, _K_r @ _u_r - _F_r, atol=1e-6):
        print(f"Teil f richtig! Lagerkräfte: Knoten 0 x: {_R[0] + 0:.0f} N, "
              f"y: {_R[1]:.0f} N, Knoten 1 y: {_R[3]:.0f} N")
        print("    Zusammen halten die Lager genau die 30000 N. Gleichgewicht!")
    else:
        print("R stimmt noch nicht:", np.round(_R, 1))
except NameError:
    print("Es gibt noch kein R (Teil f).")

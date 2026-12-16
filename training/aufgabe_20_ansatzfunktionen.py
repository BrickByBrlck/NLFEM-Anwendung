"""
Aufgabe 20: Ansatzfunktionen in 1D und für Dreiecke

FEM kennt die Verschiebung nur an den KNOTEN. Aber für Dehnung und
Spannung braucht man sie überall im Element. Die Ansatzfunktionen
(Formfunktionen, englisch "shape functions") sind die Regel, wie man
zwischen den Knoten interpoliert.

In Aufgabe 11 hast du das schon benutzt, ohne es zu wissen:
    eps = (u2 - u1) / L_e
setzt voraus, dass u zwischen den Knoten eine gerade Linie ist. Genau das
sind lineare Ansatzfunktionen.

    1D-Element:                    N1(x)            N2(x)
      x1           x2              1 ●              │        ● 1
       ●───────────●                 │ ＼           │      ／
      u1           u2                │   ＼         │    ／
                                   0 └─────● x    0 ●────────
                                     x1    x2      x1      x2

------------------------------------------------------------------------
Teil a) Ansatzfunktionen in 1D.
    Für ein Element von x1 nach x2 (Länge L = x2 - x1):
        N1(x) = (x2 - x) / L
        N2(x) = (x - x1) / L
    Schreib  def ansatz_1d(x, x1, x2):  die np.array([N1, N2]) zurückgibt.
    Prüf selbst die zwei wichtigsten Eigenschaften:
        - Am Knoten 1 ist N1 = 1 und N2 = 0, am Knoten 2 umgekehrt.
        - N1 + N2 = 1 überall. (Warum muss das so sein? Tipp: Was passiert,
          wenn beide Knoten um 5 mm verschoben werden?)

Teil b) Interpolieren.
        u(x) = N1(x) * u1 + N2(x) * u2
    Schreib  def interpoliere_1d(x, x1, x2, u1, u2):
    Teste es mit Element e1 aus Aufgabe 11: x1 = 250, x2 = 500,
    u1 = 0.25 mm, u2 = 0.5 mm. Wie groß ist u bei x = 400?
    Variable: u_400

Teil c) Ableitung und B-Matrix (Erklärung im Chat).
    Die Ableitungen der Ansatzfunktionen nach x sind Konstanten:
        dN1/dx = -1 / L,    dN2/dx = 1 / L
    Schreibt man sie in eine Zeile, heißt das B-Matrix:
        B = np.array([-1 / L, 1 / L])
    Damit wird die Dehnung zu:   eps = B @ [u1, u2]
    Schreib  def B_1d(x1, x2):  und rechne für Element e1 die Dehnung aus.
    Vergleich mit Aufgabe 11: Es ist dieselbe Formel, nur anders geschrieben.
    Variable: eps_e1

Teil d) Ansatzfunktionen für ein Dreieck.
    Im Körper braucht man Elemente, die eine Fläche (2D) oder ein Volumen
    (3D) füllen. Das einfachste in 2D ist das Dreieck. Man rechnet es
    zuerst in einem "Referenzdreieck" mit den Koordinaten xi und eta
    (griechisch, sprich "ksi" und "eta"):

          eta
           ↑
         1 ● 3
           │ ＼
           │   ＼
           │     ＼
         0 ●───────● ──→ xi
           1       2
           0       1

        N1 = 1 - xi - eta
        N2 = xi
        N3 = eta
    Schreib  def ansatz_dreieck(xi, eta):  die np.array([N1, N2, N3]) gibt.
    Prüf selbst: An jeder Ecke ist eine Funktion 1 und die anderen 0.
    Und die Summe ist überall 1.

Teil e) Was können lineare Ansatzfunktionen?
    - lineares Feld f(xi, eta) = 2 + 3*xi - eta:
        Knotenwerte f_knoten = [f(0,0), f(1,0), f(0,1)]
        f_interp = ansatz_dreieck(0.2, 0.3) @ f_knoten
      Vergleich mit dem echten f(0.2, 0.3).
    - quadratisches Feld g(xi, eta) = xi²:
        g_knoten = [g(0,0), g(1,0), g(0,1)]
        g_interp = ansatz_dreieck(0.5, 0.0) @ g_knoten
      Vergleich mit dem echten g(0.5, 0) = 0.25.
    Frage: Warum klappt das eine exakt und das andere nicht?
    Was heißt das für die Spannungen in einem Element mit linearen
    Ansatzfunktionen? (Tipp: Aufgabe 11 Teil d)
    Variablen: f_interp, g_interp

Teil f) Ableitungen im Dreieck.
    Wie in Teil c sind die Ableitungen Konstanten. Schreib sie in eine
    2x3-Matrix: Zeile 0 = Ableitung nach xi, Zeile 1 = nach eta,
    Spalte i = Ansatzfunktion N_i.
        dN_dxi = np.array([[dN1/dxi,  dN2/dxi,  dN3/dxi ],
                           [dN1/deta, dN2/deta, dN3/deta]])
    In Aufgabe 21 kommt dazu, wie man das auf ein echtes, schiefes Dreieck
    (und dann einen Tetraeder) umrechnet.
    Variable: dN_dxi

Bonus (ohne Check): Schau dir N1 als Fläche an:
    zeichne_ansatz_dreieck(ansatz_dreieck, 0)    (Funktion steht oben)
    Die Fläche ist ein schräges Dach: 1 an Ecke 1, 0 an den anderen.
------------------------------------------------------------------------
"""
import numpy as np


def zeichne_ansatz_dreieck(ansatz, i):
    """Zeichnet die Ansatzfunktion N_i über dem Referenzdreieck.
    Werkzeug, nicht verändern nötig."""
    import matplotlib.pyplot as plt
    import matplotlib.tri as mtri
    punkte = [(a, b) for a in np.linspace(0, 1, 21) for b in np.linspace(0, 1, 21)
              if a + b <= 1 + 1e-12]
    xi = np.array([p[0] for p in punkte])
    eta = np.array([p[1] for p in punkte])
    werte = np.array([ansatz(a, b)[i] for a, b in punkte])
    fig = plt.figure()
    ax = fig.add_subplot(projection="3d")
    ax.plot_trisurf(mtri.Triangulation(xi, eta), werte, cmap="viridis")
    ax.set_xlabel("xi")
    ax.set_ylabel("eta")
    ax.set_zlabel(f"N{i + 1}")
    plt.show()


# --- dein Code ab hier ---



# --- Check (nicht ändern) ---
# Teil a
try:
    _a = np.ravel(ansatz_1d(250.0, 250.0, 500.0))
    _b = np.ravel(ansatz_1d(500.0, 250.0, 500.0))
    _m = np.ravel(ansatz_1d(300.0, 250.0, 500.0))
    if not (np.allclose(_a, [1.0, 0.0]) and np.allclose(_b, [0.0, 1.0])):
        print(f"ansatz_1d: Am Knoten 1 sollte [1, 0] rauskommen, am Knoten 2 [0, 1]. "
              f"Bei dir: {_a} und {_b}")
    elif not np.allclose(_m, [0.8, 0.2]):
        print(f"ansatz_1d(300, 250, 500) gibt {_m}, richtig wäre [0.8, 0.2].")
    else:
        print("Teil a richtig! N1 und N2 sind 1 an ihrem Knoten, 0 am anderen, "
              "Summe immer 1.")
except NameError:
    print("Es gibt noch keine Funktion ansatz_1d (Teil a).")

# Teil b
try:
    if abs(float(interpoliere_1d(300.0, 250.0, 500.0, 1.0, 3.0)) - 1.4) > 1e-12:
        print("interpoliere_1d stimmt noch nicht (Test x = 300 zwischen u1 = 1 und u2 = 3).")
    elif abs(u_400 - 0.4) > 1e-12:
        print(f"interpoliere_1d stimmt, u_400 nicht: {float(u_400)}")
    else:
        print("Teil b richtig! u(400) = 0.4 mm, genau wie in Aufgabe 11 (u wächst "
              "linear).")
except NameError:
    print("Es gibt noch keine Funktion interpoliere_1d und Variable u_400 (Teil b).")

# Teil c
try:
    _B = np.ravel(B_1d(250.0, 500.0))
    if not np.allclose(_B, [-1 / 250.0, 1 / 250.0]):
        print(f"B_1d(250, 500) gibt {_B}, richtig wäre [-1/250, 1/250].")
    elif abs(eps_e1 - 0.001) > 1e-12:
        print(f"B_1d stimmt, eps_e1 nicht: {float(eps_e1)}")
    else:
        print("Teil c richtig! eps = B @ u = 0.001, wie in Aufgabe 11.")
except NameError:
    print("Es gibt noch keine Funktion B_1d und Variable eps_e1 (Teil c).")

# Teil d
try:
    _ecken = [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0)]
    _M = np.array([np.ravel(ansatz_dreieck(a, b)) for a, b in _ecken])
    _inn = np.ravel(ansatz_dreieck(0.2, 0.3))
    if _M.shape != (3, 3):
        print("ansatz_dreieck sollte 3 Werte liefern.")
    elif not np.allclose(_M, np.eye(3)):
        print("ansatz_dreieck: An den Ecken (0,0), (1,0), (0,1) sollte jeweils eine "
              "Funktion 1 und die anderen 0 sein. Bei dir (Zeile = Ecke):\n", _M)
    elif not np.allclose(_inn, [0.5, 0.2, 0.3]):
        print("ansatz_dreieck(0.2, 0.3) stimmt noch nicht:", _inn)
    else:
        print("Teil d richtig! Jede Ansatzfunktion ist 1 an ihrer Ecke, 0 an den "
              "anderen.")
except NameError:
    print("Es gibt noch keine Funktion ansatz_dreieck (Teil d).")

# Teil e
try:
    if abs(f_interp - 2.3) > 1e-12:
        print(f"f_interp stimmt noch nicht: {float(f_interp)}")
    elif abs(g_interp - 0.5) > 1e-12:
        print(f"f_interp stimmt, g_interp nicht: {float(g_interp)}")
    else:
        print("Teil e richtig! Lineares Feld: exakt (2.3). Quadratisches Feld: 0.5 "
              "statt 0.25.")
        print("    Ein lineares Element kann nur Ebenen. Deshalb braucht man viele "
              "kleine Elemente.")
except NameError:
    print("Es gibt noch keine Variablen f_interp und g_interp (Teil e).")

# Teil f
try:
    _d = np.array(dN_dxi, dtype=float)
    _d_r = np.array([[-1.0, 1.0, 0.0], [-1.0, 0.0, 1.0]])
    if _d.shape != (2, 3):
        print(f"dN_dxi sollte 2x3 sein, ist {_d.shape}.")
    elif np.allclose(_d, _d_r):
        print("Teil f richtig! Beide Zeilensummen sind 0. Warum? (Tipp: N1 + N2 + N3 "
              "ist überall 1.)")
    elif _d.shape == (2, 3) and np.allclose(_d, _d_r[::-1]):
        print("dN_dxi: Zeilen vertauscht? Zeile 0 = nach xi, Zeile 1 = nach eta.")
    else:
        print("dN_dxi stimmt noch nicht:\n", _d)
except NameError:
    print("Es gibt noch keine Variable dN_dxi (Teil f).")

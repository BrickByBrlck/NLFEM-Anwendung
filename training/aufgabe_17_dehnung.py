"""
Aufgabe 17: Dehnung als Ableitung der Verschiebung

Ab hier geht es vom Stab zum KÖRPER (Würfel, Balken, Windradblatt).
Ein Körper hat keine einzelnen Stäbe mehr, die sich dehnen. Jeder Punkt
im Inneren verschiebt sich ein bisschen, das nennt man ein
VERSCHIEBUNGSFELD: zu jedem Punkt (x, y, z) gibt es eine Verschiebung u.

Beim Stab war die Dehnung:   eps = Verlängerung / Länge = (u2 - u1) / L
Macht man das Stück L immer kürzer, wird daraus eine Ableitung:
        eps = du / dx
In 2D und 3D gibt es mehrere Richtungen, also mehrere Ableitungen.

------------------------------------------------------------------------
Teil a) Numerisch ableiten (1D).
    Schreib eine Funktion für die zentrale Differenz:
        def ableitung(f, x, h=1e-3):
            return (f(x + h) - f(x - h)) / (2 * h)
    (Ja, man kann eine Funktion f als Argument übergeben, wie assemble
    in Aufgabe 10.)
    Benutze sie für den hängenden Stab aus Aufgabe 11 Teil d. Seine
    Verschiebung ist (x von oben gemessen):
        u_stab(x) = q / (E*A) * (L*x - x²/2)        (steht unten fertig)
    Rechne die Dehnung an den Stellen x = 0, 500 und 1000 mm aus und
    speichere die drei Werte in eps_stab (Liste).
    VORHER: Wo ist die Dehnung am größten? Oben oder unten? Warum?
    Variable: eps_stab

Teil b) Verschiebungsgradient in 2D (Erklärung im Chat).
    In 2D hat das Feld zwei Komponenten, ux und uy, und jede kann sich in
    x und in y ändern. Die vier Ableitungen stehen in einer 2x2-Matrix:
        H = [[dux/dx, dux/dy],
             [duy/dx, duy/dy]]
    Zeile = welche Komponente, Spalte = in welche Richtung abgeleitet.
    Schreib  def gradient_2d(feld, x, y, h=1e-3):  die H numerisch
    ausrechnet. feld(x, y) gibt np.array([ux, uy]) zurück.
    Tipp: Spalte 0 = (feld(x+h, y) - feld(x-h, y)) / (2h), Spalte 1 genauso
    mit y.
    Probier es am feld_a unten (Punkt x = 100, y = 200).
    Variable: H_a = gradient_2d(feld_a, 100.0, 200.0)

Teil c) Der Dehnungstensor.
    Die Dehnung ist der symmetrische Teil von H:
        eps = 0.5 * (H + H.T)
    Schreib  def dehnung(H):  und rechne eps_a = dehnung(H_a).
    Bedeutung am Beispiel eines kleinen Quadrats im Körper:
        eps[0,0]  wie viel länger es in x wird (wie beim Stab)
        eps[1,1]  wie viel länger in y
        eps[0,1]  wie stark aus dem Quadrat eine Raute wird
                  (halbe Änderung des rechten Winkels, "Scherung")
    Variable: eps_a

Teil d) Eine kleine Drehung dehnt nicht.
    feld_dreh dreht den Körper um 0.001 rad (0.06°) um den Ursprung.
    Rechne H_dreh und eps_dreh aus (am Punkt x = 100, y = 200).
    VORHER: H ist nicht null, weil sich ja etwas bewegt. Und eps?
    Warum ist es gut, dass der symmetrische Teil 0.5 * (H + H.T) die
    Drehung "herausfiltert"? (Tipp: Dreht sich ein Bauteil, z. B. das
    Windradblatt, entstehen dadurch allein noch keine Spannungen.)
    Variablen: H_dreh, eps_dreh

Teil e) Eine große Drehung: Hier wird es falsch!
    feld_dreh30 dreht den Körper EXAKT um 30°. Auch das ist nur eine
    Drehung, der Körper wird nicht verformt.
    Rechne eps_dreh30 = dehnung(gradient_2d(feld_dreh30, 100.0, 200.0)).
    Was kommt raus? Was müsste rauskommen?
    Das ist dasselbe Problem wie in Aufgabe 16 Teil a, nur im Körper.
    Die Lösung (Green-Lagrange-Dehnung) kommt in Aufgabe 32.
    Variable: eps_dreh30

Teil f) Dasselbe in 3D, für jede Dimension.
    Schreib  def gradient(feld, punkt, h=1e-3):  die für einen Punkt mit
    beliebig vielen Koordinaten (2 oder 3) die Matrix H ausrechnet.
    Tipp: Schleife über die Richtungen j. Für Richtung j:
        schritt = np.zeros(len(punkt)); schritt[j] = h
        H[:, j] = (feld(punkt + schritt) - feld(punkt - schritt)) / (2 * h)
    Hier bekommt feld den ganzen Punkt als EIN Array (siehe feld_3d unten).
    Rechne eps_3d = dehnung(gradient(feld_3d, np.array([1.0, 2.0, 3.0]))).
    Variable: eps_3d
------------------------------------------------------------------------
"""
import numpy as np

# Hängender Stab aus Aufgabe 11
q, E, A, L = 10.0, 210000.0, 100.0, 1000.0


def u_stab(x):
    return q / (E * A) * (L * x - x**2 / 2)


def feld_a(x, y):
    """Ein lineares Verschiebungsfeld in 2D (mm)."""
    return np.array([0.001 * x + 0.0005 * y,
                     0.0002 * x - 0.0003 * y])


def feld_dreh(x, y):
    """Kleine Drehung um 0.001 rad (linearisiert)."""
    theta = 0.001
    return np.array([-theta * y, theta * x])


def feld_dreh30(x, y):
    """Exakte Drehung um 30 Grad: neue Lage minus alte Lage."""
    t = np.radians(30.0)
    return np.array([(np.cos(t) - 1) * x - np.sin(t) * y,
                     np.sin(t) * x + (np.cos(t) - 1) * y])


def feld_3d(p):
    """Ein Verschiebungsfeld in 3D, p = np.array([x, y, z])."""
    x, y, z = p
    return np.array([0.001 * x + 0.0002 * z,
                     -0.0003 * y + 0.0001 * x * z,
                     0.0004 * z])


# --- dein Code ab hier ---



# --- Check (nicht ändern) ---
_Hr = np.array([[0.001, 0.0005], [0.0002, -0.0003]])

# Teil a
try:
    _t = float(ableitung(np.sin, 0.5))
    if abs(_t - np.cos(0.5)) > 1e-6:
        print(f"ableitung(np.sin, 0.5) gibt {_t}, richtig wäre cos(0.5) = {np.cos(0.5):.6f}.")
    else:
        _er = q / (E * A) * (L - np.array([0.0, 500.0, 1000.0]))
        _e = np.ravel(eps_stab)
        if np.allclose(_e, _er, rtol=1e-6, atol=1e-12):
            print(f"Teil a richtig! eps = {np.round(_er * 1e6, 3)} * 10^-6: oben am "
                  "größten, unten null.")
            print("    Oben trägt der Stab sein ganzes Gewicht, unten nichts mehr.")
        else:
            print("ableitung stimmt, eps_stab noch nicht:", _e)
except NameError:
    print("Es gibt noch keine Funktion ableitung und Liste eps_stab (Teil a).")

# Teil b
try:
    _H = np.array(gradient_2d(feld_a, 100.0, 200.0))

    def _feld_test(x, y):
        return np.array([x**2 * y, np.sin(x) + y**3])

    _Ht = np.array(gradient_2d(_feld_test, 1.0, 2.0))
    _Ht_r = np.array([[2 * 1.0 * 2.0, 1.0], [np.cos(1.0), 3 * 2.0**2]])
    if _H.shape != (2, 2):
        print(f"gradient_2d sollte eine 2x2-Matrix liefern, liefert {_H.shape}.")
    elif np.allclose(_H, _Hr.T):
        print("gradient_2d: Zeilen und Spalten sind vertauscht. Zeile = Komponente "
              "(ux, uy), Spalte = Richtung (x, y).")
    elif not np.allclose(_H, _Hr, atol=1e-9):
        print("gradient_2d stimmt noch nicht für feld_a. Dein H =\n", _H)
    elif not np.allclose(_Ht, _Ht_r, atol=1e-5):
        print("gradient_2d stimmt für feld_a, aber nicht für ein krummes Feld. "
              "Benutzt du x und y aus den Argumenten?")
    else:
        try:
            if np.allclose(H_a, _Hr, atol=1e-9):
                print("Teil b richtig! H_a =", np.round(_Hr, 5).tolist())
            else:
                print("gradient_2d stimmt, aber H_a nicht.")
        except NameError:
            print("gradient_2d stimmt. Es fehlt noch die Variable H_a.")
except NameError:
    print("Es gibt noch keine Funktion gradient_2d (Teil b).")

# Teil c
try:
    _er = 0.5 * (_Hr + _Hr.T)
    if np.allclose(dehnung(_Hr), _er) and np.allclose(eps_a, _er, atol=1e-9):
        print(f"Teil c richtig! eps_xx = {_er[0, 0]}, eps_yy = {_er[1, 1]}, "
              f"eps_xy = {_er[0, 1]:.5f}")
    elif np.allclose(dehnung(_Hr), _Hr + _Hr.T):
        print("dehnung: Der Faktor 0.5 fehlt.")
    else:
        print("dehnung oder eps_a stimmt noch nicht.")
except NameError:
    print("Es gibt noch keine Funktion dehnung und Variable eps_a (Teil c).")

# Teil d
try:
    if not np.allclose(H_dreh, [[0.0, -0.001], [0.001, 0.0]], atol=1e-9):
        print("H_dreh stimmt noch nicht:", np.round(np.array(H_dreh), 6).tolist())
    elif np.allclose(eps_dreh, 0.0, atol=1e-9):
        print("Teil d richtig! H ist nicht null, aber eps = 0: Drehen dehnt nicht.")
    else:
        print("H_dreh stimmt, eps_dreh sollte null sein:", np.array(eps_dreh))
except NameError:
    print("Es gibt noch keine Variablen H_dreh und eps_dreh (Teil d).")

# Teil e
try:
    _t30 = np.radians(30.0)
    _e30 = np.array([[np.cos(_t30) - 1, 0.0], [0.0, np.cos(_t30) - 1]])
    if np.allclose(eps_dreh30, _e30, atol=1e-7):
        print(f"Teil e richtig! eps_xx = eps_yy = {_e30[0, 0]:.3f}: Die lineare Dehnung "
              "behauptet,")
        print("    der Körper wird um 13 % gestaucht, obwohl er nur gedreht ist. "
              "Bei großen Drehungen ist sie falsch.")
    else:
        print("eps_dreh30 stimmt noch nicht:", np.round(np.array(eps_dreh30), 4).tolist())
except NameError:
    print("Es gibt noch keine Variable eps_dreh30 (Teil e).")

# Teil f
try:
    _p = np.array([1.0, 2.0, 3.0])
    _H3 = np.array([[0.001, 0.0, 0.0002],
                    [0.0001 * 3.0, -0.0003, 0.0001 * 1.0],
                    [0.0, 0.0, 0.0004]])
    _G = np.array(gradient(feld_3d, _p))
    if _G.shape != (3, 3):
        print(f"gradient sollte für einen 3D-Punkt 3x3 liefern, liefert {_G.shape}.")
    elif not np.allclose(_G, _H3, atol=1e-9):
        print("gradient stimmt noch nicht für feld_3d. Dein H =\n", np.round(_G, 6))
    elif not np.allclose(gradient(lambda p: feld_a(p[0], p[1]), np.array([100.0, 200.0])),
                         _Hr, atol=1e-9):
        print("gradient funktioniert in 3D, aber nicht in 2D. Nimmst du len(punkt)?")
    elif not np.allclose(eps_3d, 0.5 * (_H3 + _H3.T), atol=1e-9):
        print("gradient stimmt, eps_3d noch nicht.")
    else:
        print("Teil f richtig! gradient funktioniert in 2D und 3D.")
except NameError:
    print("Es gibt noch keine Funktion gradient und Variable eps_3d (Teil f).")

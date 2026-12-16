"""
Aufgabe 16: Ein Fachwerk mit großen Verschiebungen (geometrisch nichtlinear)

Bisher war die Nichtlinearität im MATERIAL (die Feder wurde steifer).
Jetzt ist das Material ganz normal linear, aber die Verschiebungen sind so
groß, dass sich die GEOMETRIE merklich ändert: Die Stäbe drehen sich.

Das Bauteil ist ein flacher Bogen aus zwei Kunststoffstäben (wie bei einem
Klick-Frosch oder einem Deckel, der umschnappt):

                        F ↓
                      ● 2  (1000, 200)
                    ／   ＼
          Stab 0  ／       ＼  Stab 1
                ／           ＼
       (0, 0) ●───────────────● (2000, 0)
              0  fest     fest  1

Drückt man auf Knoten 2, werden die Stäbe flacher. Je flacher sie sind,
desto weniger können sie nach oben dagegenhalten. Der Bogen wird also
WEICHER, je mehr man drückt (genau andersherum als in Aufgabe 9).

------------------------------------------------------------------------
Teil a) Warum die lineare Formel hier versagt.
    Ein Stab liegt von (0,0) nach (1000,0). Er wird um Knoten 1 starr um
    90° gedreht, ohne länger zu werden: Knoten 2 landet bei (0, 1000).
        u = [0, 0, -1000, 1000]         (u1x, u1y, u2x, u2y)
    - d_linear: Verlängerung mit der Formel aus Aufgabe 12
                (c * (u2x - u1x) + s * (u2y - u1y), mit c = 1, s = 0)
    - d_echt:   echte Längenänderung = neue Länge - alte Länge
                neue Länge = Abstand der verschobenen Punkte x = X + u
    VORHER: Was muss d_echt sein? Was gibt d_linear?
    Variablen: d_linear, d_echt

Teil b) Stabkraft mit der echten Länge.
    def stabkraft(X1, X2, u1, u2):        (alles Vektoren mit 2 Einträgen)
        L0 = alte Länge (aus X1, X2)
        L  = neue Länge (aus x1 = X1 + u1, x2 = X2 + u2)
        N  = E * A / L0 * (L - L0)
    Test selbst: Die Drehung aus Teil a muss N = 0 geben.

Teil c) Innerer Kraftvektor.
    Die Kraft zeigt jetzt in die NEUE Stabrichtung n = (x2 - x1) / L.
    Für einen Stab:  f_e = N * [-n, n]   (4 Einträge, wie in Aufgabe 12,
                                          nur mit n statt (c, s))
    Schreib  def f_int(u):  für das ganze Fachwerk (u und f_int haben 6
    Einträge, 2 pro Knoten): Schleife über staebe, f_e an die Plätze
    dofs(n1) + dofs(n2) addieren.

Teil d) Tangentenmatrix mit geometrischer Steifigkeit (Erklärung im Chat).
    Für einen Stab (w = [-n, n], P = np.eye(2) - np.outer(n, n)):
        k_e = E*A/L0 * np.outer(w, w)  +  N/L * np.block([[P, -P], [-P, P]])
              \\_____ wie Aufgabe 12 ___/    \\___ geometrische Steifigkeit __/
    Der erste Teil ist dein k_e aus Aufgabe 12, nur mit der NEUEN Richtung.
    Der zweite Teil ist neu: Ein gespannter Stab wehrt sich gegen seitliches
    Wegdrücken (wie eine gespannte Gitarrensaite), ein gedrückter Stab
    gibt seitlich nach.
    Schreib  def K_T(u):  (6x6), assembliert wie f_int.
    Der Check prüft K_T gegen eine numerische Ableitung deines f_int.

Teil e) Mit deinem eigenen Löser rechnen (dafür muss Aufgabe 10 fertig sein).
    - def assemble(u): return f_int(u), K_T(u)
    - frei = [4, 5] (nur Knoten 2 bewegt sich)
    - F_ext_max: F_max nach unten an Knoten 2
    - from newton_loeser import lastschritte
      lam_liste, u_liste = lastschritte(assemble, F_ext_max, np.zeros(6),
                                        frei, 10)
    - u_nl = letzter Eintrag von u_liste
    Variable: u_nl

Teil f) Linear gegen nichtlinear.
    - u_lin: lineare Lösung mit der Steifigkeit am Anfang:
      K0 = K_T(np.zeros(6)), dann wie in Aufgabe 13 lösen (6 Einträge)
    - Kraft-Weg-Kurve: für jede Stufe Kraft = lam * F_max und
      Weg = -u[5] (Absenkung von Knoten 2). Dazu die lineare Gerade von
      (0, 0) nach (-u_lin[5], F_max). Beides in ein Bild:
          import matplotlib.pyplot as plt
          plt.plot(weg_liste, kraft_liste, "o-", label="nichtlinear")
          plt.plot([0, -u_lin[5]], [0, F_max], "--", label="linear")
          plt.xlabel("Absenkung von Knoten 2 [mm]")
          plt.ylabel("Kraft F [N]")
          plt.legend()
          plt.grid()
          plt.show()
    Frage: Um wie viel Prozent unterschätzt die lineare Rechnung die
    Absenkung? Und wie unterscheidet sich die Kurve von der aus Aufgabe 9?
    Variable: u_lin

Bonus (ohne Check): Setz F_max = 1000 N und starte neu.
    Was meldet dein newton? Wo landet Knoten 2 am Ende? Schau es dir auf
    der Kurve an. (Stichwort "Durchschlagen": Der Bogen schnappt auf die
    andere Seite um. Man kann es mit Lastschritten nicht verfolgen, dafür
    braucht man Verfahren, die man später kennenlernt.)
------------------------------------------------------------------------
"""
import numpy as np

E = 3000.0      # N/mm², Kunststoff (z. B. Plexiglas)
A = 100.0       # mm²
F_max = 600.0   # N, nach unten an Knoten 2

knoten = np.array([[0.0, 0.0],
                   [2000.0, 0.0],
                   [1000.0, 200.0]])
staebe = [(0, 2), (1, 2)]

# --- dein Code ab hier ---



# --- Check (nicht ändern) ---
def _elem_ref(X1, X2, u1, u2):
    _L0 = np.linalg.norm(X2 - X1)
    _dx = (X2 + u2) - (X1 + u1)
    _L = np.linalg.norm(_dx)
    _n = _dx / _L
    _N = E * A / _L0 * (_L - _L0)
    _w = np.concatenate([-_n, _n])
    _P = np.eye(2) - np.outer(_n, _n)
    return (_N * _w, E * A / _L0 * np.outer(_w, _w)
            + _N / _L * np.block([[_P, -_P], [-_P, _P]]),
            E * A / _L0 * np.outer(_w, _w))


def _ass_ref(uu):
    _f = np.zeros(6)
    _K = np.zeros((6, 6))
    _Km = np.zeros((6, 6))
    for _a, _b in staebe:
        _d = [2 * _a, 2 * _a + 1, 2 * _b, 2 * _b + 1]
        _fe, _ke, _km = _elem_ref(knoten[_a], knoten[_b], uu[2 * _a:2 * _a + 2],
                                  uu[2 * _b:2 * _b + 2])
        _f[_d] += _fe
        _K[np.ix_(_d, _d)] += _ke
        _Km[np.ix_(_d, _d)] += _km
    return _f, _K, _Km


_u_test = np.array([0.0, 0.0, 0.0, 0.0, 30.0, -50.0])

# Teil a
try:
    if abs(d_echt) > 1e-9:
        print(f"d_echt = {float(d_echt)}. Der Stab ist nur gedreht, seine Länge "
              "ändert sich nicht. Neue Länge: Abstand von (0,0) und (0,1000).")
    elif abs(d_linear + 1000.0) > 1e-9:
        print(f"d_echt stimmt. d_linear = {float(d_linear)}: Setz u in die Formel "
              "aus Aufgabe 12 ein, mit c = 1 und s = 0.")
    else:
        print("Teil a richtig! Die lineare Formel sagt -1000 mm (riesige Stauchung),")
        print("    obwohl der Stab nur gedreht ist. Bei großen Drehungen ist sie falsch.")
except NameError:
    print("Es gibt noch keine Variablen d_linear und d_echt (Teil a).")

# Teil b
try:
    _z = np.zeros(2)
    _t1 = float(stabkraft(np.array([0.0, 0.0]), np.array([1000.0, 0.0]),
                          _z, np.array([-1000.0, 1000.0])))
    _t2 = float(stabkraft(np.array([0.0, 0.0]), np.array([1000.0, 0.0]),
                          _z, np.array([1.0, 0.0])))
    if abs(_t2 - 300.0) > 1e-9:
        print(f"stabkraft: 1 mm Dehnung eines 1000-mm-Stabs sollte E*A/L0 * 1 = 300 N "
              f"geben, deine Funktion gibt {_t2}.")
    elif abs(_t1) > 1e-6:
        print(f"stabkraft: Die reine Drehung aus Teil a gibt {_t1:.3f} N statt 0. "
              "Benutzt du die NEUE Länge aus x = X + u?")
    else:
        print("Teil b richtig! Drehen gibt keine Kraft, Dehnen schon.")
except NameError:
    print("Es gibt noch keine Funktion stabkraft (Teil b).")

# Teil c
try:
    _f = np.ravel(f_int(_u_test.copy()))
    _f_r, _K_r, _Km_r = _ass_ref(_u_test)
    if len(_f) != 6:
        print("f_int sollte 6 Einträge haben (2 pro Knoten).")
    elif np.allclose(_f, _f_r):
        print("Teil c richtig! f_int stimmt auch bei großer Verschiebung.")
    else:
        print("f_int stimmt noch nicht. Benutzt du für die Richtung n die NEUE "
              "Lage x = X + u?  Dein f_int =", np.round(_f, 3))
except NameError:
    print("Es gibt noch keine Funktion f_int (Teil c).")

# Teil d
try:
    _K = np.array(K_T(_u_test.copy()))
    _f_r, _K_r, _Km_r = _ass_ref(_u_test)
    if _K.shape != (6, 6):
        print(f"K_T sollte 6x6 sein, ist {_K.shape}.")
    elif np.allclose(_K, _K_r, rtol=1e-8, atol=1e-8):
        # zusätzlich: passt K_T zur numerischen Ableitung des eigenen f_int?
        _h = 1e-6
        _K_num = np.zeros((6, 6))
        for _j in range(6):
            _up = _u_test.copy()
            _um = _u_test.copy()
            _up[_j] += _h
            _um[_j] -= _h
            _K_num[:, _j] = (np.ravel(f_int(_up)) - np.ravel(f_int(_um))) / (2 * _h)
        _abw = np.max(np.abs(_K - _K_num)) / np.max(np.abs(_K))
        print(f"Teil d richtig! K_T passt zur numerischen Ableitung von f_int "
              f"(Abweichung {_abw:.1e}).")
    elif np.allclose(_K, _Km_r, rtol=1e-8, atol=1e-8):
        print("K_T: Der erste Teil stimmt, aber die geometrische Steifigkeit "
              "(N/L * [[P, -P], [-P, P]]) fehlt.")
    else:
        print("K_T stimmt noch nicht.")
except NameError:
    print("Es gibt noch keine Funktion K_T (Teil d).")

# Teil e: Gleichgewicht bei F_max auf dem ersten (stabilen) Ast
_F_r = np.zeros(6)
_F_r[5] = -F_max
try:
    _un = np.ravel(u_nl)
    _f_e, _, _ = _ass_ref(_un)
    _R = _f_e - _F_r
    if len(_un) != 6:
        print("u_nl sollte 6 Einträge haben.")
    elif np.linalg.norm(_R[[4, 5]]) > 1e-6 or abs(_un[:4]).max() > 1e-12:
        print("u_nl ist nicht im Gleichgewicht. Hat newton Warnungen ausgegeben?")
    elif not (-200.0 < _un[5] < 0.0):
        print("u_nl ist im Gleichgewicht, aber auf der falschen Seite "
              "(Bogen durchgeschlagen). Ist F_max = 600?")
    else:
        print(f"Teil e richtig! Knoten 2 senkt sich um {-_un[5]:.2f} mm.")
except NameError:
    print("Es gibt noch keine Variable u_nl (Teil e).")

# Teil f
try:
    _ul = np.ravel(u_lin)
    _, _K0, _ = _ass_ref(np.zeros(6))
    _ul_r = np.zeros(6)
    _ul_r[[4, 5]] = np.linalg.solve(_K0[np.ix_([4, 5], [4, 5])], _F_r[[4, 5]])
    if len(_ul) == 2:
        _ul = np.concatenate([np.zeros(4), _ul])
    if np.allclose(_ul, _ul_r):
        print(f"Teil f richtig! Linear: {-_ul_r[5]:.2f} mm.")
        try:
            _p = (np.ravel(u_nl)[5] / _ul_r[5] - 1) * 100
            print(f"    Nichtlinear senkt sich Knoten 2 um {_p:.0f} % mehr, die "
                  "lineare Rechnung ist hier auf der unsicheren Seite!")
        except NameError:
            pass
    else:
        print("u_lin stimmt noch nicht:", np.round(_ul, 3))
except NameError:
    print("Es gibt noch keine Variable u_lin (Teil f).")

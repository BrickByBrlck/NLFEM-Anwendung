"""
Aufgabe 18: Das Hookesche Gesetz in 3D

Beim Stab hieß das Materialgesetz einfach  sigma = E * eps.
Im Körper sind Dehnung und Spannung 3x3-Matrizen (Tensoren), und das
Material hat ZWEI Kennwerte:

    E   E-Modul: wie steif das Material in Zugrichtung ist
    nu  Querkontraktionszahl (griechisch "nü"): wie viel dünner ein Stab
        wird, wenn man ihn zieht. Stahl: 0.3, Gummi: fast 0.5

Zieh an einem Gummiband: Es wird länger UND dünner. Genau das beschreibt nu.

Für die Rechnung nimmt man lieber die zwei Lamé-Parameter lam und mu, die
man aus E und nu ausrechnet. Damit lautet Hooke in 3D:

    sigma = lam * spur(eps) * I + 2 * mu * eps

    spur(eps) = eps[0,0] + eps[1,1] + eps[2,2]    (np.trace)
    I         = Einheitsmatrix 3x3                  (np.eye(3))

------------------------------------------------------------------------
Teil a) Lamé-Parameter.
        lam = E * nu / ((1 + nu) * (1 - 2 * nu))
        mu  = E / (2 * (1 + nu))
    (Das hast du im Projekt schon in q4/material.py geschrieben. Kopieren
    ist okay.)
    Schreib  def lame(E, nu):  die (lam, mu) zurückgibt, und rechne damit
    lam, mu für Stahl aus.
    Variablen: lam, mu

Teil b) Spannung aus Dehnung.
    def spannung(eps):     eps ist 3x3, gibt sigma (3x3) zurück
    (benutzt lam und mu aus Teil a)

Teil c) Der Zugversuch (Erklärung im Chat).
    Ein Stahlstab wird in x gezogen, bis sigma_xx = 210 MPa.
    Seitlich ist er frei, also sigma_yy = sigma_zz = 0.
    Die Dehnungen dazu sind:
        eps_xx = sigma / E = 0.001
        eps_yy = eps_zz = -nu * eps_xx = -0.0003    (er wird dünner!)
    - eps_zug als 3x3-Matrix bauen (np.diag hilft), sigma_zug = spannung(eps_zug)
    VORHER: Was muss in sigma_zug stehen?
    - Jetzt wird der Stab seitlich festgehalten (er KANN nicht dünner werden):
      eps_behindert = nur eps_xx = 0.001, alles andere 0.
      sigma_behindert = spannung(eps_behindert)
    Frage: Woher kommen die Spannungen in y und z?
    Variablen: sigma_zug, sigma_behindert

Teil d) Voigt-Notation (Erklärung im Chat).
    Eine symmetrische 3x3-Matrix hat nur 6 verschiedene Einträge. Man
    schreibt sie deshalb oft als Vektor mit 6 Einträgen, in dieser
    Reihenfolge:
        Spannung:  [s11, s22, s33, s23, s13, s12]
        Dehnung:   [e11, e22, e33, 2*e23, 2*e13, 2*e12]   <- Faktor 2!
    (Andere Programme sortieren die letzten drei anders. Wichtig ist nur,
    dass man immer dieselbe Reihenfolge nimmt.)
    Schreib  def zu_voigt_spannung(S):  und  def zu_voigt_dehnung(eps):

Teil e) Die Materialmatrix C (6x6).
    In Voigt-Notation wird Hooke zu Matrix mal Vektor:
        sigma_voigt = C @ eps_voigt
    mit
        C = [[lam+2mu, lam,     lam,     0,  0,  0 ],
             [lam,     lam+2mu, lam,     0,  0,  0 ],
             [lam,     lam,     lam+2mu, 0,  0,  0 ],
             [0,       0,       0,       mu, 0,  0 ],
             [0,       0,       0,       0,  mu, 0 ],
             [0,       0,       0,       0,  0,  mu]]
    Schreib  def C_voigt(lam, mu):
    Prüf selbst: Für irgendein eps muss C @ zu_voigt_dehnung(eps) dasselbe
    sein wie zu_voigt_spannung(spannung(eps)).
    Frage: Warum steht auf der Scher-Diagonale mu und nicht 2*mu?

Teil f) Wozu der Faktor 2? Die Energie.
    Die Formänderungsenergie pro Volumen ist
        W = 0.5 * (Summe über alle 9 Einträge von sigma * eps)
    Rechne sie für eps_test (unten) auf zwei Wegen:
        W_tensor = 0.5 * np.sum(sigma * eps_test)       (3x3, Eintrag mal Eintrag)
        W_voigt  = 0.5 * zu_voigt_spannung(sigma) @ zu_voigt_dehnung(eps_test)
    Beide müssen gleich sein. Ohne den Faktor 2 wären sie es nicht: Warum?
    (Tipp: Wie oft kommt e12 in der 3x3-Matrix vor?)
    Variablen: W_tensor, W_voigt
------------------------------------------------------------------------
"""
import numpy as np

E = 210000.0   # N/mm², Stahl
nu = 0.3

eps_test = np.array([[0.0010, 0.0002, -0.0001],
                     [0.0002, -0.0004, 0.0003],
                     [-0.0001, 0.0003, 0.0002]])

# --- dein Code ab hier ---



# --- Check (nicht ändern) ---
_lam = E * nu / ((1 + nu) * (1 - 2 * nu))
_mu = E / (2 * (1 + nu))


def _sig_ref(ee):
    return _lam * np.trace(ee) * np.eye(3) + 2 * _mu * ee


_C_r = np.zeros((6, 6))
_C_r[:3, :3] = _lam
_C_r[:3, :3] += 2 * _mu * np.eye(3)
_C_r[3:, 3:] = _mu * np.eye(3)
_rng = np.random.default_rng(1)
_Z = _rng.normal(size=(3, 3)) * 1e-3
_Z = _Z + _Z.T

# Teil a
try:
    _l, _m = lame(E, nu)
    if abs(_l - _lam) < 1e-6 and abs(_m - _mu) < 1e-6 and abs(lam - _lam) < 1e-6 \
            and abs(mu - _mu) < 1e-6:
        print(f"Teil a richtig! lam = {_lam:.1f} MPa, mu = {_mu:.1f} MPa")
    elif abs(_l - _mu) < 1e-6 and abs(_m - _lam) < 1e-6:
        print("lame: lam und mu sind vertauscht. Erst lam, dann mu zurückgeben.")
    else:
        print(f"lame stimmt noch nicht: lam = {float(_l):.1f}, mu = {float(_m):.1f}")
except NameError:
    print("Es gibt noch keine Funktion lame und Variablen lam, mu (Teil a).")

# Teil b
try:
    _s = np.array(spannung(_Z))
    if np.allclose(_s, _sig_ref(_Z)):
        print("Teil b richtig! spannung(eps) stimmt.")
    elif np.allclose(_s, _lam * np.trace(_Z) * np.eye(3) + _mu * _Z):
        print("spannung: Vor eps gehört 2 * mu.")
    else:
        print("spannung stimmt noch nicht. Hast du np.trace und np.eye(3) benutzt? "
              "(Stimmt Teil a? spannung benutzt lam und mu von dort.)")
except NameError:
    print("Es gibt noch keine Funktion spannung (Teil b).")

# Teil c
try:
    _sz = np.array(sigma_zug)
    if np.allclose(_sz, np.diag([210.0, 0.0, 0.0]), atol=1e-8):
        print("Teil c richtig! Im Zugversuch gibt es nur sigma_xx = 210 MPa.")
        try:
            _sb = np.array(sigma_behindert)
            if np.allclose(_sb, np.diag([_lam + 2 * _mu, _lam, _lam]) * 0.001):
                print(f"    Seitlich festgehalten: sigma_yy = sigma_zz = "
                      f"{_lam * 0.001:.1f} MPa, und sigma_xx = {(_lam + 2 * _mu) * 0.001:.1f}"
                      " MPa statt 210!")
            else:
                print("    sigma_behindert stimmt noch nicht.")
        except NameError:
            print("    Es fehlt noch sigma_behindert.")
    else:
        print("sigma_zug stimmt noch nicht:\n", np.round(_sz, 3),
              "\n    Hat eps_zug auf der Diagonale 0.001, -0.0003, -0.0003?")
except NameError:
    print("Es gibt noch keine Variable sigma_zug (Teil c).")

# Teil d
try:
    _vs = np.ravel(zu_voigt_spannung(_Z))
    _ve = np.ravel(zu_voigt_dehnung(_Z))
    _vs_r = np.array([_Z[0, 0], _Z[1, 1], _Z[2, 2], _Z[1, 2], _Z[0, 2], _Z[0, 1]])
    _ve_r = _vs_r * np.array([1, 1, 1, 2, 2, 2])
    if not np.allclose(_vs, _vs_r):
        print("zu_voigt_spannung stimmt noch nicht. Reihenfolge: "
              "[s11, s22, s33, s23, s13, s12].")
    elif np.allclose(_ve, _vs_r):
        print("zu_voigt_dehnung: Der Faktor 2 bei den letzten drei Einträgen fehlt.")
    elif not np.allclose(_ve, _ve_r):
        print("zu_voigt_dehnung stimmt noch nicht.")
    else:
        print("Teil d richtig! Beide Voigt-Funktionen stimmen.")
except NameError:
    print("Es gibt noch keine Funktionen zu_voigt_spannung, zu_voigt_dehnung (Teil d).")

# Teil e
try:
    _C = np.array(C_voigt(_lam, _mu))
    if _C.shape != (6, 6):
        print(f"C_voigt sollte 6x6 sein, ist {_C.shape}.")
    elif np.allclose(_C, _C_r):
        print("Teil e richtig! C @ eps_voigt gibt dieselbe Spannung wie die 3x3-Formel.")
    elif np.allclose(_C[3:, 3:], 2 * _mu * np.eye(3)) and np.allclose(_C[:3, :3], _C_r[:3, :3]):
        print("C_voigt: Auf der Scher-Diagonale steht 2*mu. Weil der Faktor 2 schon "
              "in der Voigt-Dehnung steckt, gehört dort nur mu hin.")
    else:
        print("C_voigt stimmt noch nicht. Oben links 3x3: lam überall, auf der "
              "Diagonale zusätzlich 2*mu.")
except NameError:
    print("Es gibt noch keine Funktion C_voigt (Teil e).")

# Teil f
try:
    _W = 0.5 * np.sum(_sig_ref(eps_test) * eps_test)
    if abs(W_tensor - _W) < 1e-12 and abs(W_voigt - _W) < 1e-12:
        print(f"Teil f richtig! W = {_W:.6f} N/mm² = Nmm/mm³, auf beiden Wegen gleich.")
    elif abs(W_tensor - _W) < 1e-12:
        print(f"W_tensor stimmt ({_W:.6f}), W_voigt nicht ({float(W_voigt):.6f}).")
    else:
        print(f"W_tensor stimmt noch nicht: {float(W_tensor):.6f}")
except NameError:
    print("Es gibt noch keine Variablen W_tensor und W_voigt (Teil f).")

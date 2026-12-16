"""
Aufgabe 15 ★: Ein Gittermast-Turm in 3D

Der erste Teil des Windrads: ein Turm aus Stäben, 15 m hoch, Wind von der
Seite. Neu ist, dass du das Netz (Knoten und Stäbe) nicht mehr von Hand
hinschreibst, sondern mit Schleifen erzeugst. Bei 24 Knoten und 65 Stäben
geht das nicht mehr anders. (Beim Windrad später: Tausende.)

    Grundriss (von oben)          Seitenansicht (eine Etage)

      3 ●──────● 2                 4·i+3 ●──────● 4·i+2  ← Etage i+1
        │      │                         │    ／ │
        │      │  b = 2000 mm            │  ／   │   h = 3000 mm
        │      │                         │／     │
      0 ●──────● 1                 4·i   ●──────● 4·i+1  ← Etage i
      (0,0)    (b,0)

    Etagen i = 0 ... n_etagen. Etage 0 ist der Boden (eingespannt).
    Jede Etage hat 4 Eckknoten j = 0, 1, 2, 3 (Reihenfolge wie im Grundriss).
    Knotennummer:  n = 4 * i + j

    Wind: 10000 N in x-Richtung an der Spitze, verteilt auf die 4 obersten
    Knoten (je 2500 N).

------------------------------------------------------------------------
Teil a) Knoten erzeugen.
    Zwei Schleifen ineinander: außen die Etagen i, innen die Ecken j.
    Die (x, y) der Ecken stehen in der Liste ecken unten, z = i * h.
    Sammle die Punkte in einer Liste und mach am Ende daraus ein Array:
        knoten = np.array(liste)      -> Form (24, 3)
    Variable: knoten

Teil b) Stäbe erzeugen.
    Für jedes Etagenfeld i (zwischen Etage i und i+1) und jede Ecke j:
        Eckstiel:   (4*i + j,      4*(i+1) + j)                 senkrecht
        Ring:       (4*(i+1) + j,  4*(i+1) + (j+1) % 4)         waagerecht oben
        Diagonale:  (4*i + j,      4*(i+1) + (j+1) % 4)         schräg, eine
                                                                pro Seitenfläche
    Dazu pro Etagenfeld EIN Querverband in der oberen Ebene:
                    (4*(i+1) + 0,  4*(i+1) + 2)
    (% ist der Rest beim Teilen: (3+1) % 4 = 0. So schließt sich der Ring.)
    Frage: Warum braucht ein Fachwerk die Diagonalen? Denk an ein Viereck
    aus 4 Stäben mit Gelenken: Was passiert, wenn man seitlich drückt?
    Variable: staebe (Liste von Tupeln)

Teil c) K assemblieren.
    Kopier k_stab_3d und dofs aus Aufgabe 14 (3 Freiheitsgrade pro Knoten).
    K hat die Größe (3 * Anzahl Knoten) x (3 * Anzahl Knoten).
    Variable: K

Teil d) Randbedingung: unten eingespannt.
    Alle 4 Knoten der Etage 0 sind in x, y und z fest. Alle anderen
    Freiheitsgrade sind frei. Bau die Liste frei, ohne sie von Hand
    abzutippen (Schleife oder range).
    Variable: frei

Teil e) Wind und Lösen.
    F_ext: je 2500 N in x an den 4 Knoten der obersten Etage.
    Dann lösen wie in Aufgabe 13.
    Variablen: F_ext, u

Teil f) Lagerkräfte = Last.
    R = K @ u - F_ext, wie in Aufgabe 13.
    Prüf selbst:
      - Alle Lagerkräfte in x zusammen: Was muss rauskommen?
      - Gib die Lagerkräfte in z der 4 Fußknoten aus. Zwei sind positiv,
        zwei negativ. Welche Seite des Turms wird nach unten gezogen, welche
        hochgedrückt? Warum? (Tipp: Der Wind will den Turm umkippen.)
    Variable: R

Teil g) Stabkräfte und Bild ★.
    Stabkräfte wie in Aufgabe 14 in N_liste (Reihenfolge wie staebe).
    Dann zeichnen (Funktion steht oben fertig):
        zeichne_fachwerk_3d(knoten, staebe, u, faktor=50, N_liste=N_liste)
    Mit der Maus kann man das Bild drehen.
    Frage: Welche Eckstiele sind Zug (rot), welche Druck (blau)? Passt das
    zu Teil f?

Bonus (ohne Check): Balkentheorie sagt für die Spitze
        w = F * H³ / (3 * E * I),    I = 4 * A * (b/2)²
    Rechne w aus und vergleiche mit u an der Spitze. Warum biegt sich das
    Fachwerk etwas MEHR als der Balken? (Tipp: Wer außer den Eckstielen
    wird noch gedehnt?) Probier auch n_etagen = 10: Wird w doppelt so groß
    oder mehr?
------------------------------------------------------------------------
"""
import numpy as np

E = 210000.0     # N/mm², Stahl
A = 1000.0       # mm², Querschnitt jedes Stabs
b = 2000.0       # mm, Breite des Turms
h = 3000.0       # mm, Höhe einer Etage
n_etagen = 5     # Turmhöhe H = n_etagen * h = 15 m
F_wind = 10000.0 # N, gesamt, in x-Richtung an der Spitze

ecken = [(0.0, 0.0), (b, 0.0), (b, b), (0.0, b)]   # (x, y) der Ecken j = 0..3


def zeichne_fachwerk_3d(knoten, staebe, u, faktor=1.0, N_liste=None):
    """Zeichnet das 3D-Fachwerk unverformt (grau) und verformt (farbig).
    Werkzeug, nicht verändern nötig."""
    import matplotlib.pyplot as plt
    u = np.ravel(u)
    x_neu = knoten + faktor * u.reshape(-1, 3)
    fig = plt.figure(figsize=(6, 8))
    ax = fig.add_subplot(projection="3d")
    for i, (a, c) in enumerate(staebe):
        ax.plot(*knoten[[a, c]].T, "--", color="lightgray", linewidth=0.8)
        farbe = "black"
        if N_liste is not None:
            farbe = "tab:red" if N_liste[i] > 0 else "tab:blue"
        ax.plot(*x_neu[[a, c]].T, "-", color=farbe, linewidth=2)
    spanne = x_neu.max(axis=0) - x_neu.min(axis=0)
    ax.set_box_aspect(np.maximum(spanne, 1e-9))
    ax.locator_params(axis="x", nbins=3)
    ax.locator_params(axis="y", nbins=3)
    ax.view_init(elev=15, azim=-70)
    ax.set_xlabel("x [mm]")
    ax.set_ylabel("y [mm]")
    ax.set_zlabel("z [mm]")
    ax.set_title(f"Gittermast, Verschiebungen {faktor:g}-fach überhöht"
                 + ("\nrot = Zug, blau = Druck" if N_liste is not None else ""))
    plt.show()


# --- dein Code ab hier ---



# --- Check (nicht ändern) ---
_kn_r = np.array([[x, y, i * h] for i in range(n_etagen + 1) for (x, y) in ecken])
_st_r = []
for _i in range(n_etagen):
    for _j in range(4):
        _st_r.append((4 * _i + _j, 4 * (_i + 1) + _j))
        _st_r.append((4 * (_i + 1) + _j, 4 * (_i + 1) + (_j + 1) % 4))
        _st_r.append((4 * _i + _j, 4 * (_i + 1) + (_j + 1) % 4))
    _st_r.append((4 * (_i + 1), 4 * (_i + 1) + 2))
_nd = 3 * len(_kn_r)
_K_r = np.zeros((_nd, _nd))
for _a, _c in _st_r:
    _L = np.linalg.norm(_kn_r[_c] - _kn_r[_a])
    _e = (_kn_r[_c] - _kn_r[_a]) / _L
    _vv = np.concatenate([-_e, _e])
    _d = [3 * _a, 3 * _a + 1, 3 * _a + 2, 3 * _c, 3 * _c + 1, 3 * _c + 2]
    _K_r[np.ix_(_d, _d)] += E * A / _L * np.outer(_vv, _vv)
_frei_r = list(range(12, _nd))
_F_r = np.zeros(_nd)
for _j in range(4):
    _F_r[3 * (4 * n_etagen + _j)] = F_wind / 4
_u_r = np.zeros(_nd)
_u_r[_frei_r] = np.linalg.solve(_K_r[np.ix_(_frei_r, _frei_r)], _F_r[_frei_r])
_R_r = _K_r @ _u_r - _F_r
_N_r = []
for _a, _c in _st_r:
    _L = np.linalg.norm(_kn_r[_c] - _kn_r[_a])
    _e = (_kn_r[_c] - _kn_r[_a]) / _L
    _N_r.append(E * A / _L * _e @ (_u_r[3 * _c:3 * _c + 3] - _u_r[3 * _a:3 * _a + 3]))
_N_r = np.array(_N_r)

# Teil a
_ok_a = False
try:
    _kn = np.array(knoten, dtype=float)
    if _kn.shape != _kn_r.shape:
        print(f"knoten sollte die Form {_kn_r.shape} haben, hat aber {_kn.shape}.")
    elif np.allclose(_kn, _kn_r):
        print(f"Teil a richtig! {len(_kn)} Knoten, die Spitze liegt auf z = "
              f"{_kn[-1, 2]:.0f} mm.")
        _ok_a = True
    elif np.allclose(np.sort(_kn, axis=0), np.sort(_kn_r, axis=0)):
        print("Die Punkte stimmen, aber die Reihenfolge nicht. Knoten n = 4*i + j: "
              "außen die Etagen, innen die Ecken.")
    else:
        print("knoten stimmt noch nicht. Erste Zeilen:\n", _kn[:5])
except NameError:
    print("Es gibt noch kein Array knoten (Teil a).")

# Teil b
_ok_b = False
try:
    _st = [tuple(sorted((int(a), int(c)))) for a, c in staebe]
    _st_r_s = set(tuple(sorted(p)) for p in _st_r)
    if len(_st) != len(set(_st)):
        print("In staebe stehen manche Stäbe doppelt.")
    elif set(_st) == _st_r_s:
        print(f"Teil b richtig! {len(_st)} Stäbe.")
        _ok_b = True
    else:
        _fehlt = _st_r_s - set(_st)
        _zuviel = set(_st) - _st_r_s
        print(f"staebe stimmt noch nicht: {len(_st)} statt {len(_st_r)} Stäbe.")
        if _fehlt:
            print("    Zum Beispiel fehlt:", sorted(_fehlt)[:3])
        if _zuviel:
            print("    Zum Beispiel zu viel:", sorted(_zuviel)[:3])
except NameError:
    print("Es gibt noch keine Liste staebe (Teil b).")

# Teil c bis g nur, wenn das Netz stimmt (sonst passt die Reihenfolge nicht)
if _ok_a and _ok_b:
    try:
        _K = np.array(K)
        if _K.shape != _K_r.shape:
            print(f"K sollte {_K_r.shape} sein, ist {_K.shape}.")
        elif np.allclose(_K, _K_r):
            print("Teil c richtig! K ist assembliert.")
        else:
            print("K stimmt noch nicht. Prüf dofs(n) und die Länge/Richtung jedes Stabs.")
    except NameError:
        print("Es gibt noch kein K (Teil c).")

    try:
        if sorted(int(i) for i in frei) == _frei_r:
            print(f"Teil d richtig! {len(_frei_r)} freie Freiheitsgrade.")
        else:
            print(f"frei stimmt noch nicht ({len(frei)} Einträge). Frei sind alle "
                  "außer den 12 Freiheitsgraden der Knoten 0 bis 3.")
    except NameError:
        print("Es gibt noch keine Liste frei (Teil d).")

    try:
        if not np.allclose(np.ravel(F_ext), _F_r):
            print("F_ext stimmt noch nicht. 2500 N in x (Platz 3n) an den Knoten "
                  f"{4 * n_etagen} bis {4 * n_etagen + 3}.")
        elif np.allclose(np.ravel(u), _u_r):
            _top = _u_r[3 * 4 * n_etagen::3]
            print(f"Teil e richtig! Die Spitze wandert um {_top.mean():.2f} mm "
                  "in Windrichtung.")
        else:
            print("u stimmt noch nicht.")
    except NameError:
        print("Es gibt noch keine Variablen F_ext und u (Teil e).")

    try:
        _R = np.ravel(R)
        if np.allclose(_R, _R_r, atol=1e-6):
            print(f"Teil f richtig! Summe der Lagerkräfte in x: {_R[0:12:3].sum():.0f} N "
                  "(genau gegen den Wind).")
            print("    Lagerkräfte in z an den Fußknoten 0 bis 3:",
                  np.round(_R[2:12:3], 0), "N")
            _M = sum(_R[3 * j + 2] * _kn_r[j, 0] for j in range(4))
            print(f"    Kippmoment vom Wind F * H = {F_wind * n_etagen * h:.3g} Nmm, "
                  f"Gegenmoment der Lager = {-_M:.3g} Nmm. Gleichgewicht!")
        else:
            print("R stimmt noch nicht.")
    except NameError:
        print("Es gibt noch kein R (Teil f).")

    try:
        _N = np.ravel(N_liste)
        # Stabkraft hängt nicht davon ab, ob man (a, c) oder (c, a) schreibt
        _N_dict = {tuple(sorted(p)): n for p, n in zip(_st_r, _N_r)}
        _st_list = [tuple(sorted((int(a), int(c)))) for a, c in staebe]
        _N_sorted = np.array([_N_dict[p] for p in _st_list])
        if len(_N) != len(_st_list):
            print("N_liste sollte so viele Einträge haben wie staebe.")
        elif np.allclose(_N, _N_sorted, atol=1e-6):
            print(f"Teil g richtig! Größte Zugkraft {_N.max():.0f} N, größte "
                  f"Druckkraft {_N.min():.0f} N, beide unten in den Eckstielen.")
        elif np.allclose(_N, -_N_sorted, atol=1e-6):
            print("N_liste: Die Vorzeichen sind vertauscht. Zug = positiv.")
        else:
            print("N_liste stimmt noch nicht.")
    except NameError:
        print("Es gibt noch keine N_liste (Teil g).")
elif _ok_a or _ok_b:
    print("(Teil c bis g werden geprüft, sobald knoten UND staebe stimmen.)")

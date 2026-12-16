"""
Aufgabe 11: Vom Federelement zum Stab

Ab jetzt rechnen wir mit echten Bauteilen statt mit Federn. Gute Nachricht:
Ein Stab, der nur gezogen oder gedrückt wird, IST eine Feder. Seine
Federsteifigkeit kommt aus Material und Form:

        k = E * A / L

    E  E-Modul: wie steif das Material ist     Stahl: 210000 N/mm² (= MPa)
    A  Querschnittsfläche                      hier: 100 mm² (1 cm²)
    L  Länge des Stabs                         hier: 1000 mm

Einheiten in diesem Kurs: Kraft in N, Länge in mm, Spannung in N/mm² = MPa.

    Decke ▓▓▓▓▓
            ●  Knoten 0 (fest)
            |
            |   Stahlstab, 1000 mm lang
            |
            ●  Knoten 4 (unten)
            ↓  F = 21000 N

Der Stab hängt an der Decke, unten zieht F. Die x-Achse zeigt nach UNTEN,
u ist also die Verschiebung nach unten.

------------------------------------------------------------------------
Teil a) Ein Stab als eine Feder.
    Rechne die Federsteifigkeit k_stab = E * A / L aus und damit die
    Verschiebung des unteren Endes u_ende (wie in Aufgabe 4: F = k * u).
    VORHER per Hand: Was erwartest du für u_ende?
    Variablen: k_stab, u_ende

Teil b) Den Stab in 4 Elemente zerlegen.
    So macht es FEM: Der Stab wird in kurze Stücke (Elemente) geteilt.
    Knoten 0 bis 4, jedes Element ist L_e = L / 4 lang:

        0 ──── 1 ──── 2 ──── 3 ──── 4  → F
           e0     e1     e2     e3

    Jedes Element ist eine Feder mit k = E * A / L_e.
    - K (5x5) assemblieren wie in Aufgabe 5
    - Knoten 0 ist fest, also frei = [1, 2, 3, 4]
    - F_ext = Kraft F an Knoten 4
    - mit np.linalg.solve lösen (der Stab ist linear, Newton ist nicht nötig)
    - Ergebnis in den Vektor u (5 Einträge, u[0] = 0)
    VORHER überlegen: Wie verteilt sich die Verschiebung über die Knoten?
    Variablen: K, u

Teil c) Dehnung und Spannung (Erklärung im Chat).
    Für jedes Element (n1, n2):
        Dehnung    eps   = (u[n2] - u[n1]) / L_e    Verlängerung pro Länge,
                                                    ohne Einheit
        Spannung   sigma = E * eps                  Kraft pro Fläche, in MPa
        Stabkraft  N     = sigma * A                in N
    Speichere die Werte der 4 Elemente in den Listen eps_liste, sigma_liste
    und N_liste.
    Prüf per Hand: Welche Spannung muss rauskommen? (Tipp: sigma = F / A)

Teil d) Eigengewicht: eine verteilte Last (Erklärung im Chat).
    Jetzt hängt der Stab nur unter seinem eigenen Gewicht, F = 0.
    Das Gewicht ist über die ganze Länge verteilt: q = 10 N pro mm Stab.
    FEM kann aber nur Kräfte an KNOTEN. Also teilt man das Gewicht jedes
    Elements auf seine zwei Knoten auf: jeder bekommt die Hälfte.

        Gewicht eines Elements:  q * L_e
        -> an n1 kommt q * L_e / 2, an n2 kommt q * L_e / 2 dazu

    Knoten in der Mitte gehören zu zwei Elementen, bekommen also zweimal
    eine Hälfte (wie bei der Assemblierung!).
    - Lastvektor F_eg mit einer Schleife über die Elemente bauen
    - mit demselben K lösen, Ergebnis in u_eg (5 Einträge)
    - Spannungen der 4 Elemente in sigma_eg_liste
    Frage: In welchem Element ist die Spannung am größten, und warum?
    Variablen: F_eg, u_eg, sigma_eg_liste

Bonus (ohne Check): Löse Teil b mit deinem newton aus Aufgabe 10.
    Wie viele Schritte braucht er bei einem linearen Problem, und warum?
------------------------------------------------------------------------
"""
import numpy as np

E = 210000.0    # N/mm², Stahl
A = 100.0       # mm²
L = 1000.0      # mm, ganzer Stab
F = 21000.0     # N, Kraft am unteren Ende (Teil a bis c)
q = 10.0        # N/mm, Eigengewicht pro Länge (Teil d)

n_elemente = 4
L_e = L / n_elemente
elemente = [(0, 1), (1, 2), (2, 3), (3, 4)]

# --- dein Code ab hier ---



# --- Check (nicht ändern) ---
_k_richtig = E * A / L
_u_richtig = F / _k_richtig

# Teil a
try:
    if abs(k_stab - _k_richtig) > 1e-6:
        print(f"k_stab stimmt noch nicht: {float(k_stab)}. Formel: E * A / L")
    elif abs(u_ende - _u_richtig) > 1e-9:
        print(f"k_stab stimmt, aber u_ende nicht: {float(u_ende)}")
    else:
        print(f"Teil a richtig! k = {_k_richtig:.0f} N/mm, u_ende = {_u_richtig:.3f} mm")
except NameError:
    print("Es gibt noch keine Variablen k_stab und u_ende (Teil a).")

# Teil b
try:
    _u = np.ravel(u)
    _u_b = np.linspace(0.0, _u_richtig, n_elemente + 1)
    if len(_u) != n_elemente + 1:
        print(f"u sollte {n_elemente + 1} Einträge haben (einen pro Knoten), "
              f"hat aber {len(_u)}. Hast du nur die freien Knoten gespeichert?")
    elif np.allclose(_u, _u_b):
        print(f"Teil b richtig! u = {np.round(_u, 4)}")
        print("    Am Ende dasselbe wie mit einem Element. Das ist kein Zufall!")
    elif np.allclose(_u, _u_b * n_elemente):
        print("u ist 4-mal zu groß. Hast du für jedes Element E*A/L statt E*A/L_e benutzt?")
    else:
        print("u stimmt noch nicht. Dein u =", np.round(_u, 4))
except NameError:
    print("Es gibt noch keinen Vektor u (Teil b).")

# Teil c
try:
    _eps = np.ravel(eps_liste)
    _sig = np.ravel(sigma_liste)
    _N = np.ravel(N_liste)
    _eps_r = _u_richtig / L
    if len(_eps) != n_elemente or len(_sig) != n_elemente or len(_N) != n_elemente:
        print("eps_liste, sigma_liste und N_liste sollten je 4 Einträge haben "
              "(einen pro Element).")
    elif np.allclose(_eps, _eps_r * L_e):
        print("Die Dehnung ist zu groß: Hast du durch L_e geteilt? "
              "Dehnung = Verlängerung / Länge.")
    elif not np.allclose(_eps, _eps_r):
        print("eps_liste stimmt noch nicht:", np.round(_eps, 6))
    elif not np.allclose(_sig, E * _eps_r):
        print("eps stimmt, sigma noch nicht:", np.round(_sig, 3))
    elif not np.allclose(_N, F):
        print("eps und sigma stimmen, N noch nicht:", np.round(_N, 3))
    else:
        print(f"Teil c richtig! eps = {_eps_r:.4f}, sigma = {E * _eps_r:.0f} MPa, "
              f"N = {F:.0f} N in jedem Element")
except NameError:
    print("Es gibt noch keine eps_liste, sigma_liste, N_liste (Teil c).")

# Teil d: exakte Lösung des hängenden Stabs unter Eigengewicht
#   u(x) = q / (E A) * (L x - x²/2),   sigma(x) = q (L - x) / A
try:
    _x = np.linspace(0.0, L, n_elemente + 1)
    _u_exakt = q / (E * A) * (L * _x - _x**2 / 2)
    _F_richtig = np.full(n_elemente + 1, q * L_e)
    _F_richtig[0] = _F_richtig[-1] = q * L_e / 2
    _F_falsch = np.full(n_elemente + 1, q * L_e)   # Endknoten mit voller Last
    _Fe = np.ravel(F_eg)
    _ue = np.ravel(u_eg)
    if len(_Fe) != n_elemente + 1:
        print(f"F_eg sollte {n_elemente + 1} Einträge haben (einen pro Knoten).")
    elif np.allclose(_Fe[1:], _F_falsch[1:]):
        print("F_eg: Der unterste Knoten (Knoten 4) gehört nur zu EINEM Element. "
              "Bekommt er wirklich ein ganzes Element-Gewicht?")
    elif not np.allclose(_Fe[1:], _F_richtig[1:]):
        print(f"F_eg stimmt noch nicht: {np.round(_Fe, 2)}. Zusammen sollten alle "
              f"Knoten das ganze Gewicht q * L = {q * L:.0f} N tragen.")
    elif not np.allclose(_ue, _u_exakt):
        print("u_eg stimmt noch nicht. Dein u_eg =", np.round(_ue, 5))
    else:
        print(f"Teil d richtig! u_eg = {np.round(_ue, 5)}")
        print("    Die Knotenwerte sind sogar EXAKT gleich der Formel aus der "
              "Mechanik-Vorlesung. (Das gilt nur in 1D.)")
        try:
            _s = np.ravel(sigma_eg_liste)
            _xm = (np.arange(n_elemente) + 0.5) * L_e
            if np.allclose(_s, q * (L - _xm) / A):
                print(f"    sigma_eg = {np.round(_s, 2)} MPa: pro Element konstant, "
                      "oben am größten.")
            else:
                print("    sigma_eg_liste stimmt noch nicht:", np.round(_s, 3))
        except NameError:
            print("    Es fehlt noch sigma_eg_liste.")
except NameError:
    print("Es gibt noch kein F_eg und u_eg (Teil d).")

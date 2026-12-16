"""
Aufgabe 19: Hauptspannungen und Von-Mises-Spannung

Am Ende einer FEM-Rechnung will man wissen: Hält das Bauteil? Dafür hat
man in jedem Punkt eine 3x3-Spannungsmatrix mit 6 verschiedenen Zahlen.
Aber die Streckgrenze von Stahl ist EINE Zahl (z. B. 235 MPa).
Wie vergleicht man 6 Zahlen mit einer?

Zwei Werkzeuge:
    Hauptspannungen  die Spannungen in den "natürlichen" Richtungen,
                     in denen es keine Schubspannung gibt
    Von Mises        eine Vergleichsspannung: eine einzige Zahl, die man
                     mit der Streckgrenze vergleichen kann. Das ist die
                     bunte Farbe in fast jedem FEM-Bild.

------------------------------------------------------------------------
Teil a) Hauptspannungen (Erklärung im Chat).
    Für die Spannung S_a unten:
        haupt = np.linalg.eigvalsh(S_a)
    eigvalsh rechnet die Eigenwerte einer symmetrischen Matrix aus.
    Für Spannungen heißen sie Hauptspannungen.
    VORHER überlegen: S_a hat Schub s12 = 50. Was passiert, wenn man das
    kleine Würfelchen im Bauteil um 45° dreht?
    Variable: haupt

Teil b) Hauptrichtungen.
        werte, richtungen = np.linalg.eigh(S_a)
    Die Spalte richtungen[:, i] gehört zum Wert werte[i].
    Speichere die Richtung der GRÖSSTEN Hauptspannung in richtung_max.
    Frage: In welche Richtung zeigt sie? Passt das zu "um 45° drehen"?
    Variable: richtung_max

Teil c) Von-Mises-Spannung.
    def von_mises(S):
        sigma_v = Wurzel aus ( s11² + s22² + s33²
                               - s11*s22 - s22*s33 - s33*s11
                               + 3 * (s12² + s23² + s13²) )
    (s11 = S[0,0], s12 = S[0,1] usw.)
    Teste selbst die drei Fälle unten (S_zug, S_schub, S_druck_allseitig).
    VORHER: Bei S_zug muss genau die Zugspannung rauskommen, warum?

Teil d) Von Mises aus den Hauptspannungen.
    Mit den Hauptspannungen s1, s2, s3 geht es kürzer:
        sigma_v = Wurzel aus ( 0.5 * ((s1-s2)² + (s2-s3)² + (s3-s1)²) )
    Schreib  def von_mises_haupt(s1, s2, s3):  und prüf mit S_a, dass beide
    Formeln dasselbe geben.
    Frage: Bei S_druck_allseitig sind alle drei gleich, also sigma_v = 0.
    Was heißt das für ein U-Boot in 10 km Tiefe?

Teil e) Hält das Bauteil?
    Baustahl S235 hat die Streckgrenze Re = 235 MPa.
    Sicherheit = Re / sigma_v
    Rechne die Sicherheit für S_a aus. Ab 1 fängt der Stahl an zu fließen,
    in der Praxis will man meistens mindestens 1.5.
    Variable: sicherheit

Teil f) Zurück zum Zugstab.
    Kopier lame und spannung aus Aufgabe 18. Rechne mit eps_zug aus
    Aufgabe 18 Teil c die Spannung aus und davon die Von-Mises-Spannung.
    Variable: sv_zug
------------------------------------------------------------------------
"""
import numpy as np

E = 210000.0   # N/mm²
nu = 0.3
Re = 235.0     # MPa, Streckgrenze S235

S_a = np.array([[100.0, 50.0, 0.0],
                [50.0, 100.0, 0.0],
                [0.0, 0.0, 0.0]])
S_zug = np.diag([210.0, 0.0, 0.0])
S_schub = np.array([[0.0, 100.0, 0.0],
                    [100.0, 0.0, 0.0],
                    [0.0, 0.0, 0.0]])
S_druck_allseitig = np.diag([-100.0, -100.0, -100.0])
eps_zug = np.diag([0.001, -0.0003, -0.0003])

# --- dein Code ab hier ---



# --- Check (nicht ändern) ---
def _vm_ref(S):
    return np.sqrt(S[0, 0]**2 + S[1, 1]**2 + S[2, 2]**2
                   - S[0, 0] * S[1, 1] - S[1, 1] * S[2, 2] - S[2, 2] * S[0, 0]
                   + 3 * (S[0, 1]**2 + S[1, 2]**2 + S[0, 2]**2))


# Teil a
try:
    if np.allclose(np.sort(np.ravel(haupt)), [0.0, 50.0, 150.0]):
        print("Teil a richtig! Hauptspannungen 150, 50 und 0 MPa. Der Schub ist "
              "verschwunden.")
    else:
        print("haupt stimmt noch nicht:", np.ravel(haupt))
except NameError:
    print("Es gibt noch keine Variable haupt (Teil a).")

# Teil b
try:
    _r = np.ravel(richtung_max)
    if len(_r) == 3 and abs(abs(_r @ np.array([1.0, 1.0, 0.0])) / np.sqrt(2) - 1) < 1e-9:
        print("Teil b richtig! Die größte Hauptspannung zeigt unter 45° zwischen x und y.")
    elif len(_r) == 3 and abs(abs(_r @ np.array([1.0, -1.0, 0.0])) / np.sqrt(2) - 1) < 1e-9:
        print("Das ist die Richtung der Hauptspannung 50. eigh sortiert aufsteigend: "
              "Welche Spalte gehört zum größten Wert?")
    elif len(_r) == 3 and abs(abs(_r[2]) - 1) < 1e-9:
        print("Das ist die z-Richtung (Hauptspannung 0). eigh sortiert aufsteigend.")
    else:
        print("richtung_max stimmt noch nicht. Nimmst du eine SPALTE von richtungen?",
              _r)
except NameError:
    print("Es gibt noch keine Variable richtung_max (Teil b).")

# Teil c
try:
    _faelle = [(S_zug, 210.0, "S_zug"), (S_schub, np.sqrt(3) * 100.0, "S_schub"),
               (S_druck_allseitig, 0.0, "S_druck_allseitig"), (S_a, _vm_ref(S_a), "S_a")]
    _ok = True
    for _S, _soll, _name in _faelle:
        _ist = float(von_mises(_S))
        if abs(_ist - _soll) > 1e-9:
            print(f"von_mises({_name}) gibt {_ist:.3f}, richtig wäre {_soll:.3f}.")
            if _name == "S_schub":
                print("    Tipp: Der Faktor 3 vor den Schubspannungen?")
            _ok = False
            break
    if _ok:
        print(f"Teil c richtig! Zug: 210, Schub 100: {np.sqrt(3) * 100:.1f}, "
              "allseitiger Druck: 0 MPa.")
except NameError:
    print("Es gibt noch keine Funktion von_mises (Teil c).")

# Teil d
try:
    _h = np.linalg.eigvalsh(S_a)
    _v = float(von_mises_haupt(*_h))
    if abs(_v - _vm_ref(S_a)) < 1e-9:
        print(f"Teil d richtig! Beide Formeln geben {_v:.2f} MPa für S_a.")
    else:
        print(f"von_mises_haupt gibt {_v:.3f}, die Formel aus Teil c "
              f"{_vm_ref(S_a):.3f}.")
except NameError:
    print("Es gibt noch keine Funktion von_mises_haupt (Teil d).")

# Teil e
try:
    _si = Re / _vm_ref(S_a)
    if abs(sicherheit - _si) < 1e-9:
        print(f"Teil e richtig! Sicherheit = {_si:.2f}: Das Bauteil hält, mit Reserve.")
    elif abs(sicherheit - 1 / _si) < 1e-9:
        print("sicherheit ist der Kehrwert. Re / sigma_v, nicht umgekehrt.")
    else:
        print(f"sicherheit stimmt noch nicht: {float(sicherheit):.3f}")
except NameError:
    print("Es gibt noch keine Variable sicherheit (Teil e).")

# Teil f
try:
    if abs(sv_zug - 210.0) < 1e-6:
        print("Teil f richtig! Im Zugstab ist die Von-Mises-Spannung genau die "
              "Zugspannung (210 MPa).")
    else:
        print(f"sv_zug stimmt noch nicht: {float(sv_zug):.3f}")
except NameError:
    print("Es gibt noch keine Variable sv_zug (Teil f).")

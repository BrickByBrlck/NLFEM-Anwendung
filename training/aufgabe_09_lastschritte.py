"""
Aufgabe 9: Lastschritte und Kraft-Weg-Kurve

Gleiche Kette wie in Aufgabe 8, aber jetzt mit einer SEHR großen Kraft:

    Knoten:  0 (Wand)      1          2
             ●───Feder 1───●───Feder 2───●  → F_max = 100000 N

------------------------------------------------------------------------
Teil a) Experiment: Was passiert bei großer Kraft?
    Kopier aus Aufgabe 8 die vier Funktionen und deine Newton-Schleife
    (höchstens 20 Durchläufe, mit Warnung).
    Lass sie nacheinander laufen für F = 10, F = 1000 und F = 100000
    (einfach die Zahl in F_ext ändern und neu starten).
    Schreib dir auf: Wie viele Newton-Schritte braucht es jeweils?
    Was passiert bei F = 100000?

Teil b) Lastschritte (Erklärung im Chat).
    Statt die volle Kraft auf einmal aufzubringen, steigert man sie in
    gleich großen Stufen. Bei 10 Stufen:
        Stufe 1:   F = 0.1 * F_max
        Stufe 2:   F = 0.2 * F_max
        ...
        Stufe 10:  F = 1.0 * F_max
    Die Zahl 0.1, 0.2, ... heißt LASTFAKTOR (lam, kurz für lambda).
    In jeder Stufe läuft deine Newton-Schleife aus Aufgabe 8.

    Aufbau: zwei Schleifen ineinander.
        u = np.zeros(3)
        for stufe in range(1, n_stufen + 1):
            lam = stufe / n_stufen
            F_ext = ...                  (Kraft dieser Stufe an Knoten 2)
            ... deine Newton-Schleife aus Aufgabe 8 ...
            print(stufe, lam, Anzahl der Newton-Schritte)

    Wichtig:
        - u wird NICHT in jeder Stufe auf 0 zurückgesetzt. Überleg vorher:
          Warum ist das gut? (Frage im Chat)
        - gefunden = False muss in JEDER Stufe neu gesetzt werden.
          Wo muss die Zeile also stehen?

Teil c) Kraft-Weg-Kurve.
    Merk dir in jeder Stufe die Kraft und die Verschiebung von Knoten 2:
        vor der Stufen-Schleife:   F_liste = [0.0]     (Startpunkt: keine
                                   u2_liste = [0.0]     Kraft, keine Verschiebung)
        am Ende jeder Stufe:       F_liste.append(...)
                                   u2_liste.append(...)
    Dann zeichnen (das ist reines Werkzeug, darf so übernommen werden):
        import matplotlib.pyplot as plt
        plt.plot(u2_liste, F_liste, "o-")
        plt.xlabel("Verschiebung u2 [mm]")
        plt.ylabel("Kraft F [N]")
        plt.title("Kraft-Weg-Kurve der Federkette")
        plt.grid()
        plt.show()
    (Der Check unten läuft erst, wenn du das Fenster mit der Kurve schließt.)

Teil d) Nachdenken (Antworten im Chat):
    1. Warum braucht die erste Stufe viel mehr Newton-Schritte als die
       anderen?
    2. Woran siehst du in der Kurve, dass die Federn steifer werden?
    3. Die Steigung der Kurve an einem Punkt: Wie heißt sie? Du kennst
       den Begriff schon aus Aufgabe 6.
------------------------------------------------------------------------
"""
import numpy as np
import matplotlib.pyplot as plt

k = 100.0       # N/mm, beide Federn gleich
alpha = 5000.0  # N/mm^3, beide Federn gleich
F_max = 100000.0  # N, volle Kraft an Knoten 2
n_stufen = 100
F=np.array([0,0,F_max])
elemente = [(0, 1), (1, 2)]   # Feder 1: Knoten 0-1, Feder 2: Knoten 1-2
frei = [1, 2]                 # Knoten 0 hängt an der Wand

# --- dein Code ab hier ---

def kraft(d):
    return k*d+alpha*d**3

def tangente(d):
    return k+3*alpha*d**2

def f_int(u):
    ergebnis=np.zeros(3)
    for n1,n2 in elemente:
        d = u[n2] - u[n1]
        N = kraft(d)
        ergebnis[n1]-=N
        ergebnis[n2]+=N

    return ergebnis
def K_T(u): 
    K=np.zeros((3,3))
    for n1,n2 in elemente:
        d=u[n2]-u[n1]
        
        kt=tangente(d)*np.array([[1,-1],[-1,1]])
        K[np.ix_([n1,n2],[n1,n2])]+=kt
    return K
u=np.zeros(3)

def newton(u):
    R=f_int(u)-F_ext
    K_frei=K_T(u)[np.ix_(frei,frei)]
    du=np.linalg.solve(K_frei,-R[frei])
    u[frei]=u[frei]+du
    return u
F_liste=[0.0]
u2_liste = [0.0]
for stufe in range(1,n_stufen+1):
    lam=stufe/n_stufen
    F_ext=F*lam
    gefunden=False
    for i in range(20):
    
        R=f_int(u)-F_ext
        if np.linalg.norm(R[frei])<1e-10:
            print("Stufe",stufe,"R ist nach:",i,"Schritten konvergiert")
            gefunden=True
       
            break
        u=newton(u)
        
    if not gefunden:
        print("R ist nicht konvergiert")
    F_liste.append(F_ext[2])
    u2_liste.append(float(u[2]))
print(u2_liste)


plt.plot(u2_liste, F_liste, "o-")
plt.xlabel("Verschiebung u2 [mm]")
plt.ylabel("Kraft F [N]")
plt.title("Kraft-Weg-Kurve der Federkette")
plt.grid()
plt.show()
# --- Check (nicht ändern) ---
try:
    F_werte = np.ravel(F_liste)
    u2_werte = np.ravel(u2_liste)
    if len(F_werte) != len(u2_werte):
        print("F_liste und u2_liste sind unterschiedlich lang:",
              len(F_werte), "und", len(u2_werte))
    elif len(F_werte) < n_stufen:
        print(f"Es sind erst {len(F_werte)} Punkte gespeichert. "
              f"Erwartet: einer pro Stufe ({n_stufen}), gern plus Startpunkt 0.")
    elif abs(F_werte[-1] - F_max) > 1e-6:
        print("Der letzte Punkt sollte bei voller Kraft F_max liegen. "
              "Dein letzter F-Wert:", F_werte[-1])
    else:
        # In der Kette trägt jede Feder die volle Kraft (Aufgabe 7),
        # also ist jede Feder um d = u2 / 2 gedehnt.
        d = u2_werte / 2
        fehler = np.abs(k * d + alpha * d**3 - F_werte)
        if np.all(fehler < 1e-6 * np.maximum(1.0, F_werte)):
            print(f"Richtig! Alle {len(F_werte)} Punkte der Kurve sind im Gleichgewicht.")
            print(f"Bei voller Last: u2 = {u2_werte[-1]:.6f} mm")
            print(f"Zum Vergleich linear (alpha = 0): u2 = {2 * F_max / k:.1f} mm")
        else:
            schlecht = np.argmax(fehler)
            print(f"Punkt {schlecht} ist nicht im Gleichgewicht: "
                  f"F = {F_werte[schlecht]}, u2 = {u2_werte[schlecht]}")
except NameError:
    print("Es gibt noch keine F_liste und u2_liste (Teil c).")

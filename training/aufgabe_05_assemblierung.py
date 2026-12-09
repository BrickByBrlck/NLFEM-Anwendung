"""
Aufgabe 5: K automatisch zusammenbauen (Assemblierung)

In Aufgabe 4 hast du K von Hand hingeschrieben. Jetzt soll Python K selbst
aus den einzelnen Federn zusammenbauen. Genau so macht es jeder FEM-Code.

Neu: Die Wand bekommt auch einen Knoten (Knoten 0). So sind alle Federn
gleich und es gibt keinen Sonderfall mehr:

    Knoten:  0 (Wand)    1        2        3
             ●───k1───●───k2───●───k3───●  → F
    Index:   0          1        2        3

Feder 1 verbindet Knoten 0 und 1
Feder 2 verbindet Knoten 1 und 2
Feder 3 verbindet Knoten 2 und 3

------------------------------------------------------------------------
Teil a) Per Hand assemblieren
    - K_voll = 4x4 Nullmatrix
    - Für jede Feder: ke = k * [[1,-1],[-1,1]]
      und die 4 Einträge von ke an die richtigen Stellen in K_voll addieren:
          K_voll[i, i] += ...
          K_voll[i, j] += ...
          ...
      (i, j = die beiden Knoten der Feder)
    - print(K_voll)

Teil b) Randbedingung: Knoten 0 sitzt an der Wand, u0 = 0.
    Er ist also keine Unbekannte. Streich Zeile 0 und Spalte 0 aus K_voll:
          K = K_voll[1:, 1:]
    Vergleich K mit deiner Matrix aus Aufgabe 4. Sie sollte gleich sein!

Teil c) Lösen wie in Aufgabe 4 -> Ergebnis in Variable u (3 Werte).

Teil d) (Bonus) Ersetz die Zeilen aus Teil a durch eine for-Schleife über
    diese Liste:
          elemente = [(0, 1, k1), (1, 2, k2), (2, 3, k3)]
    Dann funktioniert dein Code für beliebig viele Federn.
------------------------------------------------------------------------
"""
import numpy as np

k1 = 100.0
k2 = 200.0
k3 = 50.0
F_last = 10.0
# Achtung: diesmal sind die Federn unterschiedlich steif!
# Überleg vorher: Um wie viel verlängert sich jede Feder?
# 
# --- dein Code ab hier ---
elemente = [(0, 1, k1), (1, 2, k2), (2, 3, k3)]
K_voll=np.zeros((4,4))
ke=np.array([[1,-1],[-1,1]])
for n1,n2,k in elemente:
    # K_voll[elemente[i][0]:elemente[i][1]+1,elemente[i][0]:elemente[i][1]+1]+=elemente[i][2]*ke
    K_voll[np.ix_([n1,n2],[n1,n2])]+=k*ke
K=K_voll[1:,1:]
print(K)

# K_voll=np.zeros((4,4))
# ke=np.array([[1,-1],[-1,1]])
# K_voll[0:2,0:2]+=k1*ke
# K_voll[1:3,1:3]+=k2*ke
# K_voll[2:4,2:4]+=k3*ke
# K=K_voll[1:,1:]
# F=np.array([[0],[0],[F_last]])
# u=np.linalg.solve(K,F)
# print(K)

# --- Check (nicht ändern) ---
try:
    K_richtig = np.array([[k1 + k2, -k2, 0],
                          [-k2, k2 + k3, -k3],
                          [0, -k3, k3]])
    if np.allclose(K, K_richtig):
        print("K ist richtig!")
    else:
        print("K stimmt noch nicht. Dein K =\n", K)
except NameError:
    print("Es gibt noch keine Variable K.")

try:
    u_erwartet = np.array([F_last / k1,
                           F_last / k1 + F_last / k2,
                           F_last / k1 + F_last / k2 + F_last / k3])
    if np.allclose(np.ravel(u), u_erwartet):
        print("u ist richtig! u =", np.ravel(u))
    else:
        print("u stimmt noch nicht. Dein u =", np.ravel(u))
except NameError:
    print("Es gibt noch keine Variable u.")

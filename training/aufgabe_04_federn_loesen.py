"""
Aufgabe 4: Drei Federn mit Zahlen lösen

    Wand |──k1──●──k2──●──k3──●  → F
                u1     u2     u3

Werte: k1 = k2 = k3 = 100 N/mm,  F = 10 N

a) Schreib die Matrix K (die du schon aufgestellt hast) als numpy-Array hin.
b) Schreib den Lastvektor F als numpy-Array hin.
c) Löse K * u = F mit np.linalg.solve.
d) Gib u aus.

Überleg dir VORHER: Jede Feder trägt 10 N. Um wie viel verlängert sich jede?
Wo müssten u1, u2, u3 dann landen?
Deine Erwartung: u1 = ..., u2 = ..., u3 = ...
"""
import numpy as np

k1 = 100.0
k2 = 100.0
k3 = 100.0
F_last = 10.0

# --- dein Code ab hier ---
K=np.array([[k1+k2, -k2, 0],[-k2, k2+k3, -k3],[0, -k3, k3]])
F=np.array([0, 0, F_last])
u=np.linalg.solve(K,F)
print(u)

# --- Check (nicht ändern) ---
# Damit der Check läuft, muss dein Ergebnis in der Variable u stehen.
try:
    u_erwartet = np.array([F_last / k1,
                           F_last / k1 + F_last / k2,
                           F_last / k1 + F_last / k2 + F_last / k3])
    if np.allclose(np.ravel(u), u_erwartet):
        print("Richtig! u =", np.ravel(u))
    else:
        print("Noch nicht richtig. Dein u =", np.ravel(u))
except NameError:
    print("Es gibt noch keine Variable u.")

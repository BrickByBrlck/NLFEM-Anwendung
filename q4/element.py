"""
4-Knoten-Kontinuumselement (Q4) mit grossen Deformationen, 2D, 8 Freiheitsgrade.

Das ist das Gegenstueck zu stab/element.py -- dieselbe Aufgabe (f_int und K_e eines
Elements), aber fuer ein Stueck Flaeche statt fuer einen Stab. Neu ist, dass
die Verzerrung im Element nicht mehr ueberall gleich ist. Deshalb wird an
mehreren Punkten (den Gauss-Punkten) ausgewertet und aufsummiert.

Eingaben eines Elements:
    X_e (4, 2)  Referenzkoordinaten der 4 Knoten, Zeile I = [X, Y] von Knoten I
    u_e (4, 2)  Verschiebungen der 4 Knoten,      Zeile I = [ux, uy]
Reihenfolge der 8 Freiheitsgrade: [u0x, u0y, u1x, u1y, u2x, u2y, u3x, u3y]
(das ist genau u_e.reshape(8)).

------------------------------------------------------------------------------
Teil A -- Geometrie: vom Referenzelement zum echten Element
------------------------------------------------------------------------------
Das echte Element entsteht aus dem Referenzquadrat durch die Abbildung

    X(xi, eta) = Summe_I  N_I(xi, eta) * X_I

Ihre Ableitung ist die Jacobi-Matrix (2x2):

    J[i, j] = dX_i / dxi_j        =>   J = X_e.T @ dN_dxi

det(J) ist das Flaechenverhaeltnis: ein Stueckchen dxi*deta im Referenzelement
entspricht det(J)*dxi*deta im echten Element.

Die Ansatzfunktionen kennst du nur als Funktion von (xi, eta). Gebraucht werden
aber ihre Ableitungen nach den echten Koordinaten X. Kettenregel:

    dN_dX = dN_dxi @ inv(J)        (4, 2), Zeile I = [dN_I/dX, dN_I/dY]

------------------------------------------------------------------------------
Teil B -- Kinematik an einem Punkt
------------------------------------------------------------------------------
    F = I + Summe_I  u_I (x) dN_I/dX     =>   F = I + u_e.T @ dN_dX      (2x2)
    E = 0.5 * (F.T @ F - I)                                            (2x2)

Das ist U1, nur dass F jetzt aus Knotenverschiebungen kommt.

------------------------------------------------------------------------------
Teil C -- B-Matrix (3, 8)
------------------------------------------------------------------------------
B verbindet eine kleine Aenderung der Knotenverschiebungen mit der Aenderung
der Verzerrung in Voigt-Schreibweise:

    delta E_voigt = B @ delta u_e          E_voigt = [E_11, E_22, 2*E_12]

Fuer Knoten I mit a = dN_I/dX und b = dN_I/dY belegt B die Spalten 2I und 2I+1:

                  Spalte 2I              Spalte 2I+1
    Zeile 0:      F11 * a                F21 * a
    Zeile 1:      F12 * b                F22 * b
    Zeile 2:      F11 * b + F12 * a      F21 * b + F22 * a

(F11 = F[0,0], F12 = F[0,1], F21 = F[1,0], F22 = F[1,1].)
B haengt ueber F von der Verschiebung ab. Beim Stab war das der Vektor d.

------------------------------------------------------------------------------
Teil D -- Elementvektor und Elementmatrix: Summe ueber die Gauss-Punkte
------------------------------------------------------------------------------
An jedem Gauss-Punkt g:  dN_dX, detJ, F, E, S, B wie oben. Dann mit der
Dicke t (thickness) und dem Gewicht w_g:

    f_int  = Summe_g  B.T @ S_voigt             * detJ * w_g * t      (8,)
    K_mat  = Summe_g  B.T @ C_voigt @ B         * detJ * w_g * t      (8, 8)

Geometrischer Anteil: erst die 4x4-Matrix

    G = dN_dX @ S @ dN_dX.T          (G[I, J] = dN_I . S . dN_J)

dann jeden Eintrag G[I, J] auf die x-x- und die y-y-Position der Knoten I, J:

    K_geo[2I,   2J  ] += G[I, J] * detJ * w_g * t
    K_geo[2I+1, 2J+1] += G[I, J] * detJ * w_g * t

    K_e = K_mat + K_geo

Vergleich mit dem Stab: dort war K_mat = (A*Ct/L0) * outer(v, v) und
K_geo = (N/L0) * Block-Einheitsmatrizen. Hier steht B an der Stelle von v,
C an der Stelle von Ct, und die Spannung S an der Stelle der Stabkraft N.
"""
import numpy as np

from q4 import shape
from q4 import material


# --- Teil A: Geometrie ---

def jacobian(X_e: np.ndarray, dN_dxi: np.ndarray) -> np.ndarray:
    """J (2, 2) mit J[i, j] = dX_i/dxi_j."""
    return X_e.T @ dN_dxi
    raise NotImplementedError("TODO: jacobian")


def physical_gradients(X_e: np.ndarray, xi: float, eta: float):
    """Ableitungen der Ansatzfunktionen nach X am Punkt (xi, eta).

    Rueckgabe: (dN_dX, detJ)
      dN_dX: (4, 2)  Zeile I = [dN_I/dX, dN_I/dY]
      detJ:  Zahl
    """
    dN_dxi_local = shape.shape_derivatives(xi,eta)
    J = jacobian(X_e,dN_dxi_local)
    detJ = np.linalg.det(J)
    J_inv = np.linalg.inv(J)
    dN_dX =dN_dxi_local @ J_inv
    return dN_dX, detJ


# --- Teil B: Kinematik ---

def deformation_gradient(u_e: np.ndarray, dN_dX: np.ndarray) -> np.ndarray:
    """F (2, 2) = I + u_e.T @ dN_dX."""
    I= np.eye(2)
      
    return  I + u_e.T @ dN_dX
    


def green_lagrange(F: np.ndarray) -> np.ndarray:
    """E (2, 2) = 0.5 * (F.T @ F - I)."""
    I= np.eye(2)

    return 0.5 * (F.T @ F - I)
    

# --- Teil C: B-Matrix ---

def b_matrix(F: np.ndarray, dN_dX: np.ndarray) -> np.ndarray:
    """B (3, 8), Belegung siehe Teil C oben."""

    B = np.zeros((3,8))
    F11, F21 = F[:, 0]
    F12, F22 = F[:, 1]

    a = dN_dX[:, 0]
    b = dN_dX[:, 1]

    B[0, 0::2] = F11 * a
    B[1, 0::2] = F12 * b
    B[2, 0::2] = F11 * b + F12 * a

    B[0, 1::2] = F21 * a
    B[1, 1::2] = F22 * b
    B[2, 1::2] = F21 * b + F22 * a

    return B


# --- Teil D: Elementvektor und Elementmatrix ---

def internal_force(X_e: np.ndarray, u_e: np.ndarray,
                   lam: float, mu: float, t: float) -> np.ndarray:
    """Interner Kraftvektor f_int (8,) des Elements."""
    f_int= np.zeros(8)
    points, weights = shape.gauss_points()

    for (xi, eta), w_g in zip(points, weights):
        dN_dX,detJ = physical_gradients(X_e,xi,eta)
        F = deformation_gradient(u_e,dN_dX)
        E = green_lagrange(F)
        B = b_matrix(F, dN_dX)

        S = material.stress(E, lam, mu)

        S_voigt = material.to_voigt(S)
        dV = detJ * t * w_g

        f_int += (B.T @ S_voigt) * dV


        return f_int

    raise NotImplementedError("TODO: internal_force")


def tangent_stiffness(X_e: np.ndarray, u_e: np.ndarray,
                      lam: float, mu: float, t: float) -> np.ndarray:
    """Elementtangente K_e (8, 8) = K_mat + K_geo."""

    K_e = np.zeros((8,8))

    points, weights = shape.gauss_points()

    C_voigt = material.tangent_voigt(lam, mu)

    for (xi, eta), w_g in zip(points, weights):     
        dN_dX,detJ = physical_gradients(X_e,xi,eta)
        F = deformation_gradient(u_e,dN_dX)
        E = green_lagrange(F)
        B = b_matrix(F, dN_dX)
        
        S = material.stress(E, lam, mu)
        dV = detJ * t * w_g
        
    


    
    raise NotImplementedError("TODO: tangent_stiffness")

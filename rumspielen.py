import numpy as np

A = np.arange(25).reshape(5, 5)   # Zahlen 0..15 als 4x4
print(A)

print("ohne ix_:", A[[0,1, 3], [0,1, 3]])          # nur 2 Werte
print("mit ix_:\n", A[np.ix_([0, 1,2,3], [0,1,2,3])]) # 2x2-Block
import numpy as np

scalars = np.loadtxt("restart000/scalars.txt")
Validate("Scalar times", scalars[:, 0].tolist())
Validate("Finite scalar diagnostics", bool(np.isfinite(scalars).all()))

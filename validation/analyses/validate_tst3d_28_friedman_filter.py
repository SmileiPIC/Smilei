import os, re, numpy as np
import happi

S = happi.Open(["./restart*"], verbose=False)

Uelm = np.array( S.Scalar.Uelm().getData() )
Ukin = np.array( S.Scalar.Ukin().getData() )

Validate("Number of scalar timesteps", len(Uelm))

# Without the Friedman filter, the numerical Cherenkov radiation makes the field energy
# grow to about 0.1 times the initial kinetic energy at the last timestep;
# with the filter, it stays at about 1e-3
Validate("Field energy below 5e-3 times the initial kinetic energy", np.max(Uelm/Ukin[0]) < 5.e-3)
Validate("Field energy over initial kinetic energy at the last timestep", Uelm[-1]/Ukin[0], 1.e-5)

Ey = np.array( S.Field(0, "Ey", timesteps=300).getData()[0] )
Validate("Ey field at the last timestep", Ey[::2,::2,::2], 1.e-3)

import os, re, numpy as np, math
import happi

S = happi.Open(["./restart*"], verbose=False)

# NUMBER OF TIMESTEPS
Validate("Number of timesteps", len(S.Scalar("Ubal_norm").getData()), 1)

# ENERGY BALANCE
Validate("Scalar Ubal_norm", S.Scalar("Ubal_norm").getData(), 1.e-4)

# FIELDS AND CURRENTS ON A LINE ALONG X, AT THE LAST ITERATION
# (removing the compensation pass changes them by about 1% of their maximum)
last_iteration = S.Probe(0, "Ex").getTimesteps()[-1]
for field, precision in [["Ex", 1.e-5], ["Ey", 1.e-4], ["Jx", 1.e-6], ["Jy", 1.e-6]]:
    Validate(field+" on the probe line at the last iteration", S.Probe(0, field, timesteps=last_iteration).getData()[0], precision)

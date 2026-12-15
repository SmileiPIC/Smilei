import os, re, numpy as np, math, h5py
import happi

S = happi.Open(["./restart*"], verbose=False)

# COMPARE THE FIELDS AT THE LAST ITERATION, ON A SUBGRID,
# in the plane of the polarization (theta=0) and in the perpendicular plane (theta=pi/2),
# since the laser is not cylindrically symmetric (LG modes with l=-1 and l=1)
for field in ["El", "Er", "Et"]:
    for theta, theta_name in [(0., "0"), (math.pi/2., "pi/2")]:
        field_subgrid = S.Field(0, field, theta=theta, timesteps=2000).getData()[0][::8,::4]
        Validate(field+" field subgrid at theta="+theta_name+" at iteration 2000", field_subgrid, 0.01)

# COMPARE THE ELECTROMAGNETIC ENERGY
Uelm = np.array(S.Scalar("Uelm").getData())
Validate("Scalar Uelm", Uelm, 0.01*np.max(Uelm))

# CHECK THE ENERGY OF THE LASER AGAINST THE ONE EXPECTED FROM THE COEFFICIENTS OF THE LG MODES
# Since the LG modes are normalized to 1 on each transverse plane, the laser energy in normalized units is
# 0.5 * sum over (p,l) of |C_pl|**2 * integral of |time_envelope(t)|**2 dt.
# It is compared to Uelm once the laser has been injected (the laser energy is then constant in vacuum).
coefficients_LG_modes              = S.namelist.coefficients_LG_modes
integral_of_squared_time_envelope  = S.namelist.integral_of_squared_time_envelope
expected_laser_energy              = 0.5 * sum( abs(coefficient)**2 for coefficient in coefficients_LG_modes.values() ) * integral_of_squared_time_envelope
times                              = np.array(S.Scalar("Uelm").getTimes())
end_of_injection                   = S.namelist.center_laser + 3.*S.namelist.laser_fwhm
ratio_of_Uelm_to_expected_energy   = np.mean(Uelm[times > end_of_injection]) / expected_laser_energy
print("Uelm after the injection / expected laser energy = %.4f" % ratio_of_Uelm_to_expected_energy)
Validate("Uelm after the injection / expected laser energy", ratio_of_Uelm_to_expected_energy, 0.01)
Validate("Uelm after the injection matches the expected laser energy within 2%", abs(ratio_of_Uelm_to_expected_energy-1.) < 0.02)

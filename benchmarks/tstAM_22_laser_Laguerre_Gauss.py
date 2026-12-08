############################# Input namelist for vacuum propagation
############################# of a laser defined as a sum of Laguerre-Gauss modes
############################# (LaserLaguerreGaussianAM) in cylindrical geometry
#
# The laser is the sum of four Laguerre-Gauss (LG) modes with complex coefficients,
# with azimuthal indices l = -1, 0, 1: all their contributions are in the azimuthal modes m = 0, 1, 2,
# so number_of_AM = 3 is enough.
# The coefficients are scaled to obtain a given laser energy.
# The time envelope is a Gaussian with a linear chirp (a complex time envelope).

import math
import numpy as np
import scipy.constants

##### Physical constants
lambda0             = 0.8e-6                    # laser wavelength, m
c                   = scipy.constants.c         # lightspeed, m/s
omega0              = 2*math.pi*c/lambda0       # laser angular frequency, rad/s
eps0                = scipy.constants.epsilon_0 # Vacuum permittivity, F/m
e                   = scipy.constants.e         # Elementary charge, C
me                  = scipy.constants.m_e       # Electron mass, kg
ncrit               = eps0*omega0**2*me/e**2    # Plasma critical number density, m-3
c_over_omega0       = lambda0/2./math.pi        # converts from c/omega0 units to m
reference_frequency = omega0                    # reference frequency, s-1
E0                  = me*omega0*c/e             # reference electric field, V/m
# reference energy density integrated over space, i.e. the unit of the energies integrated over the volume, like the scalar Uelm
reference_energy_density_integrated_over_space = me*c**2*ncrit*c_over_omega0**3 # J

##### Variables used for unit conversions
c_normalized        = 1.                        # speed of light in vacuum in normalized units
um                  = 1.e-6/c_over_omega0       # 1 micron in normalized units
meter               = 1./c_over_omega0          # 1 meter in normalized units
fs                  = 1.e-15*omega0             # 1 femtosecond in normalized units
mJ                  = 1.e-3/reference_energy_density_integrated_over_space # 1 millijoule in normalized units

#########################  Simulation parameters

##### mesh resolution and simulation window size
dx                  = 0.04*um                   # longitudinal mesh resolution
nx                  = 1536                      # number of mesh points in the longitudinal direction
Lx                  = nx * dx                   # longitudinal size of the simulation window

dr                  = 0.5*um                    # transverse mesh resolution
nr                  = 100                       # number of mesh points in the transverse direction
Lr                  = nr * dr                   # transverse size of the simulation window

##### Total simulation time
dt                  = 0.9*dx/c_normalized       # integration timestep
T_sim               = 2000*dt

######################### Main simulation definition block

Main(
    geometry               = "AMcylindrical",

    interpolation_order    = 2,

    timestep               = dt,
    simulation_time        = T_sim,

    cell_length            = [dx, dr],
    grid_length            = [Lx, Lr],

    number_of_AM           = 3,

    number_of_patches      = [64, 4],

    EM_boundary_conditions = [["silver-muller","silver-muller"],["buneman","buneman"],],

    solve_poisson          = False,
    print_every            = 100,

    reference_angular_frequency_SI = reference_frequency,
)

######################### Define a moving window
MovingWindow(
    time_start = Lx,
    velocity_x = c_normalized,
)

######################### Define the laser pulse

### laser parameters
omega                = omega0/omega0          # normalized laser frequency (=1 since its frequency omega0 is also the normalizing frequency)
waist                = 8.*um                  # waist of the LG modes at their focal plane
focus                = [40.*um]               # focal plane of the LG modes, inside the window
laser_fwhm_intensity = 20.*fs                 # fwhm duration of the intensity
laser_fwhm           = math.sqrt(2.)*laser_fwhm_intensity # fwhm duration of the field (of the modulus of the time envelope)
center_laser         = 1.8*laser_fwhm         # the time at which the laser peak enters the window from xmin
laser_energy         = 2.*mJ                  # laser energy

### Time envelope: Gaussian with a linear chirp,
# instantaneous frequency increasing linearly,
# with omega as instantaneous frequency at t=center_laser
omega_start            = 0.9*omega
omega_end              = 1.1*omega
chirp_rate             = -(omega_end - omega_start)/(4.*laser_fwhm)
gaussian_time_envelope = tgaussian(center=center_laser, fwhm=laser_fwhm)
def chirped_time_envelope(t):
    return gaussian_time_envelope(t) * np.exp(1j*chirp_rate*(t-center_laser)**2)

### Relative complex weights of the LG modes, as a dictionary {(p, l): weight}
relative_weights_LG_modes = { (0, 0): 1.,
                              (2, 0): 0.8*np.exp( 0.5j),
                              (3, 0): 0.6*np.exp(-2.0j),
                              (0, 1): 0.9*np.exp(-1.1j),
                              (2, 1): 0.7*np.exp( 1.3j),
                              (1,-1): 0.8*np.exp( 2.0j),
                              (3,-1): 0.6*np.exp(-0.7j) }

### Coefficients of the LG modes giving the laser energy laser_energy.
### Since the LG modes are normalized to 1 on each transverse plane, the laser energy in normalized units is
###   0.5 * sum over (p,l) of |C_pl|**2 * integral of |time_envelope(t)|**2 dt.
### |time_envelope|**2 is a Gaussian with fwhm laser_fwhm_intensity,
### whose integral is laser_fwhm_intensity*sqrt(pi/(4*ln(2))); the chirp does not change it.
integral_of_squared_time_envelope = laser_fwhm_intensity*math.sqrt(math.pi/(4.*math.log(2.)))
sum_of_squared_relative_weights   = sum( abs(weight)**2 for weight in relative_weights_LG_modes.values() )
scaling_factor                    = math.sqrt( laser_energy / (0.5*sum_of_squared_relative_weights*integral_of_squared_time_envelope) )
coefficients_LG_modes             = { (p, l): scaling_factor*weight for (p, l), weight in relative_weights_LG_modes.items() }

LaserLaguerreGaussianAM(
    box_side         = "xmin",
    omega            = omega,
    focus            = focus,
    waist            = waist,
    coefficients     = coefficients_LG_modes,
    polarization_phi = 0.,
    ellipticity      = 0.,  # linear polarization along y
    time_envelope    = chirped_time_envelope,
)

######################### Diagnostics

DiagScalar(
    every = 10,
    vars  = ["Uelm"]
)

DiagFields(
    every  = 500,
    fields = ["El_mode_0", "El_mode_1", "El_mode_2",
              "Er_mode_0", "Er_mode_1", "Er_mode_2",
              "Et_mode_0", "Et_mode_1", "Et_mode_2"]
)
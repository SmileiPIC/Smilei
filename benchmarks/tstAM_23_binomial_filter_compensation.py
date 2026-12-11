# ----------------------------------------------------------------------------------------
#  Laser wakefield in a short plasma, with the binomial current filter and its compensation pass
# ----------------------------------------------------------------------------------------

import math
import scipy.constants

# physical constants, SI units
c                 = scipy.constants.c                        # speed of light, m/s
electron_mass     = scipy.constants.m_e                      # electron mass, kg
elementary_charge = scipy.constants.e                        # elementary charge, C
epsilon0          = scipy.constants.epsilon_0                # vacuum permittivity, F/m

# unit conversion, normalized units with reference angular frequency the laser one
lambda0           = 0.8e-6                                   # laser wavelength, m
omega0            = 2.*math.pi*c/lambda0                     # laser angular frequency, rad/s
um                = 1.e-6*omega0/c                           # 1 micron in normalized units
fs                = 1.e-15*omega0                            # 1 femtosecond in normalized units
ncrit_cm3         = epsilon0*electron_mass*omega0**2/elementary_charge**2*1.e-6 # critical density, cm^-3

# grid
dx                = lambda0*1.e6*um/12.                      # longitudinal resolution
nx                = 320                                      # number of cells along x
dt                = 0.95*dx                                  # timestep
number_of_timesteps = 380
dr                = 1.*um                                    # radial resolution
nr                = 16                                       # number of cells along r

# plasma: electrons only (immobile neutralizing background), up-ramp then plateau
plasma_density    = 1.e19/ncrit_cm3                          # normalized electron density
start_upramp      = 2.*um
end_upramp        = 6.*um

# laser
a0                = 1.5
laser_fwhm        = 15.*fs                                   # FWHM duration of the field envelope
laser_waist       = 6.*um

Main(
    geometry               = "AMcylindrical",
    number_of_AM           = 2,
    interpolation_order    = 2,
    timestep               = dt,
    simulation_time        = number_of_timesteps*dt,
    cell_length            = [dx, dr],
    grid_length            = [nx*dx, nr*dr],
    number_of_patches      = [16, 2],
    EM_boundary_conditions = [["silver-muller", "silver-muller"], ["buneman", "buneman"]],
    solve_poisson          = False,
    print_every            = 50,
)

# the profile must be defined after Main
density_profile = polygonal(xpoints=[start_upramp, end_upramp, Main.grid_length[0]], xvalues=[0., plasma_density, plasma_density])

Species(
    name                    = "electron",
    position_initialization = "regular",
    momentum_initialization = "cold",
    particles_per_cell      = 8,
    regular_number          = [1, 2, 4],
    mass                    = 1.,
    charge                  = -1.,
    number_density          = density_profile,
    pusher                  = "boris",
    boundary_conditions     = [["remove", "remove"], ["reflective", "remove"]],
)

LaserGaussianAM(
    box_side          = "xmin",
    a0                = a0,
    focus             = [end_upramp],
    waist             = laser_waist,
    time_envelope     = tgaussian(center=2.*laser_fwhm, fwhm=laser_fwhm),
)

# a single value: compensation pass along x and r
CurrentFilter(
    model             = "binomial",
    passes            = [2, 2],
    compensation      = [True],
)

DiagScalar(
    every             = 10,
    vars              = ["Ubal_norm", "Uelm", "Ukin_electron"],
)

# line along x, off axis, where the currents vary along r (modes 0 and 1 both contribute)
DiagProbe(
    every             = number_of_timesteps,
    origin            = [0., 0.5*laser_waist, 0.],
    corners           = [[Main.grid_length[0], 0.5*laser_waist, 0.]],
    number            = [nx],
    fields            = ["Ex", "Ey", "Jx", "Jy"],
)

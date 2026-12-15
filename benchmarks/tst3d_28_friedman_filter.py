# ----------------------------------------------------------------------------------------
#                     SIMULATION PARAMETERS FOR THE PIC-CODE SMILEI
# ----------------------------------------------------------------------------------------
#
# Relativistic pair plasma drifting along x in a periodic 3D box.
# The Friedman filter on the electric field damps the numerical Cherenkov radiation.
# No current filter is used, so that only the effect of the Friedman filter is tested.
#
import math

# user parameters
use_friedman_filter = True
friedman_theta      = 0.3 # warning: the CFL stability condition changes with this parameter

# plasma parameters
density            = 1.
gamma_drift        = 10.
velocity_drift     = math.sqrt(1. - 1./gamma_drift**2)
temperature        = 0.0001
particles_per_cell = 2

# grid and time
# with the Yee solver and the Friedman filter, stability requires
# timestep*sqrt(1/dx^2+1/dy^2+1/dz^2) <= sqrt((1+theta)/(1+3*theta)), i.e. 0.827 for theta = 0.3
cell_length     = 0.25
number_of_cells = [64, 16, 16]
timestep        = 0.4*cell_length
simulation_time = 300*timestep

Main(
    geometry               = "3Dcartesian",
    interpolation_order    = 2,
    maxwell_solver         = "Yee",
    cell_length            = [cell_length]*3,
    grid_length            = [number*cell_length for number in number_of_cells],
    number_of_patches      = [4, 2, 2],
    timestep               = timestep,
    simulation_time        = simulation_time,
    EM_boundary_conditions = [["periodic"], ["periodic"], ["periodic"]],
    print_every            = 50,
)

if use_friedman_filter:
    FieldFilter(
        model = "Friedman",
        theta = friedman_theta,
    )

for name, charge in [["positron", 1.], ["electron", -1.]]:
    Species(
        name                    = name,
        position_initialization = "random",
        momentum_initialization = "mj",
        particles_per_cell      = particles_per_cell,
        mass                    = 1.,
        charge                  = charge,
        number_density          = density,
        mean_velocity           = [velocity_drift, 0., 0.],
        temperature             = [temperature],
        boundary_conditions     = [["periodic"], ["periodic"], ["periodic"]],
    )

DiagScalar(
    every = 10,
)

DiagFields(
    every  = 300,
    fields = ["Ey", "Bz"],
)

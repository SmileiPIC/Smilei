# Smilei namelist to test the momentum_initialization = "kappa-nr"
import math
Main(
    geometry = "1Dcartesian",
    interpolation_order = 2,
    cell_length = [1./64.], grid_length = [1.],
    number_of_patches = [4],
    timestep = 1./128, simulation_time = 0.,
    EM_boundary_conditions = [["periodic"]],
)

def smilei_sci(x):
    """Format 0.001 as '1.e-3'."""
    mantissa, exponent = f"{x:.0e}".split("e")
    return f"{mantissa}.e{int(exponent)}"

SKIP = {(2.0, 1.e-2)} ### this case is discarded because fE~0.16 induces an ERROR

for kappa in [2.0, 4.0, 8.0]:
    for T in [1.e-4, 1.e-3, 1.e-2]:
        if (kappa, T) in SKIP:
            continue
        for v0 in [0., 0.1, 0.9]:

            species_name = (
                f"eon_kappa-{kappa:.1f}"
                f"_T-{smilei_sci(T)}"
                f"_v0-{v0:g}"
            )

            Species(
                name=species_name,
                position_initialization="random",
                momentum_initialization="kappa-nr",
                kappa=kappa,
                mass=1.,
                charge=-1.,
                number_density=1.,
                particles_per_cell=1e4,
                temperature=[T],
                mean_velocity=[v0, 0., 0.],
                boundary_conditions=[["periodic"]],
            )

            DiagParticleBinning(
                name = species_name,
                species = [species_name],
                deposited_quantity = "weight",
                every = 100,
                axes = [["ekin", 0, 1.1/math.sqrt(1.-v0**2) + 6*T, 1000]],
            )

 
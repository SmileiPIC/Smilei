import os, re, numpy as np, math
import happi

S = happi.Open(["./restart*"], verbose=False)

# runs for all species
for idiag, diag_nl in enumerate(S.namelist.DiagParticleBinning):

    name = diag_nl.name or diag_nl.species[0]

    diag = S.ParticleBinning(diagNumber=idiag, timesteps=0)
    data = np.array(diag.getData()[0])
    ekin = np.array(diag.get()["ekin"])

    # 1. energy distribution
    # Validate("Energy distribution for %s" % name, data, 0.02 * data.max()) 
    ### It looks like this does not work with numpy arrays (written by numpy 2) so convert to list first
    Validate("Energy distribution for %s" % name, data.tolist(), 0.02 * data.max())

    # 2. mean energy
    mean_energy = np.sum(data * ekin) / np.sum(data)
    #Validate("Mean energy for %s" % name, mean_energy, 0.05 * mean_energy)
    ### Same problem as above so convert to float first
    Validate("Mean energy for %s" % name, float(mean_energy), 0.05 * mean_energy)
    print("Mean energy for %s: %s" % (name, mean_energy))
#!/usr/bin/env python

#inputs.py
#
#by Joe Hahn and Claude Code, joe.hahn@jmh-datasciences.com, 5 December 2026.
#
#tests/pressure_waves: a non-gravitating, pressure-supported ring (1 <= r <= 1.0913, 2000 streamlines of 32 particles)
#whose outer edge straddles a satellite's m = 2 inner Lindblad resonance at r_L = 1.0870, so x = (r - r_L)/r_L runs
#from -0.080 (its inner edge) to +0.004 (paper Section 4.2.6). Ring gravity is off (G_ring < 0); the ring's mass sets
#its surface density sigma and, with Toomre's Q_ring = 10, its dispersion velocity c, the ring-wide mean of
#Q pi G sigma/kappa_a (Section 3.2), c/r_L Omega = 5.1e-5. The satellite, at full mass from t = 0 as in
#tests/density_waves, launches a spiral pressure wave at r_L (notes/equations.md S1-S4; Ward 1986) whose wavelength
#shrinks inward as |x|^(-1/2) and spans at least 15 streamlines; it propagates inward at the group velocity
#c^2 k/kappa, reaching x = -0.01 after tau_0.01 = 2 kappa r_L (0.01)^(1/2)/(c Dcal^(1/2)), about 410 orbits (S4).
#The run stops at 840 orbits, 2.1 tau_0.01, when the wave front is near x = -0.04, about 29 wavelengths from r_L;
#the ring extends to x = -0.08 so that the front's transient never reaches its inner edge. The satellite's mass keeps
#|k xi| below 0.01 everywhere (S3). Run with fast/epi_int_3d.py.
#
#define input input parameters

#set number of streamlins and particles per streamline (minumum is 3)
number_of_streamlines = 2000
particles_per_streamline = 32
number_of_particles = number_of_streamlines*particles_per_streamline

#set timestamp, timesteps per output, and total number of outputs
dt = 0.1
timesteps_per_output = 628
total_number_of_outputs = 84

#ring radial width assuming circular orbits
radial_width = 0.0913

#total ring mass
total_ring_mass = 8.71e-7

#ring's gravitation constant is usually G_ring=1 but set G_ring < 0 to turn off ring gravity.
#Also set fast_gravity=False since there is very little speed benefit when the fast_gravity approximation is used
G_ring = -1.0
fast_gravity = False

#ring kinematic shear and bulk viscosity, set < 0 to turn off
shear_viscosity = -1.0
bulk_viscosity = shear_viscosity

#add fictitious torques at inner and/or outer streamlines, to oppose any radial spreading
confine_inner_edge = False
confine_outer_edge = False

#ring pressure scales with Toomre's Q_ring, set Q_ring < 0 to turn off
Q_ring = 10.0

#oblateness parameters, set J2=0 to turn off
Rp = 0.5
J2 = 0.01

#choose ringlet's initial orbits
initial_orbits = {
    'shape':'circular',
}

#epi_int_3d only: a Fourier satellite (fast/satellite.py), only the resonant m-th term of its potential, set
#mass_final < 0 to turn off. Its radius puts the inner Lindblad resonance at r_L = 1.0870.
satellite = {
    'resonance': 'horizontal',        #'vertical' (inner vertical resonance) or 'horizontal' (inner Lindblad)
    'm': 2,                           #number of spiral arms, m >= 2
    'mass_final': 3.3e-9,             #satellite mass/planet mass once grown
    'time_grow': -1.0,                #mass = mass_final*(1 - exp(-time/time_grow)); <= 0: mass_final from t = 0
    'r': 1.7207082915649736,          #satellite's orbit radius a_s (circular, in the ring plane)
    't': 0.0,                         #its initial mean longitude lambda_s
}

#output folder
output_folder = 'output'

#the wrapped streamline-crossing check (tools/patches.py)
import os, sys
repo = os.path.abspath('.')
while not os.path.exists(os.path.join(repo, 'pyproject.toml')):
    repo = os.path.dirname(repo)
sys.path.insert(0, os.path.join(repo, 'tools'))
import patches
patches.apply()

#parse any optional commandline modifications to the above, note these modifications will be ignored by Jupyter
import argparse
import json
parser = argparse.ArgumentParser() 
parser.add_argument('-m', '--modified_params', type=str, dest='modified_params', required=False)
args, unknown_args = parser.parse_known_args()
modified_params = None
if (args.modified_params):
    modified_params_str = args.modified_params
    modified_params = json.loads(modified_params_str)
    print('modified_params =', modified_params)
    for key, val in modified_params.items():
        exec(key + '=val')

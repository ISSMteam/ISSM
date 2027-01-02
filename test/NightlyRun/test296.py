#Test Name: SquareSheetShelfTransientTimeSeriesFrictionBasalforcingsWatercolumn
#Time series (years in last row) for Weertman and Coulomb friction, linear and spatial linear basal forcings,
#and an initial basal water column kept by the enthalpy model (GitHub issues 236, 237 and 238)
import numpy as np
from model import *
from socket import gethostname
from triangle import *
from setmask import *
from parameterize import *
from setflowequation import *
from solve import *
from generic import generic
from frictionweertman import frictionweertman
from frictioncoulomb import frictioncoulomb
from linearbasalforcings import linearbasalforcings
from spatiallinearbasalforcings import spatiallinearbasalforcings


def series(first, last, nv):
    #nv rows of values at year 0 and year 2, plus the years in the last row
    return np.vstack((np.column_stack((first * np.ones(nv), last * np.ones(nv))), [0., 2.]))


def sheetshelf():
    md = triangle(model(), '../Exp/Square.exp', 150000.)
    md = setmask(md, '../Exp/SquareShelf.exp', '')
    md = parameterize(md, '../Par/SquareSheetShelf.py')
    md = setflowequation(md, 'SSA', 'all')
    md.cluster = generic('name', gethostname(), 'np', 3)
    return md


def timestepping(md, stressbalance, masstransport):
    md.transient.isstressbalance = stressbalance
    md.transient.ismasstransport = masstransport
    md.transient.issmb = 0
    md.transient.isthermal = 0
    md.transient.isgroundingline = 0
    md.timestepping.start_time = 0.
    md.timestepping.time_step = 1.
    md.timestepping.final_time = 2.
    return md


#1. Weertman friction time series: C goes from 400 to 800 over 2 years, thickness is held fixed
md = sheetshelf()
nv = md.mesh.numberofvertices
ne = md.mesh.numberofelements
md.friction = frictionweertman()
md.friction.C = series(400., 800., nv)
md.friction.m = 3. * np.ones(ne)
md = timestepping(md, 1, 0)
md = solve(md, 'Transient')
weertman = md.results.TransientSolution

#2. Coulomb friction time series: coefficientcoulomb goes from 0.1 to 0.3 over 2 years
md = sheetshelf()
md.friction = frictioncoulomb()
md.friction.coefficient = 1000. * np.ones(nv)
md.friction.coefficientcoulomb = series(0.1, 0.3, nv)
md.friction.p = np.ones(ne)
md.friction.q = np.ones(ne)
md = timestepping(md, 1, 0)
md = solve(md, 'Transient')
coulomb = md.results.TransientSolution

#3. Spatial linear basal forcings: time series for the five fields, ice held fixed
md = sheetshelf()
geothermalflux = md.basalforcings.geothermalflux
md.basalforcings = spatiallinearbasalforcings()
md.basalforcings.groundedice_melting_rate = np.zeros(nv)
md.basalforcings.geothermalflux = geothermalflux
md.basalforcings.deepwater_melting_rate = series(20., 50., nv)
md.basalforcings.deepwater_elevation = series(-400., -700., nv)
md.basalforcings.upperwater_melting_rate = series(0., 6., nv)
md.basalforcings.upperwater_elevation = series(-50., -200., nv)
md.basalforcings.perturbation_melting_rate = series(0., 6., nv)
md.masstransport.spcthickness = np.copy(md.geometry.thickness)
md.smb.mass_balance = np.zeros(nv)
md = timestepping(md, 0, 1)
md.transient.requested_outputs = ['default', 'BasalforcingsFloatingiceMeltingRate']
md = solve(md, 'Transient')
spatiallinear = md.results.TransientSolution

#4. Linear basal forcings: time series for the two elevations
md = sheetshelf()
md.basalforcings = linearbasalforcings(md.basalforcings)
md.basalforcings.deepwater_melting_rate = 20.
md.basalforcings.upperwater_melting_rate = 0.
md.basalforcings.deepwater_elevation = np.array([[-400., -700.], [0., 2.]])
md.basalforcings.upperwater_elevation = np.array([[-50., -200.], [0., 2.]])
md.masstransport.spcthickness = np.copy(md.geometry.thickness)
md.smb.mass_balance = np.zeros(nv)
md = timestepping(md, 0, 1)
md.transient.requested_outputs = ['default', 'BasalforcingsFloatingiceMeltingRate']
md = solve(md, 'Transient')
linear = md.results.TransientSolution

#5. Enthalpy: 1 m of water at the bed of a motionless slab at its melting point must not be lost
md = triangle(model(), '../Exp/Square.exp', 200000.)
md = setmask(md, '', '')
md = parameterize(md, '../Par/SquareSheetConstrained.py')
md.geometry.thickness[:] = 1000.
md.geometry.base[:] = 0.
md.geometry.bed[:] = 0.
md.geometry.surface[:] = 1000.
md.initialization.vx[:] = 0.
md.initialization.vy[:] = 0.
md.extrude(3, 1.)
md = setflowequation(md, 'SSA', 'all')
md.cluster = generic('name', gethostname(), 'np', 3)
md.initialization.pressure = md.materials.rho_ice * md.constants.g * (md.geometry.surface - md.mesh.z)
md.initialization.temperature = md.materials.meltingpoint - md.materials.beta * md.initialization.pressure
md.initialization.waterfraction = np.zeros(md.mesh.numberofvertices)
md.initialization.watercolumn = np.ones(md.mesh.numberofvertices)
md.thermal.spctemperature[:] = np.nan
md.thermal.spctemperature[md.mesh.vertexonsurface == 1] = md.initialization.temperature[md.mesh.vertexonsurface == 1]
md.basalforcings.geothermalflux = 0.1 * md.mesh.vertexonbase.astype(float)
md.thermal.isenthalpy = 1
md.thermal.isdynamicbasalspc = 1
md.transient.issmb = 0
md.transient.ismasstransport = 0
md.transient.isstressbalance = 0
md.transient.isthermal = 1
md.transient.requested_outputs = ['default', 'Watercolumn']
md.timestepping.start_time = 0.
md.timestepping.time_step = 1.
md.timestepping.final_time = 2.
md = solve(md, 'Transient')
enthalpy = md.results.TransientSolution

#Fields and tolerances to track changes (the enthalpy slab sits at its melting point, so those fields are noisy;
#losing the water column changes it by about 100%)
field_names = ['WeertmanVel1', 'WeertmanVel2', 'CoulombVel1', 'CoulombVel2',
               'SpatialLinearMelt1', 'SpatialLinearMelt2', 'SpatialLinearBase1', 'SpatialLinearBase2',
               'LinearMelt1', 'LinearMelt2', 'LinearBase1', 'LinearBase2',
               'EnthalpyWatercolumn1', 'EnthalpyWatercolumn2', 'EnthalpyTemperature2']
field_tolerances = [1e-9, 1e-9, 1e-9, 1e-9,
                    1e-10, 1e-10, 1e-10, 1e-10,
                    1e-10, 1e-10, 1e-10, 1e-10,
                    1e-2, 1e-2, 1e-3]
field_values = [weertman[0].Vel,
                weertman[1].Vel,
                coulomb[0].Vel,
                coulomb[1].Vel,
                spatiallinear[0].BasalforcingsFloatingiceMeltingRate,
                spatiallinear[1].BasalforcingsFloatingiceMeltingRate,
                spatiallinear[0].Base,
                spatiallinear[1].Base,
                linear[0].BasalforcingsFloatingiceMeltingRate,
                linear[1].BasalforcingsFloatingiceMeltingRate,
                linear[0].Base,
                linear[1].Base,
                enthalpy[0].Watercolumn,
                enthalpy[1].Watercolumn,
                enthalpy[1].Temperature]

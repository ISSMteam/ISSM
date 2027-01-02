%Test Name: SquareSheetShelfTransientTimeSeriesFrictionBasalforcingsWatercolumn
%Time series (years in last row) for Weertman and Coulomb friction, linear and spatial linear basal forcings,
%and an initial basal water column kept by the enthalpy model (GitHub issues 236, 237 and 238)

%1. Weertman friction time series: C goes from 400 to 800 over 2 years, thickness is held fixed
md=triangle(model(),'../Exp/Square.exp',150000.);
md=setmask(md,'../Exp/SquareShelf.exp','');
md=parameterize(md,'../Par/SquareSheetShelf.par');
md=setflowequation(md,'SSA','all');
md.cluster=generic('name',oshostname(),'np',3);
nv=md.mesh.numberofvertices; ne=md.mesh.numberofelements;
md.friction=frictionweertman();
md.friction.C=[400*ones(nv,1) 800*ones(nv,1);0 2];
md.friction.m=3*ones(ne,1);
md.transient.isstressbalance=1; md.transient.ismasstransport=0; md.transient.issmb=0;
md.transient.isthermal=0; md.transient.isgroundingline=0;
md.timestepping.start_time=0.; md.timestepping.time_step=1.; md.timestepping.final_time=2.;
md=solve(md,'Transient');
weertman=md.results.TransientSolution;

%2. Coulomb friction time series: coefficientcoulomb goes from 0.1 to 0.3 over 2 years
md=triangle(model(),'../Exp/Square.exp',150000.);
md=setmask(md,'../Exp/SquareShelf.exp','');
md=parameterize(md,'../Par/SquareSheetShelf.par');
md=setflowequation(md,'SSA','all');
md.cluster=generic('name',oshostname(),'np',3);
md.friction=frictioncoulomb();
md.friction.coefficient=1000*ones(nv,1);
md.friction.coefficientcoulomb=[0.1*ones(nv,1) 0.3*ones(nv,1);0 2];
md.friction.p=ones(ne,1);
md.friction.q=ones(ne,1);
md.transient.isstressbalance=1; md.transient.ismasstransport=0; md.transient.issmb=0;
md.transient.isthermal=0; md.transient.isgroundingline=0;
md.timestepping.start_time=0.; md.timestepping.time_step=1.; md.timestepping.final_time=2.;
md=solve(md,'Transient');
coulomb=md.results.TransientSolution;

%3. Spatial linear basal forcings: time series for the five fields, ice held fixed
md=triangle(model(),'../Exp/Square.exp',150000.);
md=setmask(md,'../Exp/SquareShelf.exp','');
md=parameterize(md,'../Par/SquareSheetShelf.par');
md=setflowequation(md,'SSA','all');
md.cluster=generic('name',oshostname(),'np',3);
geothermalflux=md.basalforcings.geothermalflux;
md.basalforcings=spatiallinearbasalforcings();
md.basalforcings.groundedice_melting_rate=zeros(nv,1);
md.basalforcings.geothermalflux=geothermalflux;
md.basalforcings.deepwater_melting_rate=[20*ones(nv,1) 50*ones(nv,1);0 2];
md.basalforcings.deepwater_elevation=[-400*ones(nv,1) -700*ones(nv,1);0 2];
md.basalforcings.upperwater_melting_rate=[0*ones(nv,1) 6*ones(nv,1);0 2];
md.basalforcings.upperwater_elevation=[-50*ones(nv,1) -200*ones(nv,1);0 2];
md.basalforcings.perturbation_melting_rate=[0*ones(nv,1) 6*ones(nv,1);0 2];
md.masstransport.spcthickness=md.geometry.thickness;
md.smb.mass_balance=zeros(nv,1);
md.transient.isstressbalance=0; md.transient.ismasstransport=1; md.transient.issmb=0;
md.transient.isthermal=0; md.transient.isgroundingline=0;
md.transient.requested_outputs={'default','BasalforcingsFloatingiceMeltingRate'};
md.timestepping.start_time=0.; md.timestepping.time_step=1.; md.timestepping.final_time=2.;
md=solve(md,'Transient');
spatiallinear=md.results.TransientSolution;

%4. Linear basal forcings: time series for the two elevations
md=triangle(model(),'../Exp/Square.exp',150000.);
md=setmask(md,'../Exp/SquareShelf.exp','');
md=parameterize(md,'../Par/SquareSheetShelf.par');
md=setflowequation(md,'SSA','all');
md.cluster=generic('name',oshostname(),'np',3);
md.basalforcings=linearbasalforcings(md.basalforcings);
md.basalforcings.deepwater_melting_rate=20.;
md.basalforcings.upperwater_melting_rate=0.;
md.basalforcings.deepwater_elevation=[-400 -700;0 2];
md.basalforcings.upperwater_elevation=[-50 -200;0 2];
md.masstransport.spcthickness=md.geometry.thickness;
md.smb.mass_balance=zeros(nv,1);
md.transient.isstressbalance=0; md.transient.ismasstransport=1; md.transient.issmb=0;
md.transient.isthermal=0; md.transient.isgroundingline=0;
md.transient.requested_outputs={'default','BasalforcingsFloatingiceMeltingRate'};
md.timestepping.start_time=0.; md.timestepping.time_step=1.; md.timestepping.final_time=2.;
md=solve(md,'Transient');
linear=md.results.TransientSolution;

%5. Enthalpy: 1 m of water at the bed of a motionless slab at its melting point must not be lost
md=triangle(model(),'../Exp/Square.exp',200000.);
md=setmask(md,'','');
md=parameterize(md,'../Par/SquareSheetConstrained.par');
md.geometry.thickness(:)=1000.;
md.geometry.base(:)=0.;
md.geometry.bed(:)=0.;
md.geometry.surface(:)=1000.;
md.initialization.vx(:)=0.;
md.initialization.vy(:)=0.;
md=extrude(md,3,1.);
md=setflowequation(md,'SSA','all');
md.cluster=generic('name',oshostname(),'np',3);
md.initialization.pressure=md.materials.rho_ice*md.constants.g*(md.geometry.surface-md.mesh.z);
md.initialization.temperature=md.materials.meltingpoint-md.materials.beta*md.initialization.pressure;
md.initialization.waterfraction=zeros(md.mesh.numberofvertices,1);
md.initialization.watercolumn=ones(md.mesh.numberofvertices,1);
md.thermal.spctemperature(:)=NaN;
pos=find(md.mesh.vertexonsurface);
md.thermal.spctemperature(pos)=md.initialization.temperature(pos);
md.basalforcings.geothermalflux=0.1*double(md.mesh.vertexonbase);
md.thermal.isenthalpy=1;
md.thermal.isdynamicbasalspc=1;
md.transient.issmb=0; md.transient.ismasstransport=0; md.transient.isstressbalance=0;
md.transient.isthermal=1;
md.transient.requested_outputs={'default','Watercolumn'};
md.timestepping.start_time=0.; md.timestepping.time_step=1.; md.timestepping.final_time=2.;
md=solve(md,'Transient');
enthalpy=md.results.TransientSolution;

%Fields and tolerances to track changes (the enthalpy slab sits at its melting point, so those fields are noisy;
%losing the water column changes it by about 100%)
field_names     ={...
	'WeertmanVel1','WeertmanVel2','CoulombVel1','CoulombVel2',...
	'SpatialLinearMelt1','SpatialLinearMelt2','SpatialLinearBase1','SpatialLinearBase2',...
	'LinearMelt1','LinearMelt2','LinearBase1','LinearBase2',...
	'EnthalpyWatercolumn1','EnthalpyWatercolumn2','EnthalpyTemperature2'};
field_tolerances={...
	1e-9,1e-9,1e-9,1e-9,...
	1e-10,1e-10,1e-10,1e-10,...
	1e-10,1e-10,1e-10,1e-10,...
	1e-2,1e-2,1e-3};
field_values={...
	(weertman(1).Vel),...
	(weertman(2).Vel),...
	(coulomb(1).Vel),...
	(coulomb(2).Vel),...
	(spatiallinear(1).BasalforcingsFloatingiceMeltingRate),...
	(spatiallinear(2).BasalforcingsFloatingiceMeltingRate),...
	(spatiallinear(1).Base),...
	(spatiallinear(2).Base),...
	(linear(1).BasalforcingsFloatingiceMeltingRate),...
	(linear(2).BasalforcingsFloatingiceMeltingRate),...
	(linear(1).Base),...
	(linear(2).Base),...
	(enthalpy(1).Watercolumn),...
	(enthalpy(2).Watercolumn),...
	(enthalpy(2).Temperature),...
	};

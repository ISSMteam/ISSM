function output = interpRignotIceShelfMelt(X,Y,string,ncdata)
%INTERPRIGNOTICESHELFMELT - interp melt rates from Rignot et al. 2013
%
%   Usage:
%      output = interpRignotIceShelfMelt(X,Y,string,ncdata)

if nargin < 4
	switch (oshostname())
		case {'ronne'}
			rignotmelt='/home/ModelData/Antarctica/RignotMeltingrate/Ant_MeltingRate.nc';
		case {'totten','helheim'}
			rignotmelt='/home/share/ModelData/Antarctica/RignotMeltingrate/Ant_MeltingRate.nc';
		case {'amundsen.thayer.dartmouth.edu'}
			rignotmelt='/local/ModelData/AntarcticMeltRignot/Ant_MeltingRate.nc';
		case {'thwaites','larsen','murdo','astrid','wilkins.jpl.nasa.gov'}
			rignotmelt=['/u/astrid-r1b/ModelData/RignotAntarcticaMeltRates/Ant_MeltingRate.v2.nc'];
		otherwise
			error('hostname not supported yet');
	end
else
	rignotmelt = ncdata;
end

if nargin==2
	string = 'melt_actual';
end

disp(['   -- Rignot Ice Shelf Melt: loading ' string]);
xdata = double(ncread(rignotmelt,'xaxis'));
ydata = double(ncread(rignotmelt,'yaxis'));

disp(['   -- Rignot Ice Shelf Melt: loading' string]);
data  = double(ncread(rignotmelt,string))';

disp(['   -- Rignot Ice Shelf Melt: interpolating ' string]);
output = InterpFromGrid(xdata,ydata,data,X(:),Y(:));
output = reshape(output,size(X,1),size(X,2));

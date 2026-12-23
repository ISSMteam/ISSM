function [bedout sourceout] = interpIBCAO(X,Y,string),
%INTERPIBCAO - interpolate IBCAO bathymetry and source data onto X and Y
%
%   Usage:
%      [bedout,sourceout] = interpIBCAO(X,Y,string)

switch oshostname(),
	case {'totten','helheim'}
		disp('   -- IBCAO: version 5.2');
		bathypath = '/home/share/ModelData/Greenland/IBCAO/ibcao_v5_2_2026_depth_100m.tiff';
		tidpath   = '/home/share/ModelData/Greenland/IBCAO/ibcao_v5_2_2026_tid_100m.tiff';
	otherwise
		error('machine not supported yet');
end

%Convert to IBCAO projections
disp('   -- IBCAO: converting coordinates');
[LAT,  LON  ] = xy2ll(double(X),double(Y),+1,45,70);
[x0075,y0075] = ll2xy(LAT,LON,+1,0,75);

disp('   -- IBCAO: interpolating bathymetry');
bedout = interpFromGeotiff(bathypath, x0075, y0075);

if nargout==2
	disp('   -- IBCAO: interpolating source');
	sourceout = interpFromGeotiff(tidpath, x0075, y0075, 10^30, false, 'nearest');
end

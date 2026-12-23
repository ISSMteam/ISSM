function [output] = interpGEBCO(X,Y,varargin),
%INTERGEBCO - interp GEBCO2026 onto X and Y
%
%   Usage:
%      bed = interpGEBCO(X,Y,varargin)
%
%   varargin = 1 (Greenland), default
%             -1 (Antarctica)

switch oshostname(),
	case {'totten','helheim'}
		rootname='/home/share/ModelData/Global/GEBCO/GEBCO_2026_sub_ice.nc';
	otherwise
		error('machine not supported yet');
end
verbose = 1;

if nargin==3
	hemisphere = varargin{1};
else
	hemisphere = +1;
end
if abs(hemisphere)~=1
	error('hemisphere should be +/-1');
end

if hemisphere==+1
	if verbose, disp('   -- GEBCO2026: convert to lat/lon using Greenland projection'); end
	[LAT,  LON  ] = xy2ll(double(X),double(Y),+1,45,70);
else
	if verbose, disp('   -- GEBCO2026: convert to lat/lon using Antarctica projection'); end
	[LAT,  LON  ] = xy2ll(double(X),double(Y),-1,0,71);
end

xdata = double(ncread(rootname,'lon'));
ydata = double(ncread(rootname,'lat'));

offset=2;

xmin=min(LON(:)); xmax=max(LON(:));
posx=find(xdata<=xmax);
id1x=max(1,find(xdata>=xmin,1)-offset);
id2x=min(numel(xdata),posx(end)+offset);

ymin=min(LAT(:)); ymax=max(LAT(:));
posy=find(ydata<=ymax);
id1y=max(1,find(ydata>=ymin,1)-offset);
id2y=min(numel(ydata),posy(end)+offset);

if verbose, disp('   -- GEBCO2026: reading bathymetry'); end
data  = double(ncread(rootname,'elevation',[id1x id1y],[id2x-id1x+1 id2y-id1y+1],[1 1]))';
xdata=xdata(id1x:id2x);
ydata=ydata(id1y:id2y);
data(find(data==-9999))=NaN;

if verbose, disp('   -- GEBCO2026: interpolating'); end
output = InterpFromGrid(xdata,ydata,data,LON,LAT);

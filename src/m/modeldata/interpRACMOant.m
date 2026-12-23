function smb = interpRACMOant(x,y,ncdata);
%INTERPRACMOANT - interpolate RACMO2.3 Antarctic SMB data onto x and y
%
%   Usage:
%      smb = interpRACMOant(x,y,ncdata)

if nargin < 3
	switch oshostname(),
		case {'ronne'}
			smbfile = '/home/ModelData/Antarctica/RACMO2SMB/SMB_RACMO2.3_1979_2011.nc';
		case {'totten','helheim'}
			smbfile = '/home/share/ModelData/Antarctica/RACMO2SMB/SMB_RACMO2.3_1979_2011.nc';
		otherwise
			error('machine not supported yet');
	end
else
	smbfile = ncdata;
end
LAT=ncread(smbfile,'lat2d')';
LON=ncread(smbfile,'lon2d')';
SMB=ncread(smbfile,'SMB')';
[X Y]=ll2xy(LAT,LON,-1,0,71);

disp('   -- RACMO2.3 1979 - 2011: interpolating (assuming rho_ice = 917 kg/m^3)');
rho_ice = 917;
smb = griddata(X,Y,SMB,x,y) / 917;

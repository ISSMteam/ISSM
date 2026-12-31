function md=solveiceocean4003(md,solutionstring,varargin)
%SOLVEICEOCEAN4003 - apply ice/ocean solution sequence for tests 4002, 4003, and 4004
%
%   Writes the input files in md.cluster.executionpath and launches both ISSM and MITgcm.
%   Used only by tests 4002, 4003, and 4004.
%
%   Usage:
%      md=solveiceocean4003(md,solutionstring,varargin)
%      where varargin is a list of paired arguments of string OR enums
%
%   solution types available comprise:
%		 - 'Stressbalance'      or 'sb'
%		 - 'Masstransport'      or 'mt'
%		 - 'Transient'          or 'tr'
%
%  extra options:
%      - loadonly    : does not solve. only load results
%      - runtimename : true or false (default is true), makes name unique
%      - checkconsistency : 'yes' or 'no' (default is 'yes'), ensures checks on consistency of model
%      - restart: 'directory name (relative to the execution directory) where the restart file is located.
%      - outbinread  : if 0, download the outbin but do not process is (md.results is not updated)
%
%   Examples:
%      md=solveiceocean4003(md,'Transient');
%      md=solveiceocean4003(md,'tr');

if ~ischar(solutionstring)
	error('ISSM''s solve function only accepts strings for solution sequences. Type help solve to get a list of supported solutions');
end

%recover and process solve options
if strcmpi(solutionstring,'sb') || strcmpi(solutionstring,'Stressbalance')
	solutionstring = 'StressbalanceSolution';
elseif strcmpi(solutionstring,'mt') || strcmpi(solutionstring,'Masstransport')
	solutionstring = 'MasstransportSolution';
elseif strcmpi(solutionstring,'tr') || strcmpi(solutionstring,'Transient')
	solutionstring = 'TransientSolution';
else
	error(['solutionstring ' solutionstring ' not supported!']);
end
options=pairoptions(varargin{:},'solutionstring',solutionstring);

%recover some fields
md.private.solution=solutionstring;
cluster=md.cluster;
if strcmpi(getfieldvalue(options,'batch','no'),'yes') batch=1; else batch=0; end
if ~isa(cluster,'localpfe') & ~isa(cluster,'generic')
	error('cannot run ice/ocean simulation on any other cluster than localpfe');
end

%check model consistency
if strcmpi(getfieldvalue(options,'checkconsistency','yes'),'yes')
	if md.verbose.solution
		disp('checking model consistency');
	end
	ismodelselfconsistent(md),
end

%If we are restarting, actually use the provided runtime name:
restart=getfieldvalue(options,'restart','');
%First, build a runtime name that is unique
if restart==1 
	%Leave the runtimename as is
else
	if ~isempty(restart)
		md.private.runtimename=restart;
	elseif getfieldvalue(options,'runtimename',true)
		c=clock;
		md.private.runtimename=sprintf('%s-%02i-%02i-%04i-%02i-%02i-%02i-%i',md.miscellaneous.name,c(2),c(3),c(1),c(4),c(5),floor(c(6)),feature('GetPid'));
	else
		md.private.runtimename=md.miscellaneous.name;
	end
end

%if running qmu analysis, some preprocessing of dakota files using models
%fields needs to be carried out. 
if md.qmu.isdakota
	md=preqmu(md,options);
end

%Do we load results only?
if getfieldvalue(options,'loadonly',false)
	md=loadresultsfromdisk(md,[cluster.executionpath '/' md.miscellaneous.name '.outbin']);
	return;
end

%Write all input files in the execution directory, where the ocean model has been set up (./mitgcmuv)
basename=[cluster.executionpath '/' md.miscellaneous.name];
marshall(md,[basename '.bin']);                                % bin file
ToolkitsFile(md.toolkits,[basename '.toolkits']);              % toolkits file
BuildQueueScriptIceOcean(cluster,md,[basename '.queue']);      % queue file, launches both models

%return if batch: 
if batch
	disp('batch mode requested: not launching job interactively');
	disp(['launch solution sequence by hand: cd ' cluster.executionpath ' && ' cluster.shell ' ' md.miscellaneous.name '.queue']);
	return;
end

%launch both models and wait for them to finish
disp('launching solution sequence')
status=system(['cd "' cluster.executionpath '" && ' cluster.shell ' ' md.miscellaneous.name '.queue > ' md.miscellaneous.name '.outlog 2>&1']);
if status~=0
	error('coupled run failed with status %i, see %s.outlog',status,basename);
end
md=loadresultsfromdisk(md,[basename '.outbin']);

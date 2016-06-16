function [elec,layout] = MWAlayout(cfg,MWA,outputloc)
%MWALAYOUT Create Sensor Data and Layout for MicroWire Array Configurations
% Defines both 3D stereotaxic coordinates for each electrode (in the format
% of FT_DATATYPE_SENS) and a 2D approximation for plotting (created by
% FT_PREPARE_LAYOUT).
%
%   INPUTS
% cfg         = configuration structure describing N probes implanted in a
%               given rat, including the following fields:
%     cfg.atlascoord  = Nx3 array containing the target atlas coordinates
%                       (AP/ML/DV) of the most ventral electrode pair (or
%                       center) of each probe, with which bregma is
%                       measured.
%     cfg.angle       = Nx1 array containing the angles of approach, in
%                       degrees, for each probe. Positive angles mean the
%                       approach is from medial or posterior.
%     cfg.angledim    = Nx1 array containing 1 or 2 for each probe,
%                       indicating that the angle is applied to the AP or
%                       ML dimension, Nx2 character array also acceptable.
%     cfg.elecspac    = Nx2 array of the spacing (in mm) between electrodes
%                       in the AP & ML dimensions, for each probe.
%     cfg.label       = Nx1 cell array where the cell corresponding to each
%                       probe contains a cell array of strings representing
%                       the names of each channel, organized in the same
%                       way as the electrodes in the probe, assuming you're
%                       looking down at the rat's head from behind, as
%                       during surgery (i.e., rows are A -> P, columns are
%                       L -> R).
%     cfg.side        = Nx1 cell array of strings indicating which side of
%                       the brain each probe was on.
%     cfg.shorter     = optional Nx1 cell array where the cell
%                       corresponding to each probe contains a numerical
%                       array of values representing how much shorter (in
%                       mm, negative if longer) each wire is compared to
%                       the longest one used for measuring bregma.  These
%                       should be arranged in the same way as cfg.label.
%                       If this field is missing or empty, the default
%                       assumption is that all wires within each probe are
%                       the same length.
%     cfg.bregmaPt      = optional Nx2 array containing the row & column
%                       indices (.5 if between 2 electrodes) corresponding
%                       to the cell(s) in cfg.label that represent the
%                       longest electrode pair which was used to measure
%                       bregma and targets cfg.atlascoord.  If this field
%                       is missing or empty, the default assumption is that
%                       bregma is approximated to the center of the probe,
%                       so the probe is centered around the target
%                       coordinates, as is generally done when all wires
%                       are the same length.
% MWA         = optional string that names this microwire array
%               configuration, to be used for output files elec_[MWA].mat
%               and layout_[MWA].mat
% outputloc   = optional string containing the full path to a folder where
%               the output files should be stored
%
%   OUTPUTS
% elec    = FieldTrip structure that represents a sensor array, customized
%           for M intracranial electrodes, contains these fields:
%    elec.label     = Mx1 cell-array with channel labels
%    elec.elecpos   = Mx3 matrix with electrode positions
%    elec.chanpos   = identical to cfg.elecpos
%    elec.tra       = MxM matrix to equate electrodes and channels (array
%                     of 0s with 1s along the diagonal)
% layout  = FieldTrip structure required for plotting the topographical
%           distribution of the potential or field distribution, or for
%           plotting timecourses in a topographical arrangement, containing
%           the following fields:
%    layout.label   = Mx1 cell-array with channel labels
%    layout.pos     = Mx2 matrix with channel positions
%    layout.width   = Mx1 vector with the width of each box for
%                     multiplotting
%    layout.height  = Mx1 matrix with the height of each box for
%                     multiplotting
%    layout.mask    = optional cell-array with line segments that determine
%                     the area for topographic interpolation
%    layout.outline = optional cell-array with line segments that represent
%                     the head, nose, ears, sulci or other anatomical
%                     features

%% check inputs

if ~isstruct(cfg) || any(~isfield(cfg, ...
    {'atlascoord','angle','angledim','elecspac','label','side'}))
  error('See Help for required input structure')
end

[N, ~] = structfun(@size,cfg);

if all(N == N(1))
  N = N(1);
else
  error('All fields of cfg should have one row per probe')
end

if ~isfield(cfg,'shorter') || isempty(cfg.shorter) || isempty(cfg.shorter{1})
  cfg.shorter = cell(size(cfg.label));
  for n = 1:N
    cfg.shorter{n} = zeros(size(cfg.label{n}));
  end
end

if ~isfield(cfg,'bregmaPt') || isempty(cfg.bregmaPt)
  cfg.bregmaPt = zeros(N,2);
  for n = 1:N
    cfg.bregmaPt(n,:) = size(cfg.label{n})/2 + 0.5;
    if cfg.shorter{n}(floor(cfg.bregmaPt(n,1)),floor(cfg.bregmaPt(n,2))) ~= 0 ...
        || cfg.shorter{n}(floor(cfg.bregmaPt(n,1)),ceil(cfg.bregmaPt(n,2))) ~= 0 ...
        || cfg.shorter{n}(ceil(cfg.bregmaPt(n,1)),floor(cfg.bregmaPt(n,2))) ~= 0 ...
        || cfg.shorter{n}(ceil(cfg.bregmaPt(n,1)),ceil(cfg.bregmaPt(n,2))) ~= 0
      warning(['default assumption that probe was centered on bregma ' ...
        'does not make sense when wires in this area are not the longest'])
    end
  end
end

if nargin < 2 || ~ischar(MWA)
  warning('outputs will not be saved')
else
  if nargin < 3 || ~ischar(outputloc)
    outputloc = userpath;
  end
  if strcmp(outputloc(end),';')
    outputloc = outputloc(1:end-1);
  end
  if ~strcmp(outputloc(end),filesep)
    outputloc = [outputloc filesep];
  end
  elecfile    = [outputloc 'elec_' MWA '.mat'];
  layoutfile 	= [outputloc 'layout_' MWA '.mat'];
end

dims = {'AP','ML','DV'};

%% begin creating elec output

% Mx1 cell-array with channel labels
elec.label = cfg.label{1}(:);

for n = 2:N
  elec.label = [elec.label; cfg.label{n}(:)];
end

% Mx3 matrix with electrode positions
elec.elecpos  = zeros(numel(elec.label),3);

%% estimate stereotaxic coordinates of each electrode in each probe
% and remember range and std of each dimension for each probe and overall

r = zeros(N+1,3);
s = zeros(N+1,3);

for n = 1:N
  [~,chndx] = ismember(elec.label,cfg.label{n});
  [R,C] = ind2sub(size(cfg.label{n}),chndx);
  
  % each AP row's distance from bregmaPt (1st row is most anterior/+)
  Rdist = (cfg.bregmaPt(n,1) - R)*cfg.elecspac(n,1);
  
  % each ML column's distance from bregmaPt
  switch lower(cfg.side{n}(1))
    case 'r'  % right (1st column is most medial/-)
      Cdist = (C - cfg.bregmaPt(n,2))*cfg.elecspac(n,2);
    case 'l'  % left (1st column is most lateral/+)
      Cdist = (cfg.bregmaPt(n,2) - C)*cfg.elecspac(n,2);
    otherwise
      error('cfg.side must indicate right or left for each probe')
  end
  
  switch cfg.angledim(n,:)
    case {1, 'AP'}
      for ch = find(chndx ~= 0)'
        % AP
        elec.elecpos(ch,1) = cfg.atlascoord(n,1) + ...
          Rdist(ch)*cosd(cfg.angle(n)) - ...
          cfg.shorter{n}(R(ch),C(ch))*sind(cfg.angle(n));
        % ML (not angled)
        elec.elecpos(ch,2) = cfg.atlascoord(n,2) + Cdist(ch);
        % DV
        elec.elecpos(ch,3) = cfg.atlascoord(n,3) + ...
          cfg.shorter{n}(R(ch),C(ch))*cosd(cfg.angle(n)) + ...
          Rdist(ch)*sind(cfg.angle(n));
      end
    case {2, 'ML'}
      for ch = find(chndx ~= 0)'
        % AP (not angled)
        elec.elecpos(ch,1) = cfg.atlascoord(n,1) + Rdist(ch);
        % ML
        elec.elecpos(ch,2) = cfg.atlascoord(n,2) + ...
          Cdist(ch)*cosd(cfg.angle(n)) - ...
          cfg.shorter{n}(R(ch),C(ch))*sind(cfg.angle(n));
        % DV
        elec.elecpos(ch,3) = cfg.atlascoord(n,3) + ...
          cfg.shorter{n}(R(ch),C(ch))*cosd(cfg.angle(n)) + ...
          Cdist(ch)*sind(cfg.angle(n));
      end
    otherwise
      error('angledim must be either 1 (AP) or 2 (ML)')
  end
  r(n,:) = range(elec.elecpos(chndx ~= 0,:));
  s(n,:) = std(elec.elecpos(chndx ~= 0,:));
end

r(N+1,:) = range(elec.elecpos);
s(N+1,:) = std(elec.elecpos);

%% complete the metadata and check that it matches FieldTrip's expectation

% Mx3 matrix with channel positions (the same as electrode positions)
elec.chanpos  = elec.elecpos;
% MxM matrix to combine electrodes into channels
elec.tra      = diag(ones(1,numel(elec.label)));

elec.type       = 'plexon';
elec.unit       = 'mm';
elec.chantype 	= cellstr(repmat('LFP',size(elec.label)));
elec.chanunit 	= cellstr(repmat('uV',size(elec.label)));

clear ft_datatype_sens  % clears persistent variables so it will recheck
elec = ft_datatype_sens(elec);  % error check

%% save elec

if exist('elecfile','var')
  disp(['Saving "elec" to ' elecfile]);
  save(elecfile,'elec');
end

%% simplify elec for plotting

simple = elec;
simple.unit = 'arbitrary';

for d = 1:3
[uv{d}, ~, simple.elecpos(:,d)] = unique(elec.elecpos(:,d));
end

sr = range(simple.elecpos);     % simple ranges for each dimension
[~, ~, priority] = unique(sr); 	% top priority is highest number
priority = priority';
dimord = zeros(1,3);
switch max(priority)
  case 3  % each dimension has a different number of unique values
    dimord = [find(priority == 3) find(priority == 2) find(priority == 1)];
  case 2  % 2 dimensions have the same number of unique values
    if mode(priority) == 2  % there are 2 high priority dimensions
        dimord = [find(priority == 2,1,'first') ...
          find(priority == 2,1,'last') find(priority == 1)];
    else  % there are 2 low priority dimensions      
        dimr = zeros(1,3);
        for dim = find(priority == 1)
          dimr(dim) = mean(r(1:N,dim));
        end
        dimord = [find(priority == 2) find(dimr == max(dimr)) ...
          find(dimr ~= max(dimr) & priority == 1)];
    end
end

if numel(dimord) ~= 3 || ~ismember(dimord,perms([1 2 3]),'rows')
  error('something went wrong with the automatic selection of dimensions')
end

if dimord(1) == 3       % if X is DV, trade with Y
  dimord(1) = dimord(2);
  dimord(2) = 3; 
elseif dimord(2) == 2 	% if Y is ML, trade with X
  dimord(2) = dimord(1);
  dimord(1) = 2;  
end

simple.elecpos = simple.elecpos(:,dimord);  % reorder dimensions
simple.chanpos = simple.elecpos;

%% create image for background of layout

figure; scatter(simple.elecpos(:,1),simple.elecpos(:,2));
axis([0.5 max(simple.elecpos(:,1))+0.5 0.5 max(simple.elecpos(:,2))+0.5])
xlabel(dims{dimord(1)}); ylabel(dims{dimord(2)});
ax = gca;
ax.XTick = 1:numel(uv{dimord(1)});
ax.YTick = 1:numel(uv{dimord(2)});
ax.XTickLabel = num2str(uv{dimord(1)}(:));
ax.YTickLabel = num2str(uv{dimord(2)}(:));
% need to add save figure

%% prepare and save layout

cfg = [];
% cfg.elec        = simple;
cfg.projection  = 'orthographic';
cfg.skipscale   = 'yes';
cfg.skipcomnt   = 'yes';
cfg.image       = [outputloc MWA '.png'];   % not working yet
cfg.feedback    = 'yes';
cfg.style       = '2d';

if exist('layoutfile','var')
  cfg.output = layoutfile;
end

layout = ft_prepare_layout(cfg);

end


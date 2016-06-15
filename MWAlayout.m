function [sens,layout] = MWAlayout(cfg)
%MWALAYOUT Create Sensor Data and Layout for MicroWire Array Configurations
% Defines both 3D stereotaxic coordinates for each electrode (in the format
% of FT_DATATYPE_SENS) and a 2D approximation for plotting (created by
% FT_PREPARE_LAYOUT).
%
%   INPUTS
% cfg     = configuration structure describing N probes implanted in a
%           given rat, including the following fields:
%     cfg.atlascoord  = Nx3 array containing the target atlas coordinates
%                       (AP/ML/DV) of the most ventral electrode pair (or
%                       center) of each probe, with which bregma is
%                       measured.
%     cfg.angle       = Nx1 array containing the angles of approach, in
%                       degrees, for each probe. Positive angles mean the
%                       approach is from medial or posterior.
%     cfg.angledim    = Nx1 array containing 1 or 2 for each probe, 
%                       indicating that the angle is applied to the AP or
%                       ML dimension, Nx2 character array also acceptable
%     cfg.elecspac    = Nx2 array of the spacing (in mm) between electrodes
%                       in the AP & ML dimensions, for each probe
%     cfg.label       = Nx1 cell array where the cell corresponding to each
%                       probe contains a cell array of strings representing
%                       the names of each channel, organized in the same
%                       way as the electrodes in the probe, assuming you're
%                       looking down at the rat's head from behind, as
%                       during surgery (i.e., rows are A -> P, columns are
%                       L -> R)
%     cfg.side        = Nx1 cell array of strings indicating which side of 
%                       the brain each probe was on
%     cfg.shorter     = optional Nx1 cell array where the cell
%                       corresponding to each probe contains a numerical
%                       array of values representing how much shorter (in
%                       mm, negative if longer) each wire is compared to
%                       the longest one used for measuring bregma.  These
%                       should be arranged in the same way as cfg.label.
%                       If this field is missing or empty, the default
%                       assumption is that all wires within each probe are
%                       the same length.
%     cfg.bregma      = optional Nx2 array containing the row & column
%                       indices (.5 if between 2 electrodes) corresponding
%                       to the cell(s) in cfg.label that represent the
%                       longest electrode pair which was used to measure
%                       bregma and targets cfg.atlascoord.  If this field
%                       is missing or empty, the default assumption is that
%                       bregma is approximated to the center of the probe,
%                       so the probe is centered around the target
%                       coordinates, as is generally done when all wires
%                       are the same length.
%     cfg.MWA         = optional string that names this microwire array 
%                       configuration, to be used for output files
%                       sens_[MWA].mat and layout_[MWA].mat
%     cfg.outputloc   = optional string containing the full path to a
%                       folder where the output files should be stored
%
%   OUTPUTS
% sens    = FieldTrip structure that represents a sensor array, customized
%           for M intracranial electrodes, contains these fields:
%    sens.label     = Mx1 cell-array with channel labels
%    sens.elecpos   = Mx3 matrix with electrode positions
%    sens.chanpos   = identical to cfg.elecpos
%    sens.tra       = MxM matrix to equate electrodes and channels (array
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

[N, Dims] = size(cfg.atlascoord);

if Dims ~= 3
  error('All 3 stereotaxic coordinates required for each probe')
end

if ~isfield(cfg,'shorter') || isempty(cfg.shorter) || isempty(cfg.shorter{1})
  cfg.shorter = cell(size(cfg.label));
  for n = 1:N
    cfg.shorter{n} = zeros(size(cfg.label{n}));
  end
end

if ~isfield(cfg,'bregma') || isempty(cfg.bregma)
  cfg.bregma = zeros(N,2);
  for n = 1:N
    cfg.bregma(n,:) = size(cfg.label{n})/2 + 0.5;
    if cfg.shorter{n}(floor(cfg.bregma(n,1)),floor(cfg.bregma(n,2))) ~= 0 ...
        || cfg.shorter{n}(floor(cfg.bregma(n,1)),ceil(cfg.bregma(n,2))) ~= 0 ...
        || cfg.shorter{n}(ceil(cfg.bregma(n,1)),floor(cfg.bregma(n,2))) ~= 0 ...
        || cfg.shorter{n}(ceil(cfg.bregma(n,1)),ceil(cfg.bregma(n,2))) ~= 0
      warning(['default assumption that probe was centered on bregma ' ...
      'does not make sense when wires in this area are not the longest'])
    end
  end
end

saveoutput = true;  % default

if isempty(cfg.MWA) || ~ischar(cfg.MWA)
  saveoutput = false;
  warning('outputs will not be saved')
elseif isempty(cfg.outputloc) || ~ischar(cfg.outputloc)
  cfg.outputloc = [fileparts(userpath) filesep 'MATLAB' filesep];
end

%% begin creating sens output

% Mx1 cell-array with channel labels
sens.label = cfg.label{1}(:);

for n = 2:N
  sens.label = [sens.label; cfg.label{n}(:)];
end

% Mx3 matrix with electrode positions
sens.elecpos  = zeros(numel(sens.label),3);

%% estimate stereotaxic coordinates of each electrode in each probe

for n = 1:N
  [~,chndx] = ismember(sens.label,cfg.label{n});
  [R,C] = ind2sub(size(cfg.label{n}),chndx);
  
  % each AP row's distance from bregma (1st row is most anterior/+)
  Rdist = (cfg.bregma(n,1) - R)*cfg.elecspac(n,1);  
  
  % each ML column's distance from bregma
  switch lower(cfg.side{n}(1))
    case 'r'  % right (1st column is most medial/-)
      Cdist = (C - cfg.bregma(n,2))*cfg.elecspac(n,2);  
    case 'l'  % left (1st column is most lateral/+)
      Cdist = (cfg.bregma(n,2) - C)*cfg.elecspac(n,2);  
    otherwise
      error('cfg.side must indicate right or left for each probe')
  end
  
  switch cfg.angledim(n,:)
    case {1, 'AP'}  
      for ch = find(chndx ~= 0)'
        % AP
        sens.elecpos(ch,1) = cfg.atlascoord(n,1) + ...
          Rdist(ch)*cosd(cfg.angle(n)) - ...
          cfg.shorter{n}(R(ch),C(ch))*sind(cfg.angle(n));
        % ML (not angled)
        sens.elecpos(ch,2) = cfg.atlascoord(n,2) + Cdist(ch);
        % DV
        sens.elecpos(ch,3) = cfg.atlascoord(n,3) + ...
          cfg.shorter{n}(R(ch),C(ch))*cosd(cfg.angle(n)) + ...
          Rdist(ch)*sind(cfg.angle(n));
      end
    case {2, 'ML'}
      for ch = find(chndx ~= 0)'
        % AP (not angled)
        sens.elecpos(ch,1) = cfg.atlascoord(n,1) + Rdist(ch);
        % ML
        sens.elecpos(ch,2) = cfg.atlascoord(n,2) + ...
          Cdist(ch)*cosd(cfg.angle(n)) - ...
          cfg.shorter{n}(R(ch),C(ch))*sind(cfg.angle(n));
        % DV
        sens.elecpos(ch,3) = cfg.atlascoord(n,3) + ...
          cfg.shorter{n}(R(ch),C(ch))*cosd(cfg.angle(n)) + ...
          Cdist(ch)*sind(cfg.angle(n));
      end
    otherwise
      error('angledim must be either 1 (AP) or 2 (ML)')
  end
end

%% complete the metadata and check that it matches FieldTrip's expectation

% Mx3 matrix with channel positions (the same as electrode positions)
sens.chanpos  = sens.elecpos;
% MxM matrix to combine electrodes into channels
sens.tra      = diag(ones(1,numel(sens.label)));

sens.type       = 'plexon';
sens.unit       = 'mm';
sens.chantype 	= cellstr(repmat('LFP',size(sens.label)));
sens.chanunit 	= cellstr(repmat('uV',size(sens.label)));

clear ft_datatype_sens  % clears persistent variables so it will recheck
sens = ft_datatype_sens(sens);  % error check

%% save sens

if saveoutput
  cfg.elecfile = [cfg.outputloc 'sens_' cfg.MWA '.mat'];
  disp(['Saving "sens" to ' cfg.elecfile]);
  save(cfg.elecfile,'sens');
  cfg.output = [cfg.outputloc 'layout_' cfg.MWA '.mat'];
end

%% < FT_PREPARE_LAYOUT> (2D approximation for plotting)

cfg.projection  = 'orthographic';

layout = ft_prepare_layout(cfg);

ft_plot_lay(layout)   

% This looks terrible.  Redo as a simple grid, maybe using all unique
% values of X and Y coordinates.

end


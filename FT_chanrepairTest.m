%% Quick test of ft_channelrepair
% to deal with artifacts restricted in both time and channels
% and/or to replace missing/dead channels

info_fear
r = 1;  tr = 8;   ch = 'AD13';  % a known, isolated, bad trial-channel pair

%% load the data

% Raw LFP data divided into long, non-overlapping tone-triggered
% trials, merged across all recordings for each rat
inputfile = [datafolder 'RawLFPTrialData_' ...
  int2str(ratT.ratnums(r)) 'Merged.mat'];

load(inputfile);

%% prepare neighbors
% TO DO LATER: add ft_prepare_neighbours to MWAlayout and then use the
% 'template' method, since it will be the same for all of this type of
% array, and it will avoid the channel selection problem mentioned below.

cfg = [];
cfg.elecfile        = [configfolder 'elec_' MWA '_' ratT.side{r} '.mat'];

cfg.channel         = 'all';  % must include all channels to find all 
% possible neighbors, but it's too fast to bother fixing

cfg.method          = 'distance';  % uses 3D sensor data,
% whereas 'triangulation' uses a spherical projection that distorts the
% distances, so just don't use it!

cfg.neighbourdist   = 0.5;  % in mm (same units as elec) - choose value
% that selects all adjacent electrodes, including diagonals

cfg.feedback        = 'yes';

neighbours = ft_prepare_neighbours(cfg);
save([configfolder 'neighb_' MWA '_' ratT.side{r} '.mat'],'neighbours');
% Side doesn't matter, but I'll leave it in for consistency in the
% configuration naming convention for when I add it to MWAlayout.m

%% prepare configuration structure

% cfg.method         = 'weighted', 'average', 'spline' or 'slap' (default = 'weighted')
%   cfg.badchannel     = cell-array, see FT_CHANNELSELECTION for details
%   cfg.missingchannel = cell-array, see FT_CHANNELSELECTION for details
%   cfg.neighbours     = neighbourhood structure, see also FT_PREPARE_NEIGHBOURS
%   cfg.trials         = 'all' or a selection given as a 1xN vector (default = 'all')
%   cfg.lambda         = regularisation parameter (default = 1e-5, not for method 'distance')
%   cfg.order          = order of the polynomial interpolation (default = 4, not for method 'distance')
cfg.feedback ='yes';

%% run the channel repair

[interp] = ft_channelrepair(cfg, data);

%% compare data with interpolated data

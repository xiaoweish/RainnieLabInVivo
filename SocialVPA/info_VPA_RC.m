%% info needed for analyzing fear data, including all rats filenames
%#ok<*SNASGU> just provides background info for other analysis protocols

datafolder    = [tserver 'Analyses' filesep 'TempDataVPA' filesep];
configfolder  = [tserver 'Analyses' filesep 'MWAconfigs' filesep];

% put new figures in a folder named by date, in the format 'yyyy-mm-dd'
figurefolder  = [tserver 'Figures' filesep 'TempFiguresVPA' filesep ...
  datestr(now,29) filesep];
if ~exist(figurefolder,'dir')
  mkdir(figurefolder)
end

%% define MWA configuration(s)

MWA = 'OldBatchOldFear';      % name for this microwire array configuration

lftchs = {'AD01','AD05'; ...  % mPFC array configuration, where increasing
  'AD02','AD06'; ...  % rows indicate electrodes ordered A -> P,
  'AD03','AD07'; ...  % and increasing columns indicate those
  'AD04','AD08'};     % ordered L -> R

rtchs = {'AD09','AD13'; ...   % BLA array configuration, where increasing
  'AD10','AD14'; ...   % rows indicate electrodes ordered A -> P,
  'AD11','AD15'; ...   % and increasing columns indicate those
  'AD12','AD16'};      % ordered L -> R

if exist([configfolder 'elec_' MWA '_Right.mat'],'file') && ...
    exist([configfolder 'layout_' MWA '_Right.mat'],'file')
  disp('using existing elec & layout files')
else
  cfg = [];   % all arrays were configured & implanted the same for this expt
  
  % array & target info
  cfg.atlascoord = [2.7, 0.50, -5.00; ... 	% AP/ML/DV relative to bregma
    -3.0, 5.20, -8.50];      % dim 1/2/3 for below
  cfg.angle     = [-6; 6];  % + angle means approach from medial, in degrees
  cfg.angledim  = [2; 2];   % both probes angled along ML dim
  cfg.elecspac  = [0.25, 0.25; ...  % in AP dim, then ML dim, for each probe
    0.25, 0.25];      % in mm
  
  cfg.label = {lftchs; rtchs}; 	% 2 cell arrays nested in another cell array
  cfg.side = {'Right';'Right'}; % which side of the brain each probe was on
  
  % calculate sensor positions & define layout
  MWAlayout(cfg,[MWA '_Right'],configfolder);
end

%% info needed for analyzing fear data, including all rats filenames
ratnums = [200; 202; 203; 204; 205; 210; 211; 212];
excluded = logical([0; 1; 0; 0; 0; 0; 1; 1]);   % see notes for why
side = {'Right';'Right';'Right';'Right';'Right';'Right';'Right';'Right'};
chNAc = cell(numel(ratnums),1);    % best channel to use for CFC
chBLA = cell(numel(ratnums),1);     % best channel to use for CFC
finalch = false([numel(ratnums),1]);
ratT = table(ratnums, excluded, side, chNAc, chBLA, finalch);
clearvars ratnums excluded side chmPFC chBLA finalch


% each row # here corresponds to cell row (1st dim) in other variables
ratnums = [361, 362, 363, 364, 377, 378, 379, 380;];
excluded = logical([0; 0; 0; 0; 0; 0; 0; 0]);   % see notes for why

Groups = {'VPA';'Saline';'VPA';'Saline';'VPA';'Saline';'VPA';'Saline';...
    'VPA';'Saline';'Saline'};
side = {'Right';'Right';'Right';'Right';'Right';'Right';'Right';'Right'};

chNAc = cell(numel(ratnums),1);    % best channel to use for CFC
chBLA = cell(numel(ratnums),1);     % best channel to use for CFC
finalch = false([numel(ratnums),1]);
ratT = table(ratnums, excluded, side, chNAc, chBLA, finalch);


% each column # here corresponds to cell column (2nd dim) in other variables
experiment.social.phases = {'Session1', 'Session2'}; 

experiment.RC.phases = {'conditioning', [7]; 'extinction', [2]};
experiment.RC.TLT = Phases{3} + Phases{4}; %total # of sessions of training
experiment.RC.TotalTrial = 60; % total # of trail per session

% each row # here corresponds to the numerical code that will be saved in
% trl and data.trialinfo to identify which trials correspond to which
% interval types
intervals = {'CagesObject'; 'AllRat'};

% each row # here corresponds to the numerical code that will represent
% which region's data is being used for phase or amplitude source data
regions = {'NAc'; 'BLA'};

% initialize variables
channels = cell(numel(ratnums),1);
targets = cell(numel(ratnums),1);
notes = cell(numel(ratnums),numel(phases));
nexfile = cell(numel(ratnums),numel(phases));
finalch = false([numel(ratnums),1]);

% any extra comments about each rat
notes{2,4} = 'subject rat knocked down USV microphone';
notes{4,3} = 'subject rat froze throughout phase 2';

% channels to use for each rat, defaults to 'AD*' if empty
channels{1} = {'AD05','AD13'};  
targets{1} = {'BLA','NAc'};  
finalch(1) = true;
channels{2} = {'AD05','AD13'};  
targets{2} = {'NAc','BLA'};  
finalch(2) = true;
channels{3} = {'AD05','AD13'};  
targets{3} = {'BLA','NAc'};  
finalch(3) = true;
channels{4} = {'AD05','AD13'};  
targets{4} = {'NAc','BLA'};  
finalch(4) = true;

%% filenames and invalidated trials
% Session 1
nexfile{1,1} = 'S:\Teresa\PlexonData Backup\333\social interaction\333_150326_0012_social1-aligned.nex';
nexfile{2,1} = 'S:\Teresa\PlexonData Backup\334\social interaction\334_150326_0013_social1-aligned.nex';
nexfile{3,1} = 'S:\Teresa\PlexonData Backup\335\social interaction\335_150327_0016_social1-aligned.nex';
nexfile{4,1} = 'S:\Teresa\PlexonData Backup\336\social interaction\336_150327_0017_social1-aligned.nex';

% Session 2
nexfile{1,2} = 'S:\Teresa\PlexonData Backup\333\social interaction\333_150401_0000_social2-aligned.nex';
nexfile{2,2} = 'S:\Teresa\PlexonData Backup\334\social interaction\334_150401_0001_social2-aligned.nex';
nexfile{3,2} = 'S:\Teresa\PlexonData Backup\335\social interaction\335_150402_0000_social2-aligned.nex';
nexfile{4,2} = 'S:\Teresa\PlexonData Backup\336\social interaction\336_150402_0001_social2-aligned.nex';

% Session 3
nexfile{1,3} = 'S:\Teresa\PlexonData Backup\333\social interaction\333_150408_0009_social3-aligned.nex';
nexfile{2,3} = 'S:\Teresa\PlexonData Backup\334\social interaction\334_150408_0010_social3-aligned.nex';
nexfile{3,3} = 'S:\Teresa\PlexonData Backup\335\social interaction\335_150409_0000_social3-aligned.nex';
nexfile{4,3} = 'S:\Teresa\PlexonData Backup\336\social interaction\336_150409_0001_social3-aligned.nex';

% Session 4
nexfile{1,4} = 'S:\Teresa\PlexonData Backup\333\social interaction\333_150415_0005_social4-aligned.nex';
nexfile{2,4} = 'S:\Teresa\PlexonData Backup\334\social interaction\334_150415_0006_social4-aligned.nex';
nexfile{3,4} = 'S:\Teresa\PlexonData Backup\335\social interaction\335_150416_0004_social4-aligned.nex';
nexfile{4,4} = 'S:\Teresa\PlexonData Backup\336\social interaction\336_150416_0005_social4-aligned.nex';

% Session 5
nexfile{1,3} = 'S:\Teresa\PlexonData Backup\333\social interaction\333_150408_0009_social3-aligned.nex';
nexfile{2,3} = 'S:\Teresa\PlexonData Backup\334\social interaction\334_150408_0010_social3-aligned.nex';
nexfile{3,3} = 'S:\Teresa\PlexonData Backup\335\social interaction\335_150409_0000_social3-aligned.nex';
nexfile{4,3} = 'S:\Teresa\PlexonData Backup\336\social interaction\336_150409_0001_social3-aligned.nex';

% Session 6
nexfile{1,4} = 'S:\Teresa\PlexonData Backup\333\social interaction\333_150415_0005_social4-aligned.nex';
nexfile{2,4} = 'S:\Teresa\PlexonData Backup\334\social interaction\334_150415_0006_social4-aligned.nex';
nexfile{3,4} = 'S:\Teresa\PlexonData Backup\335\social interaction\335_150416_0004_social4-aligned.nex';
nexfile{4,4} = 'S:\Teresa\PlexonData Backup\336\social interaction\336_150416_0005_social4-aligned.nex';

% Session 7
nexfile{1,3} = 'S:\Teresa\PlexonData Backup\333\social interaction\333_150408_0009_social3-aligned.nex';
nexfile{2,3} = 'S:\Teresa\PlexonData Backup\334\social interaction\334_150408_0010_social3-aligned.nex';
nexfile{3,3} = 'S:\Teresa\PlexonData Backup\335\social interaction\335_150409_0000_social3-aligned.nex';
nexfile{4,3} = 'S:\Teresa\PlexonData Backup\336\social interaction\336_150409_0001_social3-aligned.nex';

% Session 8
nexfile{1,4} = 'S:\Teresa\PlexonData Backup\333\social interaction\333_150415_0005_social4-aligned.nex';
nexfile{2,4} = 'S:\Teresa\PlexonData Backup\334\social interaction\334_150415_0006_social4-aligned.nex';
nexfile{3,4} = 'S:\Teresa\PlexonData Backup\335\social interaction\335_150416_0004_social4-aligned.nex';
nexfile{4,4} = 'S:\Teresa\PlexonData Backup\336\social interaction\336_150416_0005_social4-aligned.nex';

% Session 9
nexfile{1,4} = 'S:\Teresa\PlexonData Backup\333\social interaction\333_150415_0005_social4-aligned.nex';
nexfile{2,4} = 'S:\Teresa\PlexonData Backup\334\social interaction\334_150415_0006_social4-aligned.nex';
nexfile{3,4} = 'S:\Teresa\PlexonData Backup\335\social interaction\335_150416_0004_social4-aligned.nex';
nexfile{4,4} = 'S:\Teresa\PlexonData Backup\336\social interaction\336_150416_0005_social4-aligned.nex';

% Session 9
nexfile{1,4} = 'S:\Teresa\PlexonData Backup\333\social interaction\333_150415_0005_social4-aligned.nex';
nexfile{2,4} = 'S:\Teresa\PlexonData Backup\334\social interaction\334_150415_0006_social4-aligned.nex';
nexfile{3,4} = 'S:\Teresa\PlexonData Backup\335\social interaction\335_150416_0004_social4-aligned.nex';
nexfile{4,4} = 'S:\Teresa\PlexonData Backup\336\social interaction\336_150416_0005_social4-aligned.nex';

% Session 10
nexfile{1,4} = 'S:\Teresa\PlexonData Backup\333\social interaction\333_150415_0005_social4-aligned.nex';
nexfile{2,4} = 'S:\Teresa\PlexonData Backup\334\social interaction\334_150415_0006_social4-aligned.nex';
nexfile{3,4} = 'S:\Teresa\PlexonData Backup\335\social interaction\335_150416_0004_social4-aligned.nex';
nexfile{4,4} = 'S:\Teresa\PlexonData Backup\336\social interaction\336_150416_0005_social4-aligned.nex';

% Session 11
nexfile{1,4} = 'S:\Teresa\PlexonData Backup\333\social interaction\333_150415_0005_social4-aligned.nex';
nexfile{2,4} = 'S:\Teresa\PlexonData Backup\334\social interaction\334_150415_0006_social4-aligned.nex';
nexfile{3,4} = 'S:\Teresa\PlexonData Backup\335\social interaction\335_150416_0004_social4-aligned.nex';
nexfile{4,4} = 'S:\Teresa\PlexonData Backup\336\social interaction\336_150416_0005_social4-aligned.nex';
%% update FieldTrip

% change directory to local copy of FieldTrip
cd 'S:\Teresa\Analyses\code\gitSandbox\fieldtrip'

% Switch to master branch and update the working directory
!git checkout master

% update local master branch to the latest official version of FieldTrip
!git pull upstream master  

% update personal forked copy on GitHub (aka remote repository)
!git push origin master  

% remind yourself if you had any works in progress
disp('Available branches (* indicates currently active branch):');
!git branch

% change directory back to general code folder
cd 'S:\Teresa\Analyses\code'
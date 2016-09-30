%% info needed for analyzing fear data, including all rats filenames
%#ok<*SNASGU> just provides background info for other analysis protocols

datafolder    = 'S:\Teresa\Analyses\TempData\';
configfolder  = 'S:\Teresa\Analyses\MWAconfigs\';

% put new figures in a folder named by date, in the format 'yyyy-mm-dd' 
figurefolder  = ['S:\Teresa\Figures\TempFigures\' datestr(now,29) '\']; 
if ~exist(figurefolder,'dir')
  mkdir(figurefolder)
end

%% define MWA configuration(s)
% comment out all but the next line after the elec & layout files are saved

MWA = 'Diff4Fear';  % append suffix _Left or _Right for filenames

% cfg = [];
% 
% % array & target info
% cfg.atlascoord = [3.2, 0.40, -5.50; ... 	% AP/ML/DV relative to bregma
%                  -3.6, 4.80, -9.00];      % dim 1/2/3 for below
% cfg.angle     = [-6; 6];  % + angle means approach from medial, in degrees
% cfg.angledim  = [2; 2];   % both probes angled along ML dim
% cfg.elecspac  = [0.25, 0.375; ... 	% in AP dim, then ML dim, for each probe
%                  0.25, 0.375];      % in mm
% 
% lftchs = {'AD24','AD31'; ...  % farthest left array configuration, where
%           'AD22','AD29'; ...  % increasing rows indicate electrodes 
%           'AD20','AD27'; ...  % ordered A -> P, and increasing columns 
%           'AD18','AD25'; ...  % indicate those ordered L -> R
%           'AD23','AD32'; ...  
%           'AD21','AD30'; ...  % mPFC if implanted on right, 
%           'AD19','AD28'; ...  % BLA/CA3 if implanted on left
%           'AD17','AD26'};     
% 
% rtchs  = {'AD15','AD08'; ...  % farthest right array configuration, where
%           'AD13','AD06'; ...  % increasing rows indicate electrodes 
%           'AD11','AD04'; ...  % ordered A -> P, and increasing columns 
%           'AD09','AD02'; ...  % indicate those ordered L -> R
%           'AD16','AD07'; ...  
%           'AD14','AD05'; ...  % BLA/CA3 if implanted on right, 
%           'AD12','AD03'; ...  % mPFC if implanted on left
%           'AD10','AD01'};
% 
% cfg.shorter = {[1.5, 1.5; ...  % mPFC array
%                 1.0, 1.0; ...
%                 0.5, 0.5; ...  % how much shorter (in mm) each wire is than 
%                 0.0, 0.0; ...  % the longest used for measuring bregma  
%                 1.5, 1.5; ...  
%                 1.0, 1.0; ...  % in same arrangement as labels
%                 0.5, 0.5; ...  
%                 0.0, 0.0]; ...
%                [0.0, 0.0; ...  % BLA array
%                 0.5, 0.5; ...  
%                 1.0, 1.0; ...  % how much shorter (in mm) each wire is than   
%                 0.0, 0.0; ...  % the longest used for measuring bregma    
%                 0.5, 0.5; ...  
%                 1.0, 1.0; ...  % in same arrangement as labels  
%                 1.5, 1.5; ...  
%                 2.0, 2.0]};
% cfg.bregmaPt = [4, 1.5; ... 	% in row #, then column # for each array
%                 4, 1.5];      % 1.5 means centered btwn columns 1 & 2
%         
% %% for rats implanted on right side of brain
% 
% cfg.label = {lftchs; rtchs}; 	% 2 cell arrays nested in another cell array
% cfg.side = {'Right';'Right'}; % which side of the brain each probe was on
%        
% % calculate sensor positions & define layout
% MWAlayout(cfg,[MWA '_Right'],configfolder);
% 
% %% for rats implanted on left side of brain
% 
% cfg.label = {rtchs; lftchs}; 	% 2 cell arrays nested in another cell array
% cfg.side = {'Left';'Left'};   % which side of the brain each probe was on
%        
% % calculate sensor positions & define layout
% MWAlayout(cfg,[MWA '_Left'],configfolder);

%% experiment metadata

% each row # here corresponds to cell row (1st dim) in other variables
ratnums = [349];
excluded = logical([0]);   % see notes for why
side = {'Left'};
finalch = false([numel(ratnums),1]);
CSplus = {'Event007'};    % Event007 for 2kHz, Event008 for 6 kHz
CSminus = {'Event008'};
ratT = table(ratnums, excluded, side, finalch, CSplus, CSminus);
clearvars ratnums excluded side finalch CS*

% each column # here corresponds to cell column (2nd dim) in other variables
phases = {'Conditioning', 'Recall', 'Extinction'};  % add 'Baseline',

abbr = {'FC', 'Ext1', 'Ext2'};  % add 'BL', % for behavioral data

blocks = {'Habituation', 'Fear Recall', 'Extinction Recall'; ...
    'Acquisition', 'Early Extinction', 'Late Extinction'}; 

% each row # here corresponds to the numerical code that will be saved in
% trl and data.trialinfo to identify which subtrials correspond to which
% interval types (4th column of trl & 1st column of data.trialinfo is
% original tone number)
stimuli = {'CS+'; 'CS-'};   % (5th column of trl & 2nd column of data.trialinfo)
intervals = {'Before'; 'During'; 'After'};  % (6th column of trl & 3rd column of data.trialinfo)

% each row # here corresponds to the numerical code that will represent
% which region's data is being used for phase or amplitude source data
regions = {'PrL'; 'IL'; 'BLA'; 'CA3'};

% initialize variables
goodchs = cell(size(ratT,1),1);  % cell array of strings can't be contained within one cell of a table
notes = cell(size(ratT,1),numel(phases));
toneTS = cell(size(ratT,1),numel(phases));
nexfile = cell(size(ratT,1),numel(phases));
bestchs = table({},{},{},{},'VariableNames',regions); % best channels to use for cross-regional measures

% any extra comments about each rat/session
notes{1,1} = '';

%% channels to use for each rat, defaults to 'AD*' if empty
goodchs{1} = {'AD*','-AD02', '-AD03', '-AD04', '-AD05', '-AD06', ...
  '-AD08', '-AD09', '-AD10', '-AD11', '-AD12', '-AD15', '-AD16', ...
  '-AD17', '-AD18', '-AD19', '-AD20', '-AD21', '-AD22', '-AD28', ...
  '-AD29', '-AD32'};
bestchs.IL{1} = 'AD25';    
bestchs.PrL{1} = 'AD23';    
bestchs.BLA{1} = 'AD13';    
bestchs.CA3{1} = 'AD01';
ratT.finalch(1) = true;

%% filenames and invalidated trials
% Habituation & Acquisition (fear conditioning)
% nexfile{1,1} = 'S:\Teresa\PlexonData Backup\349\349_151105_0003-aligned.nex';
% nexfile{2,1} = 'S:\Teresa\PlexonData Backup\339\339_150513_0002-3mrg-aligned.nex';     
% nexfile{3,1} = 'S:\Teresa\PlexonData Backup\341\341_150624_0001-2mrg-aligned.nex';
% nexfile{4,1} = 'S:\Teresa\PlexonData Backup\342\342_150624_0003-4mrg-aligned.nex';
% nexfile{5,1} = 'S:\Teresa\PlexonData Backup\343\343_150624_0005-6mrg-aligned.nex';

% Recall (extinction 1)
nexfile{1,2} = 'S:\Teresa\PlexonData Backup\349\349_151105_0003-aligned.nex';
% nexfile{2,2} = 'S:\Teresa\PlexonData Backup\339\339_150516_0000-aligned.nex';
% nexfile{3,2} = 'S:\Teresa\PlexonData Backup\341\341_150627_0000-aligned.nex';
% nexfile{4,2} = 'S:\Teresa\PlexonData Backup\342\342_150627_0001-2mrg-aligned.nex';
% nexfile{5,2} = 'S:\Teresa\PlexonData Backup\343\343_150627_0003-aligned.nex';
% 
% % Extinction (extinction 2)
% nexfile{1,3} = 'S:\Teresa\PlexonData Backup\338\338_150517_0000-aligned.nex';
% nexfile{2,3} = 'S:\Teresa\PlexonData Backup\339\339_150517_0002-aligned.nex';     
% nexfile{3,3} = 'S:\Teresa\PlexonData Backup\341\341_150628_0000_VideoLost-aligned.nex';
% nexfile{5,3} = 'S:\Teresa\PlexonData Backup\343\343_150628_0000-aligned.nex';

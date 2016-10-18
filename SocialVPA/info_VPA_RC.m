%% info needed for analyzing fear data, including all rats filenames
%#ok<*SNASGU> just provides background info for other analysis protocols

datafolder    = [tserver 'Analyses' filesep 'TempDataVPA' filesep];
configfolder  = [tserver 'Analyses' filesep 'MWAconfigs' filesep];

% put new figures in a folder named by date, in the format 'yyyy-mm-dd'
figurefolder  = [tserver 'Figures' filesep 'TempFiguresVPA' filesep ...
 'CommitteeMeeting' filesep datestr(now,29) filesep];
if ~exist(figurefolder,'dir')
  mkdir(figurefolder)
end

%% define MWA configuration(s)

% MWA = '16chSocialRight';      % name for this microwire array configuration
% 
% lftchs = {'AD01','AD05'; ...  % mPFC array configuration, where increasing
%   'AD02','AD06'; ...  % rows indicate electrodes ordered A -> P,
%   'AD03','AD07'; ...  % and increasing columns indicate those
%   'AD04','AD08'};     % ordered L -> R
% 
% rtchs = {'AD09','AD13'; ...   % BLA array configuration, where increasing
%   'AD10','AD14'; ...   % rows indicate electrodes ordered A -> P,
%   'AD11','AD15'; ...   % and increasing columns indicate those
%   'AD12','AD16'};      % ordered L -> R
% 
% if exist([configfolder 'elec_' MWA '_Right.mat'],'file') && ...
%     exist([configfolder 'layout_' MWA '_Right.mat'],'file')
%   disp('using existing elec & layout files')
% else
%   cfg = [];   % all arrays were configured & implanted the same for this expt
%   
%   % array & target info
%   cfg.atlascoord = [1.7, 1.60, -7.20; ... 	% AP/ML/DV relative to bregma
%     -3.0, 4.80, -8.60];      % dim 1/2/3 for below
%   cfg.angle     = [-6; 6];  % + angle means approach from medial, in degrees
%   cfg.angledim  = [2; 2];   % both probes angled along ML dim
%   cfg.elecspac  = [0.25, 0.25; ...  % in AP dim, then ML dim, for each probe
%     0.25, 0.25];      % in mm
%   
%   cfg.label = {lftchs; rtchs}; 	% 2 cell arrays nested in another cell array
%   cfg.side = {'Right';'Right'}; % which side of the brain each probe was on
%   
%   % calculate sensor positions & define layout
%   MWAlayout(cfg,[MWA '_Right'],configfolder);
% end
% 
% % left
% MWA = '16chSocialLeft';      % name for this microwire array configuration
% 
% lftchs = {'AD01','AD05'; ...  % BLA array configuration, where increasing
%   'AD02','AD06'; ...  % rows indicate electrodes ordered A -> P,
%   'AD03','AD07'; ...  % and increasing columns indicate those
%   'AD04','AD08'};     % ordered L -> R
% 
% rtchs = {'AD09','AD13'; ...   % NAc array configuration, where increasing
%   'AD10','AD14'; ...   % rows indicate electrodes ordered A -> P,
%   'AD11','AD15'; ...   % and increasing columns indicate those
%   'AD12','AD16'};      % ordered L -> R
% 
% if exist([configfolder 'elec_' MWA '_Left.mat'],'file') && ...
%     exist([configfolder 'layout_' MWA '_Left.mat'],'file')
%   disp('using existing elec & layout files')
% else
%   cfg = [];   % all arrays were configured & implanted the same for this expt
%   
%   % array & target info
%   cfg.atlascoord = [ -3.0, 4.80, -8.60; ... 	% AP/ML/DV relative to bregma
%      1.7, 1.60, -7.20];      % dim 1/2/3 for below
%   cfg.angle     = [6; -6];  % + angle means approach from medial, in degrees
%   cfg.angledim  = [2; 2];   % both probes angled along ML dim
%   cfg.elecspac  = [0.25, 0.25; ...  % in AP dim, then ML dim, for each probe
%     0.25, 0.25];      % in mm
%   
%   cfg.label = {lftchs; rtchs}; 	% 2 cell arrays nested in another cell array
%   cfg.side = {'Left';'Left'}; % which side of the brain each probe was on
%   
%   % calculate sensor positions & define layout
%   MWAlayout(cfg,[MWA '_Left'],configfolder);
% end

MWA = '16chSocial';

%% info needed for analyzing RC data, including all rats filenames
% RC = food reinforcement conditioning
ratnums = [361; 362; 363; 364; 377; 378; 379; 380];
excluded = logical([0; 0; 0; 0; 0; 0; 0; 0]);   % see notes for why
treatment = {'VPA'; 'SAL'};
groups = {'VPA';'Saline';'VPA';'Saline';'VPA';'Saline';'VPA';'Saline'};
side = {'Right';'Left';'Left';'Right';'Right';'Left';'Left';'Right'};

chNAc = cell(numel(ratnums),1);    % best channel to use for CFC
chBLA = cell(numel(ratnums),1);     % best channel to use for CFC

chNAc{1} = 'AD02';
chNAc{2} = 'AD13';
chNAc{3} = 'AD12';
chNAc{4} = 'AD07';
chNAc{5} = 'AD06';
chNAc{6} = 'AD13';
chNAc{7} = 'AD12';
chNAc{8} = 'AD07';

chBLA{1} = 'AD12';
chBLA{2} = 'AD05';
chBLA{3} = 'AD02';
chBLA{4} = 'AD13';
chBLA{5} = 'AD10';
chBLA{6} = 'AD05';
chBLA{7} = 'AD05';
chBLA{8} = 'AD12';

finalch = false([numel(ratnums),1]);
ratT = table(ratnums, excluded, side, chNAc, chBLA, finalch, groups);

VPAgroupInd = false(size(groups));
SALgroupInd = false(size(groups));
for r = 1:numel(ratnums)
    VPAgroupInd(r,1) = strcmp(ratT.groups{r},'VPA');  
end


for r = 1:numel(ratnums)
    SALgroupInd(r,1) = strcmp(ratT.groups{r},'Saline');
end
VPAgroup = ratnums(VPAgroupInd);
SALgroup = ratnums(SALgroupInd);

clearvars ratnums excluded side chNAc chBLA finalch groups

% each column # here corresponds to cell column (2nd dim) in other variables

phases = {'ConditioningDay1', 'ConditioningDay2', 'ConditioningDay3', ...
    'ConditioningDay4', 'ConditioningDay5', 'ConditioningDay6', ...
    'ConditioningDay7', 'ExtinctionDay1', 'ExtinctionDay2'};

abbr = {'RC1', 'RC2', 'RC3', 'RC4', 'RC5', 'RC6', 'RC7', 'Ext1', 'Ext2'};
  

blocks = {'RC1_1', 'RC1_2', 'RC2_1', 'RC2_2', 'RC3_1', 'RC3_2', 'RC4_1',...
    'RC4_2', 'RC5_1', 'RC5_2', 'RC6_0', 'RC6_2', 'RC7_1', 'RC7_2', ...
    'Ext1_1', 'Ext1_2', 'Ext2_1', 'Ext2_2'};

TLT = numel(blocks); %total # of sessions of training
TotalTrial = 60; % total # of trail per session

% each row # here corresponds to the numerical code that will be saved in
% trl and data.trialinfo to identify which subtrials correspond to which
% interval types
intervals = {'Before'; 'During'; 'After'};

% each row # here corresponds to the numerical code that will represent
% which region's data is being used for phase or amplitude source data
regions = {'NAc'; 'BLA'};

% initialize variables
goodchs   = cell(size(ratT,1),1);  % cellstr can't fit in 1 cell of a table
notdeadchs = cell(size(ratT,1),1);
notes     = cell(size(ratT,1),numel(phases));
toneTS    = cell(size(ratT,1),numel(phases));
nexfile   = cell(size(ratT,1),numel(phases));
BLnexfile   = cell(size(ratT,1),1);
BLtoneTS   = cell(size(ratT,1),1);
chNAc = cell(size(ratT,1),1);    % best channel to use for CFC
chBLA = cell(size(ratT,1),1);     % best channel to use for CFC

% any extra comments about each 
load MisTS.mat
for r = 1:4
    for p = 1:4
        toneTS{r,p+2} = MisTS {r,p};
    end
end

notes{1,3} = 'tone timestamps for 361''s RC3 are in "toneTS{1,3}"';
% toneTS{1,3} = [];
notes{1,4} = 'tone timestamps for 361''s RC4 are in "toneTS{1,4}"';
% toneTS{1,4} = [];
notes{1,5} = 'tone timestamps for 361''s RC5 are in "toneTS{1,5}"';
% toneTS{1,5} = [];
notes{1,6} = 'tone timestamps for 361''s RC6 are in "toneTS{1,6}"';
% toneTS{1,6} = [];
notes{2,3} = 'tone timestamps for 362''s RC3 are in "toneTS{2,3}"';
% toneTS{2,3} = [];
notes{2,4} = 'tone timestamps for 362''s RC4 are in "toneTS{2,4}"';
% toneTS{2,4} = [];
notes{2,5} = 'tone timestamps for 362''s RC5 are in "toneTS{2,5}"';
% toneTS{2,5} = [];
notes{2,5} = 'tone timestamps for 362''s RC6 are in "toneTS{2,6}"';
% toneTS{2,6} = [];
notes{3,3} = 'tone timestamps for 363''s RC3 are in "toneTS{3,3}"';
% toneTS{3,3} = [];
notes{3,4} = 'tone timestamps for 363''s RC4 are in "toneTS{3,4}"';
% toneTS{3,4} = [];
notes{3,5} = 'tone timestamps for 363''s RC5 are in "toneTS{3,5}"';
% toneTS{3,5} = [];
notes{3,6} = 'tone timestamps for 363''s RC6 are in "toneTS{3,6}"';
% toneTS{3,6} = [];
notes{4,3} = 'tone timestamps for 363''s RC3 are in "toneTS{4,3}"';
% toneTS{4,3} = [];
notes{4,4} = 'tone timestamps for 364''s RC4 are in "toneTS{4,4}"';
% toneTS{4,4} = [];
notes{4,5} = 'tone timestamps for 364''s RC5 are in "toneTS{4,5}"';
% toneTS{4,5} = [];
notes{4,6} = 'tone timestamps for 364''s RC6 are in "toneTS{4,6}"';
% toneTS{4,6} = [];
notes{6,3} = 'headstage unplugged once';
notes{7,2} = 'headstage unplugged once';
notes{7,4} = 'headstage unplugged three times';
notes{7,5} = 'headstage unplugged once';
notes{7,6} = 'headstage unplugged twice';
notes{7,7} = 'headstage unplugged twice';

BLtoneTS{1} = 725000;
BLtoneTS{2} = 619000;
BLtoneTS{3} = 741000;
BLtoneTS{4} = 854000;
BLtoneTS{5} = 55000;
BLtoneTS{6} = 236000;
BLtoneTS{7} = 12000;
BLtoneTS{8} = 28000;

chNAc{1} = 'AD02';
chNAc{2} = 'AD13';
chNAc{3} = 'AD12';
chNAc{4} = 'AD07';
chNAc{5} = 'AD06';
chNAc{6} = 'AD13';
chNAc{7} = 'AD12';
chNAc{8} = 'AD07';

chBLA{1} = 'AD12';
chBLA{2} = 'AD05';
chBLA{3} = 'AD02';
chBLA{4} = 'AD13';
chBLA{5} = 'AD10';
chBLA{6} = 'AD05';
chBLA{7} = 'AD05';
chBLA{8} = 'AD12';

%% channels to use for each rat, defaults to 'AD*' if empty
goodchs{1} = {'AD*'};
goodchs{2} = {'AD*'};
goodchs{3} = {'AD*'};
goodchs{4} = {'AD*'};
goodchs{5} = {'AD*'};
goodchs{6} = {'AD*'};
goodchs{7} = {'AD*'};
goodchs{8} = {'AD*'};
%% filenames
% Can't use PlexUtil or NeuroExplorer merged files because either FieldTrip
% crashes or the timestamps are off after the merge.
% FT_preproc_Fear_TEM.m can handle this cellstr.

% Baseline recording in social chamber
BLnexfile{1,1} = [tserver 'PlexonData Backup' filesep '361' filesep ...
  '361_160323_0000-aligned.nex'];
BLnexfile{2,1} = [tserver 'PlexonData Backup' filesep '362' filesep ...
  '362_160323_0001-aligned.nex'];
BLnexfile{3,1} = [tserver 'PlexonData Backup' filesep '363' filesep ...
  '363_160323_0002-aligned.nex'];
BLnexfile{4,1} = [tserver 'PlexonData Backup' filesep '364' filesep ...
  '364_160323_0003-aligned.nex'];
BLnexfile{5,1} = [tserver 'PlexonData Backup' filesep '377' filesep ...
  '377_160629_0001-aligned.nex'];
BLnexfile{6,1} = [tserver 'PlexonData Backup' filesep '378' filesep ...
  '378_160629_0002-aligned.nex'];
BLnexfile{7,1} = [tserver 'PlexonData Backup' filesep '379' filesep ...
  '379_160629_0003-aligned.nex'];
BLnexfile{8,1} = [tserver 'PlexonData Backup' filesep '380' filesep ...
  '380_160629_0004-aligned.nex'];


% Conditioning Day 1
nexfile{1,1} = [tserver 'PlexonData Backup' filesep '361' filesep ...
  '361_160330_0001-aligned.nex'];
nexfile{2,1} = [tserver 'PlexonData Backup' filesep '362' filesep ...
  '362_160330_0000-aligned.nex'];
nexfile{3,1} = [tserver 'PlexonData Backup' filesep '363' filesep ...
  '363_160330_0002-aligned.nex'];
nexfile{4,1} = [tserver 'PlexonData Backup' filesep '364' filesep ...
  '364_160330_0003-aligned.nex'];
nexfile{5,1} = [tserver 'PlexonData Backup' filesep '377' filesep ...
  '377_160706_0000-aligned.nex'];
nexfile{6,1} = [tserver 'PlexonData Backup' filesep '378' filesep ...
  '378_160706_0001-aligned.nex'];
nexfile{7,1} = [tserver 'PlexonData Backup' filesep '379' filesep ...
  '379_160707_0002-aligned_TSm.nex'];
nexfile{8,1} = [tserver 'PlexonData Backup' filesep '380' filesep ...
  '380_160707_0003-aligned.nex'];

% Conditioning Day 2
nexfile{1,2} = [tserver 'PlexonData Backup' filesep '361' filesep ...
  '361_160331_0000-aligned.nex'];
nexfile{2,2} = [tserver 'PlexonData Backup' filesep '362' filesep ...
  '362_160331_0001-aligned.nex'];
nexfile{3,2} = [tserver 'PlexonData Backup' filesep '363' filesep ...
  '363_160331_0002-aligned.nex'];
nexfile{4,2} = [tserver 'PlexonData Backup' filesep '364' filesep ...
  '364_160331_0003-aligned.nex'];
nexfile{5,2} = [tserver 'PlexonData Backup' filesep '377' filesep ...
  '377_160707_0000-aligned.nex'];
nexfile{6,2} = [tserver 'PlexonData Backup' filesep '378' filesep ...
  '378_160707_0001-aligned.nex'];
nexfile{7,2} = {[tserver 'PlexonData Backup' filesep '379' filesep ...
  '379_160708_0003-aligned_TSm.nex']; [tserver 'PlexonData Backup' ...
  filesep '379' filesep '379_160708_0004-aligned_TSm.nex']};
nexfile{8,2} = [tserver 'PlexonData Backup' filesep '380' filesep ...
  '380_160708_0005-aligned.nex'];

% Conditioning Day 3
nexfile{1,3} = [tserver 'PlexonData Backup' filesep '361' filesep ...
  '361_160401_0000-aligned.nex'];
nexfile{2,3} = [tserver 'PlexonData Backup' filesep '362' filesep ...
  '362_160401_0001-aligned.nex'];
nexfile{3,3} = [tserver 'PlexonData Backup' filesep '363' filesep ...
  '363_160401_0002-aligned.nex'];
nexfile{4,3} = [tserver 'PlexonData Backup' filesep '364' filesep ...
  '364_160401_0003-aligned.nex'];
nexfile{5,3} = [tserver 'PlexonData Backup' filesep '377' filesep ...
  '377_160708_0000-aligned.nex'];
nexfile{6,3} = {[tserver 'PlexonData Backup' filesep '378' filesep ...
  '378_160708_0001-aligned_TSm.nex'];[tserver 'PlexonData Backup' filesep ...
  '378' filesep '378_160708_0002-aligned_TSm.nex']};
nexfile{7,3} = [tserver 'PlexonData Backup' filesep '379' filesep ...
  '379_160709_0002-aligned.nex'];
nexfile{8,3} = [tserver 'PlexonData Backup' filesep '380' filesep ...
  '380_160709_0003-aligned.nex'];

% Conditioning Day 4
nexfile{1,4} = [tserver 'PlexonData Backup' filesep '361' filesep ...
  '361_160402_0000-aligned.nex'];
nexfile{2,4} = [tserver 'PlexonData Backup' filesep '362' filesep ...
  '362_160402_0001-aligned.nex'];
nexfile{3,4} = [tserver 'PlexonData Backup' filesep '363' filesep ...
  '363_160402_0002-aligned.nex'];
nexfile{4,4} = [tserver 'PlexonData Backup' filesep '364' filesep ...
  '364_160402_0003-aligned.nex'];
nexfile{5,4} = [tserver 'PlexonData Backup' filesep '377' filesep ...
  '377_160709_0000-aligned.nex'];
nexfile{6,4} = [tserver 'PlexonData Backup' filesep '378' filesep ...
  '378_160709_0001-aligned.nex'];
nexfile{7,4} = {[tserver 'PlexonData Backup' filesep '379' filesep ...
  '379_160710_0002-aligned_TSm.nex']; [tserver 'PlexonData Backup' ...
  filesep '379' filesep '379_160710_0003-aligned_TSm.nex']; [tserver ...
  'PlexonData Backup' filesep '379' filesep ...
  '379_160710_0004-aligned_TSm.nex']; [tserver 'PlexonData Backup' ...
  filesep '379' filesep '379_160710_0005-aligned_TSm.nex']};
nexfile{8,4} = [tserver 'PlexonData Backup' filesep '380' filesep ...
  '380_160710_0006-aligned.nex'];

% Conditioning Day 5
nexfile{1,5} = [tserver 'PlexonData Backup' filesep '361' filesep ...
  '361_160403_0000-aligned.nex'];
nexfile{2,5} = [tserver 'PlexonData Backup' filesep '362' filesep ...
  '362_160403_0001-aligned.nex'];
nexfile{3,5} = [tserver 'PlexonData Backup' filesep '363' filesep ...
  '363_160403_0002-aligned.nex'];
nexfile{4,5} = [tserver 'PlexonData Backup' filesep '364' filesep ...
  '364_160403_0003-aligned.nex'];
nexfile{5,5} = [tserver 'PlexonData Backup' filesep '377' filesep ...
  '377_160710_0000-aligned.nex'];
nexfile{6,5} = [tserver 'PlexonData Backup' filesep '378' filesep ...
  '378_160710_0001-aligned.nex'];
nexfile{7,5} = {[tserver 'PlexonData Backup' filesep '379' filesep ...
  '379_160711_0002-aligned.nex']; [tserver 'PlexonData Backup' filesep ...
  '379' filesep '379_160711_0003-aligned.nex']};
nexfile{8,5} = [tserver 'PlexonData Backup' filesep '380' filesep ...
  '380_160711_0004-aligned.nex'];

% Conditioning Day 6
nexfile{1,6} = [tserver 'PlexonData Backup' filesep '361' filesep ...
  '361_160404_0001-aligned.nex'];
nexfile{2,6} = [tserver 'PlexonData Backup' filesep '362' filesep ...
  '362_160404_0002-aligned.nex'];
nexfile{3,6} = [tserver 'PlexonData Backup' filesep '363' filesep ...
  '363_160404_0003-aligned.nex'];
nexfile{4,6} = [tserver 'PlexonData Backup' filesep '364' filesep ...
  '364_160404_0004-aligned.nex'];
nexfile{5,6} = [tserver 'PlexonData Backup' filesep '377' filesep ...
  '377_160711_0000-aligned.nex'];
nexfile{6,6} = [tserver 'PlexonData Backup' filesep '378' filesep ...
  '378_160711_0001-aligned.nex'];
nexfile{7,6} = {[tserver 'PlexonData Backup' filesep '379' filesep ...
  '379_160712_0002-aligned_TSm.nex']; [tserver 'PlexonData Backup' ...
  filesep '379' filesep '379_160712_0003-aligned_TSm.nex']; ...
  [tserver 'PlexonData Backup' filesep '379' filesep ...
  '379_160712_0004-aligned_TSm.nex']};
nexfile{8,6} = [tserver 'PlexonData Backup' filesep '380' filesep ...
  '380_160712_0005-aligned.nex'];

% Conditioning Day 7
nexfile{1,7} = [tserver 'PlexonData Backup' filesep '361' filesep ...
  '361_160405_0000-aligned.nex'];
nexfile{2,7} = [tserver 'PlexonData Backup' filesep '362' filesep ...
  '362_160405_0001-aligned.nex'];
nexfile{3,7} = [tserver 'PlexonData Backup' filesep '363' filesep ...
  '363_160405_0002-aligned.nex'];
nexfile{4,7} = [tserver 'PlexonData Backup' filesep '364' filesep ...
  '364_160405_0003-aligned.nex'];
nexfile{5,7} = [tserver 'PlexonData Backup' filesep '377' filesep ...
  '377_160712_0000-aligned.nex'];
nexfile{6,7} = [tserver 'PlexonData Backup' filesep '378' filesep ...
  '378_160712_0001-aligned.nex'];
nexfile{7,7} = {[tserver 'PlexonData Backup' filesep '379' filesep ...
  '379_160713_0002-aligned_TSm.nex']; [tserver 'PlexonData Backup' ...
  filesep '379' filesep '379_160713_0003-aligned_TSm.nex']; ...
  [tserver 'PlexonData Backup' filesep '379' filesep ...
  '379_160713_0004-aligned_TSm.nex']};
nexfile{8,7} = [tserver 'PlexonData Backup' filesep '380' filesep ...
  '380_160713_0005-aligned.nex'];

% Extinction Day 1
nexfile{1,8} = [tserver 'PlexonData Backup' filesep '361' filesep ...
  '361_160406_0000-aligned.nex'];
nexfile{2,8} = [tserver 'PlexonData Backup' filesep '362' filesep ...
  '362_160406_0001-aligned.nex'];
nexfile{3,8} = [tserver 'PlexonData Backup' filesep '363' filesep ...
  '363_160406_0002-aligned.nex'];
nexfile{4,8} = [tserver 'PlexonData Backup' filesep '364' filesep ...
  '364_160406_0003-aligned.nex'];
nexfile{5,8} = [tserver 'PlexonData Backup' filesep '377' filesep ...
  '377_160713_0000-aligned.nex'];
nexfile{6,8} = [tserver 'PlexonData Backup' filesep '378' filesep ...
  '378_160713_0001-aligned.nex'];
nexfile{7,8} = [tserver 'PlexonData Backup' filesep '379' filesep ...
  '379_160714_0002-aligned.nex'];
nexfile{8,8} = [tserver 'PlexonData Backup' filesep '380' filesep ...
  '380_160714_0003-aligned.nex'];

% Extinction Day 2
nexfile{1,9} = [tserver 'PlexonData Backup' filesep '361' filesep ...
  '361_160407_0004-aligned.nex'];
nexfile{2,9} = [tserver 'PlexonData Backup' filesep '362' filesep ...
  '362_160407_0005-aligned.nex'];
nexfile{3,9} = [tserver 'PlexonData Backup' filesep '363' filesep ...
  '363_160407_0006-aligned.nex'];
nexfile{4,9} = [tserver 'PlexonData Backup' filesep '364' filesep ...
  '364_160407_0007-aligned.nex'];
nexfile{5,9} = [tserver 'PlexonData Backup' filesep '377' filesep ...
  '377_160714_0000-aligned.nex'];
nexfile{6,9} = [tserver 'PlexonData Backup' filesep '378' filesep ...
  '378_160714_0001-aligned.nex'];
nexfile{7,9} = [tserver 'PlexonData Backup' filesep '379' filesep ...
  '379_160715_0001-aligned.nex'];
nexfile{8,9} = [tserver 'PlexonData Backup' filesep '380' filesep ...
  '380_160715_0000-aligned.nex'];

%% complete workflow:
% 0) align original .plx files, save as .nex
% 1) FT_preproc_Fear_TEM - Load all data from -aligned.nex files into
% FieldTrip format & merge into 1 dataset per rat, using new trialfun_TEM.m
% and supporting a cell array of strings for multiple filenames within one
% phase (to avoid merged NEX files, which are hard to read correctly).
% 2) FT_rejectArt_Fear_TEM
% 3) FT_ica_Fear_TEM
% 4) spectra/coher
% 5) cross-frequency
% 6) compare to behavior
% 7) granger causality?
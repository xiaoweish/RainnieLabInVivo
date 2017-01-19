%% info needed for analyzing original fear data from both batches
%#ok<*SNASGU> just provides background info for other analysis protocols

%% experiment metadata

% each row # here corresponds to cell row (1st dim) in other variables
ratnums = [200; 202; 203; 204; 205; 210; 211; 212; ...
  338; 339; 341; 342; 343];   % 340 lost headcap during 6th shock

excluded = logical([0; 0; 0; 0; 0; 0; 1; 0; ...
  0; 0; 0; 0; 0]);
MWA = [repmat({'OldBatchOldFear'},[8,1]); ...
  repmat({'NewBatchOldFear'},[5,1])];
side = {'Right';'Right';'Right';'Right';'Right';'Right';'Right';'Right'; ...
  'Left';'Right';'Right';'Left';'Right'};
finalch = false(size(ratnums));

% Event006 for 4 kHz, Event007 for 2 kHz, Event008 for 6 kHz
CSplus = repmat({'Event006'},size(ratnums));

ratT = table(ratnums, excluded, MWA, side, CSplus, finalch);
clearvars ratn* excluded MWA side finalch CS*

% column labels for data.trialinfo
% (4th column of cfg.trl = 1st column of data.trialinfo)
infotype = {'OrigTrialNum','StimulusType','PhaseNum','Intervals'};

% each row # here corresponds to the numerical code that will be saved in
% cfg.trl and data.trialinfo to identify which subtrials correspond to
% which interval types (0 means no stimulus)
stimuli = {'CS+'};      % 2nd column of data.trialinfo
stimstr = {'CSplus'};   % alternate strings for variable names, fieldnames, etc.
intervals = {'Before'; 'During'; 'After'};  % when divided into subtrials relative to tone

% each column # here corresponds to cell column (2nd dim) in other vars.
% also 3rd column of data.trialinfo
phases = {'Conditioning', 'Recall', 'Extinction', 'Baseline'};
% added Baseline last to avoid re-numbering files, etc.
abbr = {'FC', 'Ext1', 'Ext2', 'BL'};  % for filenames

% expected # of trials per phase, for error checking
expected = [17 15 15 1];

% each row # here corresponds to the numerical code that will represent
% which region's data is being used for phase or amplitude source data
regions = {'mPFC'; 'BLA'};

% add table columns for single best channel in each region to use for
% cross-regional measures
ratT = [ratT table(cell(size(ratT,1)),cell(size(ratT,1)), ...
  cell(size(ratT,1)),cell(size(ratT,1)), ...
  'VariableNames',regions)];

% initialize variables
goodchs = cell(size(ratT,1),1);  % cell array of strings can't be contained within one cell of a table
notes = cell(size(ratT,1),numel(phases));
nexfile = cell(size(ratT,1),numel(phases));
bestchs = cell2struct(cell(size(ratT,1),4),regions,2);

% any extra comments about each rat/session
notes{1,3} = 'tone timestamps for 200''s Extinction are in "toneTS{1,3}"';
% I can't remember what happened here or how I retrieved them, so I should
% probably look back at these files at some point.
toneTS{1,3} = [486759 863759 1204759 1420759 1628759 1976759 2142759 ...
  2350759 2673759 2906759 3088759 3459759 3731760 3981760 4294760];
notes{2,3} = 'failed extinction';   % or really delayed
notes{7,2} = 'lost headcap before recall';  % excluded
notes{8,2} = 'failed to consolidate & express fear learning';   % not the latent inhibition rat (215)
notes{9,1} = ['Only has array in the BLA.  ' ...
  'Headstage unplugged after 2nd fear tone, ' ...
  'replugged and continued with modified FC schedule a few min later.'];
notes{11,3} = 'video recording of ext2 is lost'; % probably saved over by 343's 0000.avi (verified match by recording duration)
notes{12,3} = 'lost headcap before ext2';

%% wavelet parameters for time-frequency analysis

wav.res = 20;   % # of frequency bins per power of 2, optimized for < 2.5 Hz smoothing @ 60 Hz & < 29.5 s wavelet lengths
wav.foi = 2.^(0:(1/wav.res):log2(300));  % needs to start at 0 to use integers (lower bands require too much time)
wav.width = floor(1/((wav.foi(2)/wav.foi(1))-1));  % floor is just to be able to report an integer, and for freqs to smooth at least as far as next step
% definitions of standard deviation in frequency & time:  sf = wav.foi ./ wav.width;   st = 1 ./ (2*pi .* sf);
wav.gwidth = 3;  % 3 is minimum, pi would make the wavelet length = 1/foi * width # of cycles (higher values increase temporal smoothing w/o decreasing frequency res)
wav.wavlen = (wav.gwidth .* wav.width) ./ (pi .* wav.foi);
wav.toi = -30:min(wav.wavlen)/2:60;  % time windows overlap by at least 50%
wav.BLtoi = 0:min(wav.wavlen)/2:600; % for baseline files

%% for smoothed visualization & less memory use

tshift = 0.25;          % shift time windows by tshift
smtoi = -30:tshift:60;  % average powspctrm within +/- tshift of each

%% multitaper params for calculation of power & coherence without time dim
% or in manually sliding time windows

mtm.method    = 'mtmfft';
mtm.output    = 'powandcsd';
mtm.foilim    = [0.7, 300];   % full frequency range of preamp filters
mtm.toilim    = [0, 29.5];
fsample       = 1000;
mtm.pad       = (2^nextpow2(range(mtm.toilim)*fsample))/fsample;
mtm.tapsmofrq = max(0.25, 2/range(mtm.toilim));  % don't care about bands narrower than 2*this
mtm.minlength = 2/mtm.tapsmofrq;  % in each artifact-free subtrial, ndatsample must be >= 2/W

%% temp storage locations

if ~isdir(tserver)
  disp('You do not appear to be connected to the S drive.')
  warning('Inputs may not be accessible, and outputs will be stored locally.')
  
  datafolder = [fileparts(userpath) filesep 'TempData' filesep];
  
  if ~exist(datafolder,'dir')
    mkdir(datafolder)
  end
  
  figurefolder  = [fileparts(userpath) filesep 'TempFigures' filesep];
else
  datafolder    = [tserver 'Analyses' filesep 'TempData' filesep ...
    'OrigFear' filesep];
  
  if ~exist(datafolder,'dir')
    mkdir(datafolder)
  end
  
  for r = 1:size(ratT,1)
    % put intermediate data files in a folder named by rat #
    ratfolder  = [datafolder num2str(ratT.ratnums(r)) filesep];
    if ~exist(ratfolder,'dir')
      mkdir(ratfolder)
    end
  end
  
  configfolder  = [tserver 'Analyses' filesep 'MWAconfigs' filesep];
  
  % put new figures in a folder named by date, in the format 'yyyy-mm-dd'
  figurefolder  = [tserver 'Figures' filesep 'TempFigures' filesep ...
    datestr(now,29) filesep];
end

if ~exist(figurefolder,'dir')
  mkdir(figurefolder)
end

%% define MWA configuration(s)

lftchs = {'AD01','AD05'; ...  % farthest left array configuration, where
  'AD02','AD06'; ...  % increasing rows indicate electrodes ordered A -> P,
  'AD03','AD07'; ...  % and increasing columns indicate those ordered L -> R.
  'AD04','AD08'};   % mPFC if implanted on right, BLA if implanted on left.

rtchs  = {'AD09','AD13'; ...  % farthest left array configuration, where
  'AD10','AD14'; ...  % increasing rows indicate electrodes ordered A -> P,
  'AD11','AD15'; ...  % and increasing columns indicate those ordered L -> R.
  'AD12','AD16'};   % BLA if implanted on right, mPFC if implanted on left.

allchs = sort([lftchs(:); rtchs(:)]);

if ~isdir(tserver)
  warning('MWA config files are not currently accessible.  They can be recreated locally if necessary.')
else
  MWA = 'OldBatchOldFear';      % name for this microwire array configuration
  
  if exist([configfolder 'elec_' MWA '_Right.mat'],'file') && ...
      exist([configfolder 'layout_' MWA '_Left.mat'],'file')
    disp('using existing elec & layout files')
  else
    cfg = [];
    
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
  
  MWA = 'NewBatchOldFear';  % append suffix _Left or _Right for filenames
  
  if exist([configfolder 'elec_' MWA '_Right.mat'],'file') && ...
      exist([configfolder 'layout_' MWA '_Left.mat'],'file')
    disp('using existing elec & layout files')
  else
    cfg = [];
    
    % array & target info
    cfg.atlascoord = [2.7, 0.50, -6.00; ... 	% AP/ML/DV relative to bregma
      -3.0, 4.80, -8.60];      % dim 1/2/3 for below
    cfg.angle     = [-6; 6];  % + angle means approach from medial, in degrees
    cfg.angledim  = [2; 2];   % both probes angled along ML dim
    cfg.elecspac  = [0.25, 0.25; ...  % in AP dim, then ML dim, for each probe
      0.25, 0.25];      % in mm
    
    %% for rats implanted on right side of brain
    
    cfg.label = {lftchs; rtchs}; 	% 2 cell arrays nested in another cell array
    cfg.side = {'Right';'Right'}; % which side of the brain each probe was on
    
    % calculate sensor positions & define layout
    MWAlayout(cfg,[MWA '_Right'],configfolder);
    
    %% for rats implanted on left side of brain
    
    cfg.label = {rtchs; lftchs}; 	% 2 cell arrays nested in another cell array
    cfg.side = {'Left';'Left'};   % which side of the brain each probe was on
    
    % calculate sensor positions & define layout
    MWAlayout(cfg,[MWA '_Left'],configfolder);
  end
end

%% channels to use (or exclude if prefaced by '-') for each rat
% defaults to 'AD*' if empty
goodchs{1} = {'AD*','-AD16'};   % ,'-AD13' has 3.3s (vs 5.8) of clipping
bestchs(1).mPFC = {'AD05'};
bestchs(1).BLA(1) = {'AD11'};
ratT.finalch(1) = false;

goodchs{2} = {'AD*'}; % was ,'-AD04','-AD07','-AD08','-AD15'
% but NONE of these cause more than 152 ms of clipping within core trials
bestchs(2).mPFC = {'AD05'};
bestchs(2).BLA = {'AD14'};
ratT.finalch(2) = false;

goodchs{3} = {'AD*','-AD06','-AD08','-AD13','-AD16'}; % maybe ,'-AD07','-AD09'
% but these clip the same amount as others. 6 & 8 were disabled during recording
bestchs(3).mPFC = {'AD03'};
bestchs(3).BLA = {'AD14'};
ratT.finalch(3) = false;

goodchs{4} = {'AD*','-AD16'};   % others clip similar amounts (medium)
bestchs(4).mPFC = {'AD07'};
bestchs(4).BLA = {'AD10'};
ratT.finalch(4) = false;

goodchs{5} = {'AD*','-AD16'};   % others clip similar amounts (not much)
bestchs(5).mPFC = {'AD06'};
bestchs(5).BLA = {'AD13'};
ratT.finalch(5) = false;

goodchs{6} = {'AD*'};  % 12-14 clip >9s, 11-15 >7s, 9-10 >5s, 1-4&16 >3s
bestchs(6).mPFC = {'AD03'};
bestchs(6).BLA = {'AD14'};
ratT.finalch(6) = false;

goodchs{7} = {'AD*','-AD01','-AD02','-AD03','-AD04','-AD08',...
  '-AD09','-AD13','-AD15','-AD16'}; % no "notdeadchs" to replace this with
bestchs(7).mPFC = {'AD05'};
bestchs(7).BLA = {'AD14'};
ratT.finalch(7) = false;

goodchs{8} = {'AD*','-AD01','-AD02','-AD13','-AD15','-AD16'};
% these clip >17s, compared to <4s for the rest
bestchs(8).mPFC = {'AD06'};
bestchs(8).BLA = {'AD11'};
ratT.finalch(8) = false;

% above based on clipping (notdeadchs), below not

goodchs{9} = {'AD*','-AD01','-AD02','-AD03','-AD04','-AD05','-AD08',...  % all AD channels except...
  '-AD09','-AD10','-AD11','-AD12','-AD13','-AD14','-AD15','-AD16'};   % including these so test of correct # of channels will work
bestchs(9).mPFC = {'none'};
bestchs(9).BLA = {'AD07'};
ratT.finalch(9) = false;

goodchs{10} = {'AD*','-AD01','-AD02','-AD03',...  % all AD channels except...
  '-AD09','-AD10','-AD11','-AD13','-AD14','-AD15'};
bestchs(10).mPFC = {'AD07'};
bestchs(10).BLA = {'AD12'};
ratT.finalch(10) = false;

goodchs{11} = {'AD*','-AD07','-AD08',...  % all AD channels except...
  '-AD11','-AD13','-AD14','-AD16'};
bestchs(11).mPFC = {'AD06'};
bestchs(11).BLA = {'AD10'};
ratT.finalch(11) = false;

goodchs{12} = {'AD*','-AD01','-AD02','-AD04','-AD06','-AD07',...  % all AD channels except...
  '-AD09','-AD10','-AD11'};
bestchs(12).mPFC = {'AD05'};
bestchs(12).BLA = {'AD12'};
ratT.finalch(12) = false;

goodchs{13} = {'AD*','-AD01','-AD08',...  % all AD channels except...
  '-AD14','-AD15','-AD16'};
bestchs(13).mPFC = {'AD04'};
bestchs(13).BLA = {'AD11'};
ratT.finalch(13) = false;

%% filenames

%% need to add baseline files for all!

%% old batch
% Habituation & Acquisition (fear conditioning)
nexfile{1,1} = {[tserver 'PlexonData Backup' filesep '200' filesep ...
  '200_091003_0000-alignedLFPs.nex']; [tserver 'PlexonData Backup' ...
  filesep '200' filesep '200_091003_0001-aligned.nex']};
% Can't use PlexUtil or NeuroExplorer merged files because either FieldTrip
% crashes or the timestamps are off after the merge.
% FT_preproc_Fear_TEM.m can handle this cellstr.
nexfile{2,1} = [tserver 'PlexonData Backup' filesep '202' filesep ...
  '202_091005_0002-aligned.nex'];
nexfile{3,1} = [tserver 'PlexonData Backup' filesep '203' filesep ...
  '203_091204_0001-alignedLFPs.nex'];
nexfile{4,1} = [tserver 'PlexonData Backup' filesep '204' filesep ...
  '204_100313_0119-aligned.nex'];
nexfile{5,1} = [tserver 'PlexonData Backup' filesep '205' filesep ...
  '205_100311_0110-alignedLFPs.nex'];
nexfile{6,1} = [tserver 'PlexonData Backup' filesep '210' filesep ...
  '210_100611_0060-alignedLFPs.nex'];
nexfile{7,1} = [tserver 'PlexonData Backup' filesep '211' filesep ...
  '211_100514_0000-aligned.nex'];
nexfile{8,1} = [tserver 'PlexonData Backup' filesep '212' filesep ...
  '212_100604_0044-alignedLFPs.nex'];
nexfile{9,1} = {[tserver 'PlexonData Backup' filesep '338' filesep ...
  '338_150513_0000-aligned.nex']; [tserver 'PlexonData Backup' ...
  filesep '338' filesep '338_150513_0001-aligned.nex']};
nexfile{10,1} = {[tserver 'PlexonData Backup' filesep '339' filesep ...
  '339_150513_0002-aligned.nex']; [tserver 'PlexonData Backup' ...
  filesep '339' filesep '339_150513_0003-aligned.nex']};
nexfile{11,1} = [tserver 'PlexonData Backup' filesep '341' filesep ...
  '341_150624_0001-aligned.nex'];
nexfile{12,1} = [tserver 'PlexonData Backup' filesep '342' filesep ...
  '342_150624_0003-aligned.nex'];
nexfile{13,1} = [tserver 'PlexonData Backup' filesep '343' filesep ...
  '343_150624_0005-aligned.nex'];

% Recall (extinction 1)
nexfile{1,2} = [tserver 'PlexonData Backup' filesep '200' filesep ...
  '200_091006_0001-aligned.nex'];
nexfile{2,2} = [tserver 'PlexonData Backup' filesep '202' filesep ...
  '202_091008_0000-aligned.nex'];
nexfile{3,2} = [tserver 'PlexonData Backup' filesep '203' filesep ...
  '203_091207_0000-aligned.nex'];
nexfile{4,2} = [tserver 'PlexonData Backup' filesep '204' filesep ...
  '204_100316_0127-aligned.nex'];
nexfile{5,2} = [tserver 'PlexonData Backup' filesep '205' filesep ...
  '205_100314_0121-aligned.nex'];
nexfile{6,2} = [tserver 'PlexonData Backup' filesep '210' filesep ...
  '210_100614_0066-aligned.nex'];
nexfile{8,2} = [tserver 'PlexonData Backup' filesep '212' filesep ...
  '212_100607_0049-aligned.nex'];
nexfile{9,2} = [tserver 'PlexonData Backup' filesep '338' filesep ...
  '338_150516_0001-aligned.nex'];
nexfile{10,2} = [tserver 'PlexonData Backup' filesep '339' filesep ...
  '339_150516_0000-aligned.nex'];
nexfile{11,2} = [tserver 'PlexonData Backup' filesep '341' filesep ...
  '341_150627_0000-aligned.nex'];
nexfile{12,2} = [tserver 'PlexonData Backup' filesep '342' filesep ...
  '342_150627_0001-aligned.nex'];
nexfile{13,2} = [tserver 'PlexonData Backup' filesep '343' filesep ...
  '343_150627_0003-aligned.nex'];

% Extinction (extinction 2)
nexfile{1,3} = [tserver 'PlexonData Backup' filesep '200' filesep ...
  '200_091007_0000-aligned.nex'];
nexfile{2,3} = [tserver 'PlexonData Backup' filesep '202' filesep ...
  '202_091009_0000-aligned.nex'];
nexfile{3,3} = [tserver 'PlexonData Backup' filesep '203' filesep ...
  '203_091208_0000-aligned.nex'];
nexfile{4,3} = [tserver 'PlexonData Backup' filesep '204' filesep ...
  '204_100317_0131-aligned.nex'];
nexfile{5,3} = [tserver 'PlexonData Backup' filesep '205' filesep ...
  '205_100315_0124-aligned.nex'];
nexfile{6,3} = [tserver 'PlexonData Backup' filesep '210' filesep ...
  '210_100615_0068-aligned.nex'];
nexfile{8,3} = [tserver 'PlexonData Backup' filesep '212' filesep ...
  '212_100608_0053-aligned.nex'];
nexfile{9,3} = [tserver 'PlexonData Backup' filesep '338' filesep ...
  '338_150517_0000-aligned.nex'];
nexfile{10,3} = [tserver 'PlexonData Backup' filesep '339' filesep ...
  '339_150517_0002-aligned.nex'];
nexfile{11,3} = [tserver 'PlexonData Backup' filesep '341' filesep ...
  '341_150628_0000_VideoLost-aligned.nex'];
nexfile{13,3} = [tserver 'PlexonData Backup' filesep '343' filesep ...
  '343_150628_0000-aligned.nex'];

% Baseline
nexfile{1,4} = [tserver 'PlexonData Backup' filesep '200' filesep ...
  '200_091002_0000-aligned.nex'];
nexfile{2,4} = [tserver 'PlexonData Backup' filesep '202' filesep ...
  '202_091004_0001-aligned.nex'];
nexfile{3,4} = [tserver 'PlexonData Backup' filesep '203' filesep ...
  '203_091203_0000-aligned.nex'];
nexfile{4,4} = [tserver 'PlexonData Backup' filesep '204' filesep ...
  '204_100312_0116-aligned.nex'];
nexfile{5,4} = [tserver 'PlexonData Backup' filesep '205' filesep ...
  '205_100310_0103-aligned.nex'];
nexfile{6,4} = [tserver 'PlexonData Backup' filesep '210' filesep ...
  '210_100610_0058-aligned.nex'];
nexfile{7,4} = [tserver 'PlexonData Backup' filesep '211' filesep ...
  '211_100513_0000-aligned.nex'];
nexfile{8,4} = [tserver 'PlexonData Backup' filesep '212' filesep ...
  '212_100603_0037-alignedLFPs.nex'];
nexfile{9,4} = [tserver 'PlexonData Backup' filesep '338' filesep ...
  '338_150512_0002-aligned.nex'];
nexfile{10,4} = [tserver 'PlexonData Backup' filesep '339' filesep ...
  '339_150512_0000-aligned.nex'];
nexfile{11,4} = [tserver 'PlexonData Backup' filesep '341' filesep ...
  '341_150623_0000_baseline-aligned.nex'];
nexfile{12,4} = [tserver 'PlexonData Backup' filesep '342' filesep ...
  '342_150623_0001-aligned.nex'];
nexfile{13,4} = [tserver 'PlexonData Backup' filesep '343' filesep ...
  '343_150623_0002-aligned.nex'];

%% complete workflow (info_diff4fear version to be converted)
% 0)  align original .plx files, save as -aligned.nex
% 1)  FT_preproc_Diff4Fear_TEM - Load all data from -aligned.nex files into
%     FieldTrip format & merge into 1 dataset per rat, using new
%     trialfun_TEM.m and supporting a cell array of strings for multiple
%     filenames within one phase (to avoid merged NEX files, which are hard
%     to read correctly).
% 2)  FT_AutoArtReject_Diff4Fear_TEM - consider adding interpolation to
%     "repair" data lost to artifacts
% 3)  FT_ica_Diff4Fear_TEM !!!!!skipped - come back here & add top
%     components to channel list for subsequent analyses!!!!!
% 4)  FT_TFAbyChTrl_Diff4Fear_TEM.m - calculates spectrograms for each
%     channel & trial separately
% 5)  FT_NormTFA_Diff4Fear_TEM.m - normalizes & plots spectrograms
% 6)  FT_GrpDescNormTFA_Diff4Fear_TEM.m - calculates group statistics on
%     normalized spectrograms
% 7)  FT_timelessfreq_Diff4Fear_TEM.m - calculates multitaper spectrum &
%     coherence for specific chunks of time (e.g., during tones)
% 8)  statistical testing between phases or time points
% 9)  compare to behavior
% 10) cross-frequency
% 11) granger causality?
% 12) spikes??

%% complete workflow (old info_fear version)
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
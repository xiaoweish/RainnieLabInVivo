%% info needed for analyzing fear data, including all rats filenames
%#ok<*SNASGU> just provides background info for other analysis protocols

datafolder = 'S:\Teresa\Analyses\TempData\';

% put new figures in a folder named by date, in the format 'yyyy-mm-dd' 
figurefolder = ['C:\Users\tmadsen\Pictures\TempFigures\' ...
  datestr(now,29) '\']; 
if ~exist(figurefolder,'dir')
  mkdir(figurefolder)
end

% each row # here corresponds to cell row (1st dim) in other variables
ratnums = [338; 339; 341; 342; 343];
excluded = logical([0; 0; 0; 0; 0]);   % see notes for why
side = {'Left';'Right';'Right';'Left';'Right'};
chmPFC = cell(numel(ratnums),1);    % best channel to use for CFC
chBLA = cell(numel(ratnums),1);     % best channel to use for CFC
finalch = false([numel(ratnums),1]);
ratT = table(ratnums, excluded, side, chmPFC, chBLA, finalch);
clearvars ratnums excluded side chmPFC chBLA finalch

% each column # here corresponds to cell column (2nd dim) in other variables
phases = {'Conditioning', 'Recall', 'Extinction'};  % add 'Baseline',

abbr = {'FC', 'Ext1', 'Ext2'};  % add 'BL', % for behavioral data

blocks = {'Habituation', 'Fear Recall', 'Extinction Recall'; ...
    'Acquisition', 'Early Extinction', 'Late Extinction'}; 

% each row # here corresponds to the numerical code that will be saved in
% trl and data.trialinfo to identify which subtrials correspond to which
% interval types
intervals = {'Before'; 'During'; 'After'};

% each row # here corresponds to the numerical code that will represent
% which region's data is being used for phase or amplitude source data
regions = {'mPFC'; 'BLA'};

% mPFC if implanted on right, BLA if implanted on left
lftchs = {'AD01','AD02','AD03','AD04','AD05','AD06','AD07','AD08'};

% BLA if implanted on right, mPFC if implanted on left
rtchs = {'AD09','AD10','AD11','AD12','AD13','AD14','AD15','AD16'};

% initialize variables
goodchs = cell(size(ratT,1),1);  % cell array of strings can't be contained within one cell of a table
notes = cell(size(ratT,1),numel(phases));
toneTS = cell(size(ratT,1),numel(phases));
nexfile = cell(size(ratT,1),numel(phases));

% any extra comments about each rat/session
notes{1,1} = 'only has array in the BLA';
notes{3,3} = 'video recording of ext2 is lost';
notes{4,3} = 'lost headcap before extinction';

% channels to use for each rat, defaults to 'AD*' if empty
goodchs{1} = {'AD*','-AD01','-AD02','-AD03','-AD04','-AD05','-AD08',...  % all AD channels except...
  '-AD09','-AD10','-AD11','-AD12','-AD13','-AD14','-AD15','-AD16'};   % including these so test of correct # of channels will work
ratT.chmPFC(1) = {'none'};
ratT.chBLA(1) = {'AD07'};
ratT.finalch(1) = true;
goodchs{2} = {'AD*','-AD01','-AD02','-AD03',...  % all AD channels except...
  '-AD09','-AD10','-AD11','-AD13','-AD14','-AD15'};
ratT.chmPFC(2) = {'AD07'};
ratT.chBLA(2) = {'AD12'};
ratT.finalch(2) = true;
goodchs{3} = {'AD*','-AD07','-AD08',...  % all AD channels except...
  '-AD11','-AD13','-AD14','-AD16'};  
ratT.chmPFC(3) = {'AD06'};
ratT.chBLA(3) = {'AD10'};
ratT.finalch(3) = true;
goodchs{4} = {'AD*','-AD01','-AD02','-AD04','-AD06','-AD07',...  % all AD channels except...
  '-AD09','-AD10','-AD11'};
ratT.chmPFC(4) = {'AD05'};
ratT.chBLA(4) = {'AD12'};
ratT.finalch(4) = true;
goodchs{5} = {'AD*','-AD01','-AD08',...  % all AD channels except...
  '-AD14','-AD15','-AD16'};
ratT.chmPFC(5) = {'AD04'};
ratT.chBLA(5) = {'AD11'};
ratT.finalch(5) = true;

%% filenames and invalidated trials
% Habituation & Acquisition (fear conditioning)
nexfile{1,1} = 'S:\Teresa\PlexonData Backup\338\338_150513_0000-1mrg-aligned.nex';
nexfile{2,1} = 'S:\Teresa\PlexonData Backup\339\339_150513_0002-3mrg-aligned.nex';     
nexfile{3,1} = 'S:\Teresa\PlexonData Backup\341\341_150624_0001-2mrg-aligned.nex';
nexfile{4,1} = 'S:\Teresa\PlexonData Backup\342\342_150624_0003-4mrg-aligned.nex';
nexfile{5,1} = 'S:\Teresa\PlexonData Backup\343\343_150624_0005-6mrg-aligned.nex';

% Recall (extinction 1)
nexfile{1,2} = 'S:\Teresa\PlexonData Backup\338\338_150516_0001-aligned.nex';
nexfile{2,2} = 'S:\Teresa\PlexonData Backup\339\339_150516_0000-aligned.nex';
nexfile{3,2} = 'S:\Teresa\PlexonData Backup\341\341_150627_0000-aligned.nex';
nexfile{4,2} = 'S:\Teresa\PlexonData Backup\342\342_150627_0001-2mrg-aligned.nex';
nexfile{5,2} = 'S:\Teresa\PlexonData Backup\343\343_150627_0003-aligned.nex';

% Extinction (extinction 2)
nexfile{1,3} = 'S:\Teresa\PlexonData Backup\338\338_150517_0000-aligned.nex';
nexfile{2,3} = 'S:\Teresa\PlexonData Backup\339\339_150517_0002-aligned.nex';     
nexfile{3,3} = 'S:\Teresa\PlexonData Backup\341\341_150628_0000_VideoLost-aligned.nex';
nexfile{5,3} = 'S:\Teresa\PlexonData Backup\343\343_150628_0000-aligned.nex';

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
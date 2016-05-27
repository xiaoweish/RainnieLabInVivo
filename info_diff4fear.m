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

% mPFC if implanted on right, BLA/CA3 if implanted on left
lftchs = {'AD01','AD02','AD03','AD04','AD05','AD06','AD07','AD08',...
  'AD09','AD10','AD11','AD12','AD13','AD14','AD15','AD16'};

% BLA/CA3 if implanted on right, mPFC if implanted on left
rtchs = {'AD17','AD18','AD19','AD20','AD21','AD22','AD23','AD24',...
  'AD25','AD26','AD27','AD28','AD29','AD30','AD31','AD32'};

% initialize variables
goodchs = cell(size(ratT,1),1);  % cell array of strings can't be contained within one cell of a table
notes = cell(size(ratT,1),numel(phases));
toneTS = cell(size(ratT,1),numel(phases));
nexfile = cell(size(ratT,1),numel(phases));
bestchs = table({},{},{},{},'VariableNames',regions); % best channels to use for cross-regional measures

% any extra comments about each rat/session
notes{1,1} = '';

% channels to use for each rat, defaults to 'AD*' if empty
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
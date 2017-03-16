%% extract features from spectrograms & coherograms for statistical
% comparison, behavioral correlation, and/or tracking over time

CleanSlate  % provides a clean slate to start working with new data/scripts

% wb = waitbar(0,'Initializing...');   % will display progress through loop
% h = findall(wb,'Type','text');
% h(1).Interpreter = 'none';

info_origfear   % load all background info & final parameters

spectype      = 'mtmfft';   % w/ overlapping trials as moving windows
normtype.pow  = 'ZdB';      % pseudo-z-score of dB transformed spectrograms
normtype.coh  = 'Zraw';     % pseudo-z-score of coherograms (no transform)
redo          = false;      % to ignore & overwrite old files
plt           = true;       % to plot visualization of extracted features

errlog  = cell(size(ratT,1), sum(expected));   % MEs saved in rat-trl cells
% rattime = NaN(size(ratT,1), 1);   % will save computation time per rat
fields = fieldnames(normtype);

%% experiment with poster rat's best spectro/coherograms

r = 1;    % 200
p = 2;    % recall
tn = 1;   % 1st tone
s = 1;    % CS+
sf = 1;   % pow
chnames = 'label';  % for pow

inputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
  normtype.(fields{sf}) '_Norm_' spectype 'TFA' fields{sf} '_' ...
  num2str(ratT.ratnums(r)) phases{p} '_' stimuli{s} num2str(tn) '.mat'];

load(inputfile)

goodchs{r} = freq.label;

%% experiment w/ ridge extraction to identify delta frequency & strength

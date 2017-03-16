%% extract features from spectrograms & coherograms for statistical
% comparison, behavioral correlation, and/or tracking over time

CleanSlate  % provides a clean slate to start working with new data/scripts

% wb = waitbar(0,'Initializing...');   % will display progress through loop
% h = findall(wb,'Type','text');
% h(1).Interpreter = 'none';

info_origfear   % load all background info & final parameters

zthresh       = 15;         % analyze data cleaned using this artifact threshold
cthresh       = 3;          % and this clipping threshold
spectype      = 'mtmfft';   % w/ overlapping trials as moving windows
normtype.pow  = 'ZdB';      % pseudo-z-score of dB transformed spectrograms
normtype.coh  = 'Zraw';     % pseudo-z-score of coherograms (no transform)
redo          = false;      % to ignore & overwrite old files
plt           = true;       % to plot visualization of extracted features

errlog  = cell(size(ratT,1), sum(expected));   % MEs saved in rat-trl cells
% rattime = NaN(size(ratT,1), 1);   % will save computation time per rat
fields = fieldnames(normtype);

%% experiment with poster rat's best data

r = 1;    % 200
p = 2;    % recall
tn = 1;   % 1st tone
s = 1;    % CS+
sf = 1;   % pow
chnames = 'label';  % for pow
tr = sum([tn expected(1:p-1)]);     % trl # over whole expt. for data
winlen = 2^nextpow2(8*fsample);     % 8s windows
tlim = [-30-winlen/fsample 2*nperseg*winlen/fsample];

datainputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
    'AllClean_z' num2str(zthresh) '_clip' num2str(cthresh) ...
    '_LFPTrialData_' num2str(ratT.ratnums(r)) '.mat'];

load(datainputfile)

ch = ismember(data.label,ratT.mPFC{r});
td = data.time{tr};
tndx = td >= tlim(1) & td <= tlim(2);
dat = data.trial{tr}(ch,tndx);
td = td(tndx);

clearvars data

%% experiment with "synchrosqueezed" Fourier transform for noise reduction

[sst,f] = fsst(dat,fsample,winlen);

tfmsc = sst.*repmat(f,1,size(sst,2));  % scale by 1/f
mx = max(abs(tfmsc(:)))*ones(size(td));
nr = 10;
% nfb = find(foi >= 6,1,'first') - find(foi <= 4,1,'last');
nfb = find(f == max(fridge(:,1)));
fridge = tfridge(tfmsc,f,1,'NumRidges',nr,'NumFrequencyBins',nfb);
imagesc(td,f,tfmsc);
colormap(jet); colorbar; axis xy; ylim([min(f) max(fridge(:))]);
hold all; 
for n = 1:nr
  plot(td,fridge(:,n));
end

%% or spectro/coherograms

freqinputfile = [datafolder num2str(ratT.ratnums(r)) filesep stimuli{s} ...
  num2str(tn) 'of' phases{p} '_' num2str(ratT.ratnums(r)) spectype 'TFA' ...
  fields{sf} '.mat'];

load(freqinputfile)

goodchs{r} = freq.label;
ch = ismember(freq.label,ratT.mPFC{r});
tfm = squeeze(freq.([fields{sf} 'spctrm'])(ch,:,:));
foi = freq.freq;
toi = freq.time;

clearvars freq

%% experiment w/ ridge extraction to identify delta frequency & strength
% have to start with unnormalized (& untransformed) spectrogram

tfmsc = tfm.*repmat(foi',1,size(tfm,2));  % scale by 1/f
mx = max(abs(tfmsc(:)))*ones(size(toi));
nr = 10;
% nfb = find(foi >= 6,1,'first') - find(foi <= 4,1,'last');
nfb = find(foi == max(fridge(:,1)));
fridge = tfridge(tfmsc,foi,1,'NumRidges',nr,'NumFrequencyBins',nfb);
imagesc(toi,foi,tfmsc);
colormap(jet); colorbar; axis xy; ylim([min(foi) max(fridge(:))]);
hold all; 
for n = 1:nr
  plot(toi,fridge(:,n));
end


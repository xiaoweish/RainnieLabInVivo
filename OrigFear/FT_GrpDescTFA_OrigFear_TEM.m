%% Accumulates all rats' freq into one structure, calculates descriptive
% statistics & averages for plotting

CleanSlate  % provides a clean slate to start working with new data/scripts

wb = waitbar(0,'Initializing...');   % will display progress through loop
h = findall(wb,'Type','text');
h(1).Interpreter = 'none';

info_origfear   % load all background info & final parameters

spectype      = 'mtmfft';   % w/ overlapping trials as moving windows
winlen        = '2s';       % movwin length as string, if applicable, '' if not

normtype = [];
normtype.pow  = 'ZdB';      % pseudo-z-score of dB transformed spectrograms
normtype.coh  = 'Zraw';     % pseudo-z-score of coherograms (no transform)

redoavg       = false;      % to ignore & overwrite old group average files
redoplt       = false;      % to ignore & overwrite old spectrogram plots
skiprats      = [];         % already processed or running on another computer

errlog  = cell(size(ratT,1), sum(expected));   % MEs saved in rat-trl cells
rattime = NaN(size(ratT,1), 1);   % will save computation time per rat

%% preallocate variable to store max & min of each spectrogram for use as clims

clims = [];
clims.pow = NaN(numel(regions), numel(blknames)-1, 2);  % min & max for each region & block (except baseline)
clims.coh = NaN(numel(regions), numel(blknames)-1, 2);  % min & max for each region & block (except baseline)

%% loop through powspctrm & cohspctrm

fields = fieldnames(normtype);

for sf = 1:numel(fields)  % spectral field
  if strcmp(fields{sf},'coh')
    chnames = 'labelcmb';
  else
    chnames = 'label';
  end
  
  %% loop through blocks of 3-4 tones, averaging across rats
  
  for b = 1:numel(blknames)-1
    cfggrp = [];  % clear group config before starting on individual rats
    
    cfggrp.inputfile = cell(1,size(ratT,1));
    
    cfggrp.outputfile = [datafolder 'GrpAve_' normtype.(fields{sf}) '_Norm_' ...
      spectype winlen 'TFA' fields{sf} '_' blknames{b} '.mat'];
    
    outputfig = [figurefolder 'GrpAve_' normtype.(fields{sf}) '_Norm_' ...
      spectype winlen 'TFA' fields{sf} '_' blknames{b}];  % .png
    
    %% stop here to avoid continue
    
    if existfile_TEM([outputfig '.png'])
      warning(['figure already printed: ' outputfig]);
      if ~redoplt
        continue % to next block
      end
    end
    
    if existfile_TEM(cfggrp.outputfile)
      warning(['grpavg output file already computed: ' cfggrp.outputfile])
      if ~redoavg
        continue % to next block
      end
    end
    
    %% ...and finally through rats
    
    for r = find(~ratT.excluded)'
      %% check for file with only 2, renamed channels for input to groupavg
      
      cfggrp.inputfile{r} = [datafolder num2str(ratT.ratnums(r)) filesep ...
        normtype.(fields{sf}) '_Norm_' spectype winlen 'TFA' fields{sf} ...
        '_' num2str(ratT.ratnums(r)) blknames{b} '_2ch.mat']; 
      
      %% stop here to avoid continue
      
      if existfile_TEM(cfggrp.inputfile{r})
        warning(['outputfile already exists: ' cfggrp.inputfile{r}]);
        if ~redoavg
          continue  % to next rat
        end
      end
      
      %% load block, reduce to the 2 region-representative channels
      
      disp(['Loading freq for rat ' num2str(ratT.ratnums(r)) ' ' blknames{b}])
      load([datafolder num2str(ratT.ratnums(r)) filesep ...
        normtype.(fields{sf}) '_Norm_' spectype winlen 'TFA' fields{sf} ...
        '_' num2str(ratT.ratnums(r)) blknames{b} '.mat'])
      
      cfgr = [];
      cfgr.channel = [ratT.mPFC{r} ratT.BLA{r}];
      
      freq = ft_selectdata(cfgr,freq);
      
      %% rename each channel to the region it represents
      
      for rrc = 1:numel(regions)
        freq.label{ismember(freq.label, bestchs(r).(regions{rrc}))} = ...
          regions{rrc};
      end
      
      %% save merged rat freq file
      
      save(outputfile,'freq');
      cfggrp.inputfile{r} = outputfile;
      
      %% plot individual rat's 4-region spectrograms
      
      outputfig = [figurefolder normtype 'NormBlock' ...
        num2str(b) stimuli{s} 'of' phases{p} '_' ...
        num2str(ratT.ratnums(r)) '_4chSpectrograms'];
      
      if existfile_TEM(outputfig,'file')
        warning(['figure already printed: ' outputfig]);
        if ~redoplt
          continue % to next rat
        end
      end
      
      %% plot each rat's 4-channel spectrograms (1 subplot per region)
      
      fig = gcf; clf; fig.WindowStyle = 'docked';
      
      for rrc = 1:numel(regions)
        subplot(2,2,rrc)
        imagesc(freq.time, 1:numel(freq.freq), squeeze(freq.(cfgr.parameter)(rrc,:,:)));
        
        axis xy; colorbar; colormap(jet);
        
        P = unique(nextpow2(freq.freq));
        fticks = (2.^P(1:end-1))';   % for labeling log scale frequency axes
        base = mean(freq.freq(2:end) ./ freq.freq(1:end-1));  % ratio between foi
        fticklocs = (log(fticks) ./ log(base)) + 1; 	% convert to freq.freq indices
        
        ax = gca;
        ax.XTick = -30:10:60;
        ax.YTick = fticklocs;
        ax.YTickLabel = {num2str(fticks)};
        ax.CLim = [-2 2]; % [-max(clims(:),[],'omitnant') max(clims(:),[],'omitnant')];
        xlabel('Time from Tone Onset (s)')
        ylabel('Frequency (Hz)')
        title(regions{rrc})
      end
      
      %% save figure
      
      print(fig, outputfig, '-dpng', '-r300');
      
    end
    %% use meanfreqomitnan to average all rats into 1 freq file
    
    goodfiles = logical(cellfun(@existfile_TEM, cfggrp.inputfile, ...
      repelem({'file'}, size(cfggrp.inputfile,2))));
    
    if ~any(goodfiles)
      error('There are no good files for this block of tones/stimuli.')
      %         continue
    end
    
    if sum(goodfiles) < sum(~ratT.excluded)
      error('Some rats are missing data.')
    end
    
    cfggrp.inputfile = cfggrp.inputfile(goodfiles);
    % cfggrp.keepindividual = 'yes';  % needed to get variance in next section
    % freq = ft_freqgrandaverage(cfggrp);
    freq = meanfreqomitnan(cfggrp);
    
    %       %% use ft_freqdescriptives to get variance & average across all rats
    %
    %       cfggrp = [];
    %
    %       cfggrp.variance     = 'yes';
    %       cfggrp.jackknife    = 'yes';
    %       cfggrp.keeptrials   = 'no';
    %
    %       freq = ft_freqdescriptives(cfggrp, freq);
    
    %% save max & min for later clims
    
    clims(p,s,b,1) = min(min(freq.powspctrm(:,:),[],'omitnan'),[],'omitnan');
    clims(p,s,b,2) = min(max(freq.powspctrm(:,:),[],'omitnan'),[],'omitnan');
    
  end
end

%% plot all group averaged spectrograms, looping through phases

if ~exist('cfgr','var')
  cfgr.parameter = 'powspctrm';
end

for p = [1 3 4]
  %% ...and both stimulus types
  
  for s = 1:numel(stimuli)
    %% ...and 3 blocks of 3 tones each
    
    for b = 1:3
      cfggrp = [];
      
      groupoutput = [datafolder 'GrpAve_' normtype ...
        'NormBlock' num2str(b) stimuli{s} 'of' phases{p} '.mat'];
      
      outputfig = [figurefolder 'GrpAve_' normtype 'NormBlock' ...
        num2str(b) stimuli{s} 'of' phases{p} '_Spectrograms'];
      
      if existfile_TEM(outputfig,'file')
        warning(['figure already printed: ' outputfig]);
        if ~redoplt
          continue % to next block
        end
      end
      
      if ~existfile_TEM(groupoutput,'file')
        error(['group averaged output file not found: ' groupoutput])
        %         continue % to next block
      end
      
      load(groupoutput)
      
      %% load & plot group average spectrograms (1 subplot per region)
      
      fig = figure; clf; fig.WindowStyle = 'docked';
      
      for rrc = 1:numel(regions)
        subplot(2,2,rrc)
        imagesc(freq.time, 1:numel(freq.freq), squeeze(freq.(cfgr.parameter)(rrc,:,:)));
        
        axis xy; colorbar; colormap(jet);
        
        P = unique(nextpow2(freq.freq));
        fticks = (2.^P(1:end-1))';   % for labeling log scale frequency axes
        base = mean(freq.freq(2:end) ./ freq.freq(1:end-1));  % ratio between foi
        fticklocs = (log(fticks) ./ log(base)) + 1; 	% convert to freq.freq indices
        
        ax = gca;
        ax.XTick = -30:10:60;
        ax.YTick = fticklocs;
        ax.YTickLabel = {num2str(fticks)};
        ax.CLim = [-1 1]; % [-max(clims(:),[],'omitnant') max(clims(:),[],'omitnant')];
        xlabel('Time from Tone Onset (s)')
        ylabel('Frequency (Hz)')
        title(regions{rrc})
      end
      
      %% save figure
      
      print(fig, outputfig, '-dpng', '-r300');
    end
  end
end

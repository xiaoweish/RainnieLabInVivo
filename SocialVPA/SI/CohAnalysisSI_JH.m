size(data.trial{1,23}(2,:))
size(data.trial{1,23}(12,:))


t = 0:0.001:2;
x = cos(2*pi*10*t).*(t>=0.5 & t<1.1)+ ...
  cos(2*pi*50*t).*(t>= 0.2 & t< 1.4)+0.25*randn(size(t));
y = sin(2*pi*10*t).*(t>=0.6 & t<1.2)+...
  sin(2*pi*50*t).*(t>= 0.4 & t<1.6)+ 0.35*randn(size(t));
[wcoh,~,f,coi] = wcoherence(data.trial{1,23}(2,:),data.trial{1,23}(12,:),1000);

f = seconds(f);
coi = seconds(coi);
h = pcolor(0:0.001:48.761,log2(f),wcoh);
h.EdgeColor = 'none';
ax = gca;
ytick=round(pow2(ax.YTick),3);
ax.YTickLabel=ytick;
ax.XLabel.String='Time';
ax.YLabel.String='Frequency';
ax.Title.String = 'Wavelet Coherence';
hcol = colorbar;
hcol.Label.String = 'Magnitude-Squared Coherence';


%% Calculate baseline spectrograms and coherograms for each rat

close all; clearvars; clc;  % clean slate

set(0,'DefaultFigureWindowStyle','docked')

ft_defaults                 % set FieldTrip defaults
info_VPA_SI                 % load all background info (filenames, etc)

sampFreq = 1000;            % Sampling frequency
foi       = 2.^(0:0.2:7.2);   % freqs from 1-103 Hz progressing up by 5% each
tapsmofrq = foi/10;         % smooth each band by +/- 5%

for f = find(tapsmofrq < 0.5)  % don't care about narrower bands than this
  tapsmofrq(f) = 0.5;          % keeps time windows under 8 seconds
end

t_ftimwin = 2./tapsmofrq;   % for 3 tapers (K=3), T=2/W

% for smoothed visualization & less memory use
tshift = min(t_ftimwin)/2;
toi = 0:min(t_ftimwin)/2:910;    % time windows overlap by at least 50%

plt       = true;           % whether or not to plot spec/coherograms

%% use try-catch when running unsupervised batches
for r = 1:size(ratT,1)
  cohSum = zeros(numel(sessions), numel(phases), numel(foi), numel(toi));
  inputfile = [datafolder filesep 'LFPTrialData_' ...
    int2str(ratT.ratnums(r)) 'Merged.mat'];
  channel = zeros(2,1);
  channel(1) = str2double(ratT.chNAc{r}(3:4));
  channel(2) = str2double(ratT.chBLA{r}(3:4));
  
  if exist(inputfile,'file')
    %% load data
    
    load(inputfile);
    
  end
  for s = 1:size(sessions,2)
    for p = 1:3 %numel of phases per day
      outputfile = [datafolder filesep 'wavelet_Coh_' ...
        int2str(ratT.ratnums(r)) 'D' int2str(s) '_P' int2str(p) '.mat'];
      
      t = find(data.trialinfo(:,2) == s)';
      tp = find(data.trialinfo(:,1) == p)';
      
      try
        TrloI = ismember(t,tp);
        trials = t(TrloI);
        
        
        if isempty(trials)
          warning(['No trials found for ' ...
            num2str(ratT.ratnums(r)) '''s Day' int2str(s) '_P' int2str(p)]);
        else
          disp(['Calculating spectra & coherence for Rat # ' ...
            int2str(ratT.ratnums(r)) 'Day' int2str(s) '_P' int2str(p)]);
         
            nn = 1;
            mm = 0;
            while data.time{1,trials(nn)}(1)<0
              nn = nn+1;
            end
            while data.time{1,trials(end)-mm}(end) > 910
              mm = mm+1;
            end
            nn = nn -1;
            mm = mm -1;
          for tt = nn:numel(trials)-mm
            [cohTemp,~,f1,coi] = wcoherence(data.trial{1,118}...
              (channel(1),:),data.trial{1,118}(channel(2),:),sampFreq,...
              'VoicesPerOctave',30);

            
          end
        end
      catch ME1
        
        warning(['Error while processing Rat # ' ...
          int2str(ratT.ratnums(r)) ', ' 'Day' int2str(s) '_P' int2str(p) ...
          '! Continuing with next in line.']);
      end
      
     
    end
  end
end

h = pcolor(data.time{1,tt},f1,cohTemp);
h.EdgeColor = 'none';
ax = gca;
ytick=round(pow2(ax.YTick),3);
ax.YTickLabel=ytick;
ax.XLabel.String='Time';
ax.YLabel.String='Frequency';
ax.Title.String = 'Wavelet Coherence';
hcol = colorbar;
hcol.Label.String = 'Magnitude-Squared Coherence';
colormap jet

imagesc(cohTemp,'YData', f1, 'XData', data.time{1,118})

hold on;
line(1:numel(data.time{1,tt}),coi);
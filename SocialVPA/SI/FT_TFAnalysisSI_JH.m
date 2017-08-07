%% Calculate baseline spectrograms and coherograms for each rat

close all; clearvars; clc;  % clean slate

ft_defaults                 % set FieldTrip defaults
info_VPA_SI                 % load all background info (filenames, etc)

foi       = 1.08.^(-1:65);   % freqs from 1-103 Hz progressing up by 5% each
tapsmofrq = foi/5;         % smooth each band by +/- 5%

for f = find(tapsmofrq < 0.5)  % don't care about narrower bands than this
    tapsmofrq(f) = 0.5;          % keeps time windows under 8 seconds
end

t_ftimwin = 2./tapsmofrq;   % for 3 tapers (K=3), T=2/W

% for smoothed visualization & less memory use
tshift = min(t_ftimwin)/2;
toi = 0:min(t_ftimwin)/2:910;    % time windows overlap by at least 50%

plt       = false;           % whether or not to plot spec/coherograms

%% use try-catch when running unsupervised batches
% for r = 1:size(ratT,1)
for r = 1:6
    for s = 1:size(sessions,2)
        for p = 1:3 %numel of phases per day
            outputfile = [datafolder filesep 'mtmconvol_SpecCoherograms_' ...
                int2str(ratT.ratnums(r)) 'D' int2str(s) '_P' int2str(p) '.mat'];
            %% gather baseline data
            % Clean LFP data, broken into arbitrary "trials" to remove
            % chunks of time containing artifacts (NaNs, low freq, theta
            % freq, and large), and filtered to remove high frequency
            % chewing artifacts
            inputfile = [datafolder filesep 'LFPTrialData_' ...
                int2str(ratT.ratnums(r)) 'Merged.mat'];
            
            if exist(inputfile,'file')
                %% load data
                
                load(inputfile);
                
                
                %% calculate baseline spectra & coherence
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
                        
                        channel = cell(2,1);
                        channel{1} = ratT.chNAc{r};
                        channel{2} = ratT.chBLA{r};
                        
                        cfg             = [];
                        
                        
                        cfg.method      = 'mtmconvol';
                        cfg.output      = 'powandcsd';
                        cfg.keeptrials  = 'yes';
                        cfg.trials      = trials;
                        cfg.channel     = channel;
                        cfg.foi         = foi;
                        cfg.tapsmofrq   = tapsmofrq;
                        cfg.t_ftimwin   = t_ftimwin;
                        cfg.toi         = toi;
                        cfg.pad = 'nextpow2'; % ??assumes longest trial is 500s??
                        cfg.outputfile  = outputfile;
                        
                        freq = ft_freqanalysis(cfg,data);
                    end
                catch ME1
                    
                    warning(['Error while processing Rat # ' ...
                        int2str(ratT.ratnums(r)) ', ' 'Day' int2str(s) '_P' int2str(p) ...
                        '! Continuing with next in line.']);
                end
                
                
                %% plot, if desired
                
                if plt
                    %% calculate coherence
                    
                    for i = 1:size(freq.crsspctrm,1) %#ok<UNRCH> set in first cell
%                         % find 1st ch index
%                         indx1 = strcmp(freq.labelcmb(i,1),freq.label);
%                         
%                         % find 2nd ch index
%                         indx2 = strcmp(freq.labelcmb(i,2),freq.label);
                        
                        freq.coherence(i,:,:) = abs(freq.crsspctrm(i,1,:,:)./ ...
                            sqrt(freq.powspctrm(i,1,:,:).* ...
                            freq.powspctrm(i,2,:,:)));
                    end
                    
                    [ntrl,nch, nf, nt] = size(freq.powspctrm);
                    ncmb = size(freq.powspctrm,2);
                    
                    %% average max(t_ftimwin) chunks & convert to dB for easier visualization
                    
                    newpowspctrm = nan(ntrl,nch, nf, numel(toi));

                    for i = 1:ntrl
                        for ch = 1:nch
                            for f = 1:nf
                                for t = 1:numel(toi)
                                    
                                    newpowspctrm(i,ch, f, t) = 10*log10(freq.powspctrm(...
                                        i,ch, f, t));
                                    
                                end
                            end
                        end
                    end
                    %% smooth coherence
                    freq.coherencesmoothed = squeeze(mean(freq.coherence,'omitnan'));
                    freq.coherencesmoothed = movmean(freq.coherencesmoothed,99,2);
%                     imagesc(freq.coherencesmoothed);
%                     axis xy
                       
                    freqDS = freq;
                    freqDS.dimord = 'chancmb_freq_time';
                    freqDS.time = freqDS.time(:,1:99:end);
                    freqDS.coherence = freq.coherencesmoothed(:,1:99:end);       
                    freqDS.cohspctrm = shiftdim(freqDS.coherence,-1);
%                     cfg.parameter       = 'coherence';
                    cfg.zlim            = 'zeromax';
                    cfg.parameter = 'cohspctrm';
                    cfg.tticks = 0:100:1000;

                    plotFTmatrix_TEM(cfg, freqDS)
                    
                    %% put back into freq structure
                    
                    freq.time = toi;
                    freq.powspctrm = newpowspctrm;
                    
                    %% display raw spectrograms & coherograms
                    
                    for target = 1:3
                        cfg                 = [];
                        
                        if target == 1
                            cfg.parameter       = 'powspctrm';
                            cfg.channel         = ratT.chNAc{r};
                        elseif target == 2
                            cfg.parameter       = 'powspctrm';
                            cfg.channel         = ratT.chBLA{r};
                        else
                            cfg.parameter       = 'coherence';
                            cfg.zlim            = 'zeromax';
%                             cfg.channel         = ratT.chNAc{r};
%                             cfg.refchannel      = ratT.chBLA{r};
                        end
                        
                        if ~strcmp('none',cfg.channel) && ...
                                (~isfield(cfg,'refchannel') || ~strcmp('none',cfg.refchannel))
                            figure(target);  clf;
%                             ft_singleplotTFR(cfg, freq);
                            ft_singleplotTFR(cfg, freqDS);
                            colormap(jet);
                            xlabel('Time (seconds)');
                            ylabel('Frequency (Hz)');
                            
                            if target < 3
                                title(['Rat ' int2str(ratT.ratnums(r)) 'D' int2str(s) ...
                                    '_P' int2str(p) ' ' regions{target} ' Power']);
                                print([figurefolder int2str(ratT.ratnums(r)) ...
                                    'BaselineSpectrogram_D' int2str(s) ...
                                    '_P' int2str(p) '_' regions{target}],'-dpng');
                            else
                                title(['Rat ' int2str(ratT.ratnums(r)) ...
                                    'D' int2str(s) '_P' int2str(p) ' ' ...
                                    ' Coherence']);
                                print([figurefolder int2str(ratT.ratnums(r)) ...
                                    'D' int2str(s) '_P' int2str(p) ...
                                    '_Coherogram'],'-dpng');
                            end
                        end
                    end
                end
            end
            
            %% clear variables
            
            clearvars data cfg freq;
            
            %   catch ME
            %     warning(['Error (' ME.message ') while processing Rat # ' ...
            %       int2str(ratT.ratnums(r)) ', ' phases{p} ...
            %       '! Continuing with next in line.']);
            %   end
        end
    end
end

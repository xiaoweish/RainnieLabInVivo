% %% Calculate baseline spectrograms and coherograms for each rat
% 
% info_diff4fear            % load all background info (filenames, etc)
% 
% foi = [];
% for pow = 0:6   % linearly spaced frequencies between powers of 2
%     foi = unique([foi linspace(2^pow,2^(pow+1),pow+3)]);
% end
% 
% tapsmofrq = diff(foi);          % smooth each band by distance to next
% foi = foi(1:numel(tapsmofrq));  % omit extra frequency
% t_ftimwin = 2./tapsmofrq;       % for 3 tapers (K=3), T=2/W
% toi = -60:min(t_ftimwin)/2:0;  % time windows overlap by at least 50%
% 
% plt       = true;           % whether or not to plot spec/coherograms
% allchs = sort([lftchs(:); rtchs(:)]);
% 
% %% full loop
% for r = 1:size(ratT,1)
%     %% load data
%     inputfile = [datafolder num2str(ratT.ratnums(r)) filesep ...
%         'AllCleanLFPTrialData_' num2str(ratT.ratnums(r)) 'Merged.mat'];
%     load(inputfile);
%     parfor ch = 1:numel(allchs)
%         outputfile = [datafolder num2str(ratT.ratnums(r)) filesep 'SpecCoherograms_' ...
%             num2str(ratT.ratnums(r)) allchs{ch} 'Baseline.mat'];
%         
%         if exist(outputfile,'file')
%             disp(['Baseline data for Rat # ' num2str(ratT.ratnums(r)) ...
%                 allchs{ch} ' already analyzed! Skipping.']);
%             continue
%         end
%         
%         %% gather baseline data
%         % Tone-triggered trials with artifacts removed individually from each
%         % channel by replacing with NaNs
%         
%         
%         %% check for input data
%         
%         if ~exist(inputfile,'file')
%             warning(['Skipping rat #' num2str(ratT.ratnums(r)) ' because ' inputfile ...
%                 ' was not found. Run FT_AutoArtReject_Diff4Fear_TEM.m first.'])
%             continue
%         end

        %% calculate baseline spectra & coherence
        
        disp(['Calculating baseline spectra & coherence for Rat # ' ...
            num2str(ratT.ratnums(r))]);
        
        cfg             = [];
        
        cfg.method      = 'mtmconvol';
        cfg.output      = 'pow';
        cfg.keeptrials  = 'no';
        cfg.trials      = 1;
        cfg.channel     = allchs{ch};
        cfg.foi         = foi;
        cfg.tapsmofrq   = tapsmofrq;
        cfg.t_ftimwin   = t_ftimwin;
        
        % time windows overlap by at least 50%
        cfg.toi         = toi;
        
        cfg.pad         = 'nextpow2';
        cfg.outputfile  = outputfile;
        
        freq = ft_freqanalysis(cfg,data);
        
        if ~any(any(any(~isnan(freq.powspctrm))))
            error('Only NaNs output from freqanalysis');
        end
%         %% plot, if desired
%         
%         if plt
%             %             %% calculate coherence
%             %
%             %             for i = 1:size(freq.labelcmb,1) %#ok<UNRCH> set in first cell
%             %                 % find 1st ch index
%             %                 indx1 = strcmp(freq.labelcmb(i,1),freq.label);
%             %
%             %                 % find 2nd ch index
%             %                 indx2 = strcmp(freq.labelcmb(i,2),freq.label);
%             %
%             %                 freq.coherence(i,:,:) = abs(freq.crsspctrm(i,:,:)./ ...
%             %                     sqrt(freq.powspctrm(indx1,:,:).* ...
%             %                     freq.powspctrm(indx2,:,:)));
%             %             end
%             
%             %% average max(t_ftimwin) chunks & convert to dB for easier visualization
%             [nch, nf, nt] = size(freq.powspctrm);
%             newpowspctrm = nan(nch, nf, numel(newtime));
%             
%             
%             for c = 1:nch
%                 for f = 1:nf
%                     for t = 1:numel(newtime)
%                         newpowspctrm(c, f, t) = 10*log10(mean(freq.powspctrm(...
%                             c, f, abs(freq.time - newtime(t)) < tshift), ...
%                             'omitnan'));
%                     end
%                 end
%             end
%             %% put back into freq structure
%             
%             freq.time = newtime;
%             freq.powspctrm = newpowspctrm;
%             
%             
%             %% display raw spectrograms & coherograms
%             
%             cfg                 = [];
%             
%             cfg.parameter       = 'powspctrm';
%             cfg.channel         = allchs{ch};
%             figure(target);  clf;
%             ft_singleplotTFR(cfg, freq);
%             colormap(jet);
%             xlabel('Time (seconds)');
%             ylabel('Frequency (Hz)');
%             
%             title(['Rat ' int2str(ratT.ratnums(r)) ' Baseline ' ...
%                 allchs{ch} ' Power']);
%             print([figurefolder int2str(ratT.ratnums(r)) allchs{ch}  ...
%                 '_BaselineSpectrogram' ,'-dpng']);
%             
%         end
%     end
%     
%     %% clear variables
%     
%     clearvars data cfg freq;
%     
%     %       %% display raw spectrograms
%     %
%     %       cfg             = [];
%     %
%     %       cfg.parameter   = 'powspctrm';
%     %       cfg.layout      = [configfolder 'layout_' MWA '_' ratT.side{r} '.mat'];
%     %
%     %       figure;
%     %       ft_multiplotTFR(cfg, freq);
%     %       colormap(jet);
%     %       xlabel('Time from 1st Tone Onset (seconds)');
%     %       ylabel('Frequency (Hz)');
%     %
%     %       title(['Rat ' num2str(ratT.ratnums(r)) ' Baseline Power']);
%     %       print([figurefolder num2str(ratT.ratnums(r)) ...
%     %           'BaselineSpectrograms'],'-dpng');
%     %
%     %       %% display raw coherograms
%     %
%     %       cfg.parameter   = 'coherence';
%     %
%     %       figure;
%     %       ft_multiplotTFR(cfg, freq);
%     %       colormap(jet);
%     %       xlabel('Time from 1st Tone Onset (seconds)');
%     %       ylabel('Frequency (Hz)');
%     %
%     %       title(['Rat ' num2str(ratT.ratnums(r)) ' Baseline Coherence']);
%     %       print([figurefolder num2str(ratT.ratnums(r)) ...
%     %           'BaselineCoherograms'],'-dpng');
% end
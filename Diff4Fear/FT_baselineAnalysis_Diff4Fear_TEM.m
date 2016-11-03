%% Calculate baseline spectrograms and coherograms for each rat
% Jeffrey's version

info_diff4fear            % load all background info (filenames, etc)

toi = -90:min(t_ftimwin)/2:0;  % 90-0 before first tone. Time windows overlap by at least 50%

plt       = false;           % whether or not to plot spec/coherograms
allchs = sort([lftchs(:); rtchs(:)]);

%% full loop
for r = 1:size(ratT,1)
    parfor ch = 1:numel(allchs)
        %% load data
        inputfile = [datafolder num2str(ratT.ratnums(r)) filesep 'Clean' ...
            allchs{ch} 'SubTrialData_' num2str(ratT.ratnums(r)) 'Merged.mat'];
        
        disp(['Loading single channel data for rat #' num2str(ratT.ratnums(r)) allchs{ch}])
        S = load(inputfile,'data');
        data1ch = S.data;
        S = [];
        
        outputfile = [datafolder num2str(ratT.ratnums(r)) filesep 'SpecCoherograms_' ...
            num2str(ratT.ratnums(r)) allchs{ch} 'Baseline.mat'];
        
        if exist(outputfile,'file')
            disp(['Baseline data for Rat # ' num2str(ratT.ratnums(r)) ...
                allchs{ch} ' already analyzed! Skipping.']);
            continue
        end
        
        %% gather baseline data
        % Tone-triggered trials with artifacts removed individually from each
        % channel by replacing with NaNs
        
        
        %% check for input data
        
        if ~exist(inputfile,'file')
            warning(['Skipping rat #' num2str(ratT.ratnums(r)) ' because ' inputfile ...
                ' was not found. Run FT_AutoArtReject_Diff4Fear_TEM.m first.'])
            continue
        end
        
        %% Defind trial
        
        trlinfo = unique(data1ch.trialinfo,'rows','stable');
        trlinfo = trlinfo(~ismember(trlinfo,[0 0 2],'rows'),:);   % remove context
        trial = find(ismember(data1ch.trialinfo,trlinfo(1,:),'rows')); %first trial only
        %% calculate baseline spectra & coherence
        
        disp(['Calculating baseline spectra & coherence for Rat # ' ...
            num2str(ratT.ratnums(r))]);
        
        cfg             = [];
        
        cfg.method      = 'mtmconvol';
        cfg.output      = 'pow';
        cfg.keeptrials  = 'no';
        cfg.trials      = trial;
        cfg.channel     = allchs{ch};
        cfg.foi         = foi;
        cfg.tapsmofrq   = tapsmofrq;
        cfg.t_ftimwin   = t_ftimwin;
        
        % time windows overlap by at least 50%
        cfg.toi         = toi;
        
        cfg.pad         = 'nextpow2';
        cfg.outputfile  = outputfile;
        
        freq = ft_freqanalysis(cfg,data1ch);
        
        if ~any(any(any(~isnan(freq.powspctrm))))
            error('Only NaNs output from freqanalysis');
        end
        %% plot, if desired
        
        if plt
            %             %% calculate coherence
            %
            %             for i = 1:size(freq.labelcmb,1) %#ok<UNRCH> set in first cell
            %                 % find 1st ch index
            %                 indx1 = strcmp(freq.labelcmb(i,1),freq.label);
            %
            %                 % find 2nd ch index
            %                 indx2 = strcmp(freq.labelcmb(i,2),freq.label);
            %
            %                 freq.coherence(i,:,:) = abs(freq.crsspctrm(i,:,:)./ ...
            %                     sqrt(freq.powspctrm(indx1,:,:).* ...
            %                     freq.powspctrm(indx2,:,:)));
            %             end
            
            
            %% display raw spectrograms & coherograms
            
            cfg                 = [];
            cfg.parameter       = 'powspctrm';
            cfg.channel         = allchs{ch};
            
            if ~strcmp('none',cfg.channel)
                figure(target);  clf;
                ft_singleplotTFR(cfg, freq);
                colormap(jet);
                xlabel('Time from 1st Tone Onset (seconds)');
                ylabel('Frequency (Hz)');
                
                title(['Rat ' int2str(ratT.ratnums(r)) ' Baseline ' ...
                    allchs{ch} ' Power']);
                print([figurefolder int2str(ratT.ratnums(r)) allchs{ch} ...
                    'RawBaselineSpectrogram'],'-dpng');
            end
        end
        %%%%%%%% not done below this line %%%%%%%%
        
        %% average max(t_ftimwin) chunks & convert to dB for easier visualization
        [nch, nf, nt] = size(freq.powspctrm);
        newpowspctrm = nan(nch, nf, nt);
        
        
        for c = 1:nch
            for f = 1:nf
                for t = 1:nt
                    newpowspctrm(c, f, t) = 10*log10(mean(freq.powspctrm(...
                        c, f, abs(freq.time - (t)) < tshift), ...
                        'omitnan'));
                end
            end
        end
        %% put back into freq structure
        
        freq.time = newtime;
        freq.powspctrm = newpowspctrm;
        
        
        %% display raw spectrograms & coherograms
        
        cfg                 = [];
        
        cfg.parameter       = 'powspctrm';
        cfg.channel         = allchs{ch};
        figure(1);  clf;
        ft_singleplotTFR(cfg, freq);
        colormap(jet);
        xlabel('Time (seconds)');
        ylabel('Frequency (Hz)');
        
        title(['Rat ' int2str(ratT.ratnums(r)) ' Baseline ' ...
            allchs{ch} ' Power']);
        print([figurefolder int2str(ratT.ratnums(r)) allchs{ch}  ...
            '_BaselineSpectrogram' ,'-dpng']);
        
    end
end

%% clear variables

clearvars data cfg freq;

%       %% display raw spectrograms
%
%       cfg             = [];
%
%       cfg.parameter   = 'powspctrm';
%       cfg.layout      = [configfolder 'layout_' MWA '_' ratT.side{r} '.mat'];
%
%       figure;
%       ft_multiplotTFR(cfg, freq);
%       colormap(jet);
%       xlabel('Time from 1st Tone Onset (seconds)');
%       ylabel('Frequency (Hz)');
%
%       title(['Rat ' num2str(ratT.ratnums(r)) ' Baseline Power']);
%       print([figurefolder num2str(ratT.ratnums(r)) ...
%           'BaselineSpectrograms'],'-dpng');
%
%       %% display raw coherograms
%
%       cfg.parameter   = 'coherence';
%
%       figure;
%       ft_multiplotTFR(cfg, freq);
%       colormap(jet);
%       xlabel('Time from 1st Tone Onset (seconds)');
%       ylabel('Frequency (Hz)');
%
%       title(['Rat ' num2str(ratT.ratnums(r)) ' Baseline Coherence']);
%       print([figurefolder num2str(ratT.ratnums(r)) ...
%           'BaselineCoherograms'],'-dpng');
end